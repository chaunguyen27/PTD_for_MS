#################
#  Result code  #
#################

# =============================================================================
# Prediction-Powered / Tuned Two-Phase Debiased (TPTD) Inference Pipeline
# =============================================================================

# ---- 1. Packages & Helper Functions -----------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(ggplot2)
  library(lme4)
  library(splines)
})

# ---- 2. Configuration -------------------------------------------------------
data_dir       <- "."                 # Directory containing the CSV datasets
helper_path    <- "helper_functions.R" # Path to helper_function.R
output_dir     <- "output"            # Directory for saved tables and figures

MRI_outcomes   <- c(
  "caudate", "cortical_GM", "cerebellum_WM",
  "thalamus", "NAWM", "brain_stem", "icv"
)
OCT_outcomes   <- c("GCL.IPL.macula")

target_years   <- c(5, 10, 15, 20)
window_in_year <- 2                   # Observed window: [s - 1, s + 1]
B              <- 2000                # Total bootstrap replicates (split 50/50)
alpha          <- 0.05                # Significance level for (1 - alpha) CIs
HC_adjust      <- TRUE                # Subtract healthy-control normative trend
tuning_scheme  <- "Optimal"           # "Optimal", "Diagonal", "None"
use_ipw        <- FALSE               # Inverse probability weighting for sampling
seed           <- 7                   # Reproducibility seed

outcome_labels <- c(
  caudate        = "Caudate",
  cortical_GM    = "Cortical\ngray matter",
  cerebellum_WM  = "Cerebellar\nwhite matter",
  thalamus       = "Thalamus",
  NAWM           = "Normal-appearing\nwhite matter",
  brain_stem     = "Brain stem",
  icv            = "Intracranial volume (ICV)",
  GCL.IPL.macula = "Macular GCL-IPL"
)

if (!file.exists(helper_path)) {
  stop("Helper file not found at: ", helper_path)
}
source(helper_path)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 3. Load & Prepare Synthetic Data ---------------------------------------
load_synthetic_data <- function(data_dir) {
  mri_path <- file.path(data_dir, "synthetic_MRI_data.csv")
  oct_path <- file.path(data_dir, "synthetic_OCT_data.csv")
  
  if (!file.exists(mri_path) || !file.exists(oct_path)) {
    stop("Expected synthetic_MRI_data.csv and synthetic_OCT_data.csv in: ", data_dir)
  }
  
  raw_mri <- read_csv(mri_path, show_col_types = FALSE) %>%
    mutate(
      id     = as.character(id),
      dx     = as.factor(dx),
      type   = as.factor(type),
      gender = factor(gender, levels = c("Female", "Male")),
      icv    = icv / 1e6
    )
  
  raw_oct <- read_csv(oct_path, show_col_types = FALSE) %>%
    mutate(
      id     = as.character(id),
      dx     = as.factor(dx),
      type   = as.factor(type),
      gender = factor(gender, levels = c("Female", "Male"))
    )
  
  data.MRI.MS <- raw_mri %>% filter(dx == "MS") %>% droplevels()
  data.MRI.HC <- raw_mri %>% filter(dx == "HC") %>% droplevels()
  data.OCT.MS <- raw_oct %>% filter(dx == "MS") %>% droplevels()
  data.OCT.HC <- raw_oct %>% filter(dx == "HC") %>% droplevels()
  
  # Subject-level MS demographics used across prediction and observed datasets
  data.Info <- bind_rows(
    data.MRI.MS %>% select(id, dx, type, gender, est_age_onset),
    data.OCT.MS %>% select(id, dx, type, gender, est_age_onset)
  ) %>%
    distinct(id, .keep_all = TRUE) %>%
    droplevels()
  
  list(
    data.MRI.MS = data.MRI.MS,
    data.MRI.HC = data.MRI.HC,
    data.OCT.MS = data.OCT.MS,
    data.OCT.HC = data.OCT.HC,
    data.Info   = data.Info
  )
}

# ---- 4. Mixed-Effects Modeling & Prediction Helpers -------------------------

#' Fit Healthy Control (HC) linear mixed-effects models for normative adjustment

#' Fit Healthy Control (HC) linear mixed-effects models for normative adjustment
fit_HC_models <- function(data, outcomes, include_icv = FALSE,
                          control = lmerControl(optimizer = "bobyqa")) {
  models <- lapply(outcomes, function(outcome) {
    rhs <- if (include_icv && outcome != "icv") {
      "age + gender + icv + (1 | id)"
    } else {
      "age + gender + (1 | id)"
    }
    fml <- as.formula(paste(outcome, "~", rhs))
    lmer(fml, data = data, REML = TRUE, control = control)
  })
  names(models) <- paste0(outcomes, "_HC")
  models
}

#' Fit longitudinal MS mixed-effects models using out-of-window scans
fit_MS_models <- function(data, outcomes,
                          fixed_effects = c("est_t_sick", "est_age_onset", "gender")) {
  outcomes_fit <- setdiff(outcomes, "icv")
  fe_str <- paste(fixed_effects, collapse = " + ")
  models <- lapply(outcomes_fit, function(outcome) {
    fml <- as.formula(paste(outcome, "~", fe_str, "+ (1 + est_t_sick | id)"))
    lmer(fml, data = data, REML = TRUE, control = lmerControl(optimizer = "bobyqa"))
  })
  names(models) <- outcomes_fit
  models
}

predict_MS_models <- function(models_MS,
                              data_MS,
                              outcomes,
                              target_year,
                              models_HC = NULL,
                              HC_adjust = TRUE) {
  outcomes_fit <- setdiff(outcomes, "icv")
  
  predict_df <- data_MS %>%
    dplyr::distinct(id, est_age_onset, gender) %>%
    dplyr::mutate(
      est_t_sick = target_year,
      age        = est_age_onset + target_year
    )
  
  stopifnot(!any(duplicated(predict_df$id)))
  
  # Compute outside-window patient mean ICV (used for HC covariate and/or output)
  has_icv <- "icv" %in% names(data_MS)
  if (has_icv) {
    icv_mean <- data_MS %>%
      dplyr::group_by(id) %>%
      dplyr::summarise(icv = mean(icv, na.rm = TRUE), .groups = "drop")
    predict_df <- dplyr::left_join(predict_df, icv_mean, by = "id")
  }
  
  for (outcome in outcomes_fit) {
    pred_ms <- as.numeric(
      predict(models_MS[[outcome]], newdata = predict_df, re.form = NULL)
    )
    
    hc_key <- paste0(outcome, "_HC")
    if (HC_adjust && !is.null(models_HC) && !is.null(models_HC[[hc_key]])) {
      pred_hc <- as.numeric(
        predict(models_HC[[hc_key]], newdata = predict_df, re.form = NA)
      )
    } else {
      pred_hc <- 0
    }
    
    predict_df[[paste0(outcome, "_pred_MS")]] <- pred_ms
    predict_df[[paste0(outcome, "_pred_HC")]] <- pred_hc
    predict_df[[outcome]] <- pred_ms - pred_hc
  }
  
  # Match old pipeline: only retain raw icv column if "icv" was requested in outcomes
  if (has_icv && !("icv" %in% outcomes)) {
    predict_df <- dplyr::select(predict_df, -icv)
  }
  
  predict_df %>%
    dplyr::select(id, est_age_onset, est_t_sick, dplyr::everything(), -age)
}

#' Compute prediction error metrics and diagnostic histograms for in-window scans
plot_prediction_errors <- function(pred_df, obs_df, outcomes, target_year = NULL, n_bins = 10) {
  obs_closest <- if (!is.null(target_year)) {
    obs_df %>%
      group_by(id) %>%
      slice_min(abs(est_t_sick - target_year), with_ties = FALSE) %>%
      ungroup()
  } else {
    obs_df
  }
  
  metrics_list <- list()
  plots_list   <- list()
  
  for (outcome in outcomes) {
    pred_col <- paste0(outcome, "_pred_MS")
    joined <- obs_closest %>%
      select(id, obs = all_of(outcome)) %>%
      inner_join(
        pred_df %>% select(id, pred = all_of(pred_col)),
        by = "id"
      ) %>%
      filter(!is.na(obs), !is.na(pred)) %>%
      mutate(error = pred - obs)
    
    metrics_list[[outcome]] <- tibble(
      outcome = outcome,
      n       = nrow(joined),
      bias    = mean(joined$error),
      mae     = mean(abs(joined$error)),
      rmse    = sqrt(mean(joined$error^2)),
      cor     = suppressWarnings(cor(joined$obs, joined$pred))
    )
    
    plots_list[[outcome]] <- ggplot(joined, aes(x = error)) +
      geom_histogram(bins = n_bins, fill = "#65A0FF", color = "white", alpha = 0.85) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
      theme_minimal() +
      labs(
        title = paste("Prediction Error (Pred - Obs):", outcome),
        x     = "Prediction error",
        y     = "Count"
      )
  }
  
  list(
    metrics = bind_rows(metrics_list),
    plots   = plots_list
  )
}

# ---- 5. Primary PTD Pipeline (Mixed-Effects Predictions) --------------------
run_full_PTD_pipeline <- function(data.MRI.MS,
                                  data.MRI.HC,
                                  data.OCT.MS,
                                  data.OCT.HC,
                                  data.Info,
                                  combined_id_data,
                                  MRI_outcomes,
                                  OCT_outcomes,
                                  target_year = 5,
                                  window_in_year = 2,
                                  B = 2000,
                                  alpha = 0.05,
                                  HC_adjust = TRUE,
                                  tuning_scheme = "Optimal",
                                  seed = NULL,
                                  ipw = TRUE) {
  if (!is.null(seed)) {
    message(">>> Setting seed to ", seed)
    set.seed(seed)
  }
  
  message("\n============================================================")
  message(">>> Running PTD pipeline for target_year = ", target_year)
  message("============================================================")
  
  # Filter to subjects present in both MRI and OCT cohorts with out-of-window scans
  data.MRI.MS <- data.MRI.MS %>% filter(id %in% combined_id_data$id) %>% droplevels()
  data.OCT.MS <- data.OCT.MS %>% filter(id %in% combined_id_data$id) %>% droplevels()
  
  message("MS subjects with MRI: ", n_distinct(data.MRI.MS$id))
  message("MS subjects with OCT: ", n_distinct(data.OCT.MS$id))
  
  # Split longitudinal records into within-window and outside-window subsets
  split_MRI <- split_by_window(data.MRI.MS, target_year, window_in_year)
  split_OCT <- split_by_window(data.OCT.MS, target_year, window_in_year)
  
  data.MRI.w <- split_MRI$within
  data.MRI.o <- split_MRI$outside
  data.OCT.w <- split_OCT$within
  data.OCT.o <- split_OCT$outside
  
  message("Within-window subjects — MRI: ", n_distinct(data.MRI.w$id),
          " | OCT: ", n_distinct(data.OCT.w$id))
  message("Out-of-window scans    — MRI: ", nrow(data.MRI.o),
          " | OCT: ", nrow(data.OCT.o))
  
  # Fit Healthy Control normative models (ICV is used as a covariate, not adjusted)
  MRI_outcomes.no.icv <- setdiff(MRI_outcomes, "icv")
  models_MRI_HC <- NULL
  models_OCT_HC <- NULL
  
  if (HC_adjust) {
    message(">>> Fitting HC mixed-effects models ...")
    models_MRI_HC <- fit_HC_models(
      data        = data.MRI.HC,
      outcomes    = MRI_outcomes.no.icv,
      include_icv = TRUE
    )
    models_OCT_HC <- fit_HC_models(
      data        = data.OCT.HC,
      outcomes    = OCT_outcomes,
      include_icv = FALSE
    )
  }
  
  # Fit MS mixed-effects models on out-of-window scans and predict at target_year
  message(">>> Fitting MS mixed-effects models and generating predictions ...")
  models_MRI_MS <- fit_MS_models(data = data.MRI.o, outcomes = MRI_outcomes)
  models_OCT_MS <- fit_MS_models(data = data.OCT.o, outcomes = OCT_outcomes)
  
  predict.MRI <- predict_MS_models(
    models_MS   = models_MRI_MS,
    data_MS     = data.MRI.o,
    outcomes    = MRI_outcomes,
    target_year = target_year,
    models_HC   = models_MRI_HC,
    HC_adjust   = HC_adjust
  )
  
  predict.OCT <- predict_MS_models(
    models_MS   = models_OCT_MS,
    data_MS     = data.OCT.o,
    outcomes    = OCT_outcomes,
    target_year = target_year,
    models_HC   = models_OCT_HC,
    HC_adjust   = HC_adjust
  )
  
  # Build observed dataset (closest scan to target_year in both modalities)
  message(">>> Building observed and predicted analysis datasets ...")
  obs_mri <- data.MRI.w %>%
    group_by(id) %>%
    slice_min(abs(est_t_sick - target_year), with_ties = FALSE) %>%
    ungroup() %>%
    select(id, all_of(MRI_outcomes))
  
  obs_data <- data.OCT.w %>%
    group_by(id) %>%
    slice_min(abs(est_t_sick - target_year), with_ties = FALSE) %>%
    ungroup() %>%
    select(id, all_of(OCT_outcomes)) %>%
    inner_join(obs_mri, by = "id") %>%
    left_join(data.Info, by = "id") %>%
    mutate(
      gender = factor(gender, levels = levels(data.Info$gender)),
      type   = factor(type,   levels = levels(data.Info$type)),
      dx     = factor(dx,     levels = levels(data.Info$dx)),
      est_t_sick = target_year,
      age        = est_age_onset + target_year
    )
  
  if (HC_adjust) {
    message(">>> Applying HC adjustment to observed data ...")
    obs_data <- adjust_observed_data_for_HC(
      data_obs       = obs_data,
      models_HC_list = list(models_MRI_HC, models_OCT_HC),
      outcome_names  = c(MRI_outcomes.no.icv, OCT_outcomes),
      HC_adjust      = HC_adjust
    )
  }
  
  pred_data <- predict.MRI %>%
    full_join(predict.OCT, by = "id") %>%
    select(id, all_of(MRI_outcomes), all_of(OCT_outcomes)) %>%
    left_join(data.Info, by = "id") %>%
    mutate(
      gender = factor(gender, levels = levels(data.Info$gender)),
      type   = factor(type,   levels = levels(data.Info$type)),
      dx     = factor(dx,     levels = levels(data.Info$dx))
    )
  
  # Optional inverse probability weighting (IPW) for nonuniform sampling
  if (isTRUE(ipw)) {
    message(">>> Estimating IPW weights for nonuniform sampling ...")
    complete_ids <- obs_data %>%
      filter(!if_any(all_of(c(OCT_outcomes, MRI_outcomes)), is.na)) %>%
      pull(id) %>%
      unique()
    
    pred_data <- pred_data %>%
      mutate(I_complete = if_else(id %in% complete_ids, 1L, 0L))
    
    prop_model <- glm(
      I_complete ~ gender + type + est_age_onset,
      family = binomial(link = "logit"),
      data   = pred_data
    )
    
    pred_data <- pred_data %>%
      mutate(
        pi_hat = predict(prop_model, type = "response"),
        pi_hat = pmax(pmin(pi_hat, 0.95), 0.05),
        ipw    = if_else(I_complete == 1L, 1 / pi_hat, 1 / (1 - pi_hat))
      )
    
    obs_data <- obs_data %>%
      left_join(pred_data %>% select(id, pi_hat, ipw), by = "id")
  }
  
  datasets <- GetDataSets(
    obs_data     = obs_data,
    pred_data    = pred_data,
    responses_y  = OCT_outcomes,
    covariates_x = MRI_outcomes
  )
  
  # Run 2-phase bootstrap TPTD estimation across all OCT x MRI pairs
  message(">>> Running TPTD estimation (B = ", B, ", tuning = ", tuning_scheme, ") ...")
  t_start <- Sys.time()
  PTD_results_list <- list()
  
  for (oct_var in OCT_outcomes) {
    for (mri_var in MRI_outcomes.no.icv) {
      regFormula <- paste0(oct_var, " ~ ", mri_var, " + icv + est_age_onset + gender")
      message("  Model: ", regFormula)
      
      res <- GetPointEstAndBootCI_2phase_withNaive(
        obs_data_c    = datasets$obs_data_c,
        pred_data_c   = datasets$pred_data_c,
        pred_data_m   = datasets$pred_data_m,
        regFormula    = regFormula,
        B             = B,
        alpha         = alpha,
        tuning_scheme = tuning_scheme,
        eps           = NULL
      )
      
      model_key <- paste(oct_var, mri_var, sep = "_vs_")
      PTD_results_list[[model_key]] <- list(
        formula  = regFormula,
        summary  = res$summary,
        OmegaHat = res$OmegaHat
      )
    }
  }
  
  elapsed <- round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1)
  message(">>> Completed year ", target_year, " estimation in ", elapsed, " sec.")
  
  # Per-model coefficient plots
  plots_list <- list()
  for (model_name in names(PTD_results_list)) {
    model_res <- PTD_results_list[[model_name]]
    df_plot <- model_res$summary %>%
      pivot_longer(
        cols          = -coef_name,
        names_to      = c("measure", "method"),
        names_pattern = "(point|CI_lower|CI_upper)_(classical|TPTD|naive)"
      ) %>%
      pivot_wider(names_from = measure, values_from = value)
    
    model_subtitle <- paste0(
      "Tuning: ", tuning_scheme,
      " | ", target_year, "y after onset | HC-adjusted: ", HC_adjust,
      "\n", model_res$formula
    )
    
    plots_list[[model_name]] <- ggplot(df_plot, aes(y = coef_name, x = point, color = method)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
      geom_point(position = position_dodge(width = 0.5), size = 3) +
      geom_errorbarh(
        aes(xmin = CI_lower, xmax = CI_upper),
        height   = 0.2,
        position = position_dodge(width = 0.5)
      ) +
      labs(
        title    = paste("Classical vs. Naive vs. TPTD:", model_name),
        subtitle = model_subtitle,
        x        = "Estimate",
        y        = "Coefficient",
        color    = "Method"
      ) +
      theme_minimal()
  }
  
  # Combined MRI coefficient plots per OCT outcome
  MRI_coeff_plots <- list()
  for (oct_var in OCT_outcomes) {
    df_all <- map_dfr(MRI_outcomes.no.icv, function(mri_var) {
      model_name <- paste(oct_var, mri_var, sep = "_vs_")
      if (!is.null(PTD_results_list[[model_name]]$summary)) {
        PTD_results_list[[model_name]]$summary %>% mutate(MRI_var = mri_var)
      }
    })
    
    df_plot <- df_all %>%
      filter(coef_name %in% MRI_outcomes.no.icv) %>%
      pivot_longer(
        cols = c(
          point_classical, CI_lower_classical, CI_upper_classical,
          point_TPTD,      CI_lower_TPTD,      CI_upper_TPTD,
          point_naive,     CI_lower_naive,     CI_upper_naive
        ),
        names_to      = c("measure", "method"),
        names_pattern = "(point|CI_lower|CI_upper)_(classical|TPTD|naive)"
      ) %>%
      pivot_wider(names_from = measure, values_from = value)
    
    combined_subtitle <- paste0(
      "Tuning: ", tuning_scheme,
      " | ", target_year, "y after onset | HC-adjusted: ", HC_adjust,
      "\n", oct_var, " ~ <MRI_var> + icv + est_age_onset + gender"
    )
    
    MRI_coeff_plots[[oct_var]] <- ggplot(df_plot, aes(y = MRI_var, x = point, color = method)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
      geom_point(position = position_dodge(width = 0.5), size = 3) +
      geom_errorbarh(
        aes(xmin = CI_lower, xmax = CI_upper),
        height   = 0.2,
        position = position_dodge(width = 0.5)
      ) +
      labs(
        title    = paste("MRI Coefficients in", oct_var, "Models"),
        subtitle = combined_subtitle,
        x        = "Coefficient Estimate",
        y        = "MRI Measurement",
        color    = "Method"
      ) +
      theme_minimal()
  }
  
  list(
    target_year     = target_year,
    data.MRI.MS     = data.MRI.MS,
    data.OCT.MS     = data.OCT.MS,
    models_MRI_MS   = models_MRI_MS,
    models_OCT_MS   = models_OCT_MS,
    predict.MRI     = predict.MRI,
    predict.OCT     = predict.OCT,
    obs_data        = obs_data,
    pred_data       = pred_data,
    PTD_results     = PTD_results_list,
    plots           = plots_list,
    MRI_coeff_plots = MRI_coeff_plots
  )
}

# ---- 6. Execute Pipeline Across Target Years --------------------------------
syn_data <- load_synthetic_data(data_dir)

year_labels <- paste0(target_years, "y")
years_named <- setNames(target_years, year_labels)

# Compute cohort completeness tables per target year
scan_counts_MRI_list <- map(
  years_named,
  ~ get_scan_counts_in_window(syn_data$data.MRI.MS, target_year = .x, window_in_year = window_in_year)
)
scan_counts_OCT_list <- map(
  years_named,
  ~ get_scan_counts_in_window(syn_data$data.OCT.MS, target_year = .x, window_in_year = window_in_year)
)

out_list <- map(year_labels, function(lbl) {
  combine_scan_counts(
    scan_counts_MRI = scan_counts_MRI_list[[lbl]],
    scan_counts_OCT = scan_counts_OCT_list[[lbl]],
    year_label      = lbl
  )
}) %>%
  set_names(year_labels)

message(">>> Joint completeness tables (MRI vs. OCT within window):")
print(map(out_list, ~ .x$tab_complete))

# Run primary PTD pipeline across all target years
allyears_results <- lapply(years_named, function(yr) {
  lbl <- paste0(yr, "y")
  run_full_PTD_pipeline(
    data.MRI.MS      = syn_data$data.MRI.MS,
    data.MRI.HC      = syn_data$data.MRI.HC,
    data.OCT.MS      = syn_data$data.OCT.MS,
    data.OCT.HC      = syn_data$data.OCT.HC,
    data.Info        = syn_data$data.Info,
    combined_id_data = out_list[[lbl]]$scan_counts_combined,
    MRI_outcomes     = MRI_outcomes,
    OCT_outcomes     = OCT_outcomes,
    target_year      = yr,
    window_in_year   = window_in_year,
    B                = B,
    alpha            = alpha,
    HC_adjust        = HC_adjust,
    tuning_scheme    = tuning_scheme,
    seed             = seed,
    ipw              = use_ipw
  )
})

# ---- 7. Aggregate Results & Export Figure / Summary Table -------------------
d_all_years_gcipl <- imap_dfr(allyears_results, function(res, yr_lbl) {
  res$MRI_coeff_plots$GCL.IPL.macula$data %>%
    mutate(year = yr_lbl)
}) %>%
  mutate(
    year   = factor(year, levels = year_labels),
    method = factor(method, levels = c("classical", "naive", "TPTD"))
  )

write_csv(
  d_all_years_gcipl,
  file.path(output_dir, "PTD_MRI_GCIPL_summary.csv")
)

p_all_years <- ggplot(d_all_years_gcipl, aes(x = year, y = point, color = method)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.45), size = 3) +
  geom_errorbar(
    aes(ymin = CI_lower, ymax = CI_upper),
    position = position_dodge(width = 0.45),
    width    = 0.2
  ) +
  facet_wrap(~ MRI_var, scales = "free_y", labeller = as_labeller(outcome_labels)) +
  scale_color_manual(
    values = c(classical = "#65A0FF", naive = "#FF7F7F", TPTD = "#629244"),
    labels = c(classical = "Classical", naive = "Naive", TPTD = "TPTD")
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position  = "bottom",
    strip.background = element_rect(fill = "#f0f0f0", color = "gray50")
  ) +
  labs(
    x     = "Years after onset",
    y     = "Point estimate with 95% CI",
    color = "Method"
  )

print(p_all_years)

ggsave(
  filename = file.path(output_dir, "PTD_MRI_GCIPL_all_years.pdf"),
  plot     = p_all_years,
  width    = 9,
  height   = 6,
  bg       = "white"
)

ggsave(
  filename = file.path(output_dir, "PTD_MRI_GCIPL_all_years.png"),
  plot     = p_all_years,
  width    = 9,
  height   = 6,
  dpi      = 300,
  bg       = "white"
)

message(">>> Done. Outputs saved to: ", normalizePath(output_dir, mustWork = FALSE))
