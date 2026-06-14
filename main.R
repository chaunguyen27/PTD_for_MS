#################
#  Result code  #
#################

rm(list=ls())
# Libraries
library(lme4)
library(dplyr)
library(lubridate)
library(readr)
library(readxl)
library(tidyr)
library(lmerTest)
library(ggplot2)
library(purrr)

# Load data ----
your_folder <- [[YOUR FOLDER HERE]]
data_OCT <- read.csv(file.path(your_folder,"synthetic_OCT_data.csv"))
data_MRI <- read.csv(file.path(your_folder,"synthetic_MRI_data.csv"))

## HC and MS 
data.OCT.HC <- data_OCT %>% filter(dx == "HC")
data.OCT.MS <- data_OCT %>% filter(dx == "MS")

data.MRI.HC <- data_MRI %>% filter(dx == "HC")
data.MRI.MS <- data_MRI %>% filter(dx == "MS")

## Subject info

data.Info <- bind_rows(
  data_OCT %>% select(id, gender, dx, type, est_age_onset),
  data_MRI %>% select(id, gender, dx, type, est_age_onset)
) %>%
  distinct(id, .keep_all = TRUE)

# Load helper functions ----
source(file.path(your_folder,"helper_function.R"))

# Identify complete & incomplete case for each time mark s after onset ----
years <- c(5, 10, 15, 20); year_labels <- paste0(years, "y")
scan_counts_MRI_list <- map(set_names(years, year_labels), ~ 
                              get_scan_counts_in_window(data.MRI.MS,
                                                        target_year = .x,
                                                        window_in_year = 2)
)

scan_counts_OCT_list <- map(set_names(years, year_labels), ~ 
                              get_scan_counts_in_window(data.OCT.MS,
                                                        target_year = .x,
                                                        window_in_year = 2))
out_list <- map(year_labels, function(lbl) {
  combine_scan_counts(
    scan_counts_MRI_list[[lbl]], 
    scan_counts_OCT_list[[lbl]],
    year_label = lbl
  )
}) |> set_names(year_labels)

map(out_list, ~ .x$tab_complete)

#---- Prediction alogrithm for OCT - MRI analysis (a separate module from PTD) ----
# (can be replaced by any other prediction algorithm)

fit_lmer_models <-function(data, outcomes, fixed_effects = c("est_t_sick", "est_age_onset", "gender")) {
  # outcomes: str, eg. c("caudate", "thalamus", "cortical_GM")
  models <-map(outcomes, function(outcome) {
    formula_str <- paste(outcome , "~", paste(fixed_effects, collapse = "+"), "+ (1 + est_t_sick | id)")
    model <-lmer(as.formula(formula_str), data = data, control = lmerControl(optimizer = "bobyqa"))
    return(model)
  })
  names(models) <- outcomes
  return(models)
}
fit_HC_models <- function(data, outcomes){
  # outcomes: str, eg. c("caudate", "thalamus", "cortical_GM")
  models <- map(outcomes, function(outcome) {
    formula_str <- paste(outcome, "~ age + gender + (1|id)")
    model <- lmer(as.formula(formula_str), data = data, control = lmerControl(optimizer = "bobyqa"))
    return(model)
  })
  names(models) <- paste0(outcomes, "_HC")
  return(models)
}
get_prediction_ME <- function(model_MS, model_HC, data_MS, target_time, outcome_name, HC_adjust = TRUE) {
  newdata <- data_MS %>% 
    dplyr::distinct(id, est_age_onset, gender) %>%  # keep 1 row per patient
    dplyr::mutate(est_t_sick = target_time,
                  age = est_age_onset + target_time
    )
  newdata[[paste0(outcome_name,"_pred_MS")]] <- predict(model_MS, newdata, re.form = NULL)
  if (HC_adjust == TRUE) {
    newdata[[paste0(outcome_name,"_pred_HC")]] <- predict(model_HC, newdata, re.form = NA)}
  else{
    newdata[[paste0(outcome_name,"_pred_HC")]] <- 0
  }
  newdata[[paste0(outcome_name,"_pred_HC_adj")]] <- 
    newdata[[paste0(outcome_name,"_pred_MS")]] - 
    newdata[[paste0(outcome_name,"_pred_HC")]]
  newdata %>% select(id, dplyr::starts_with(outcome_name))
}

get_prediction_ME_multiple_outcomes <- function(models_MS, models_HC, data_MS, target_time, HC_adjust = TRUE) {
  base_df <- data_MS %>%
    dplyr::distinct(id, est_age_onset, gender) %>%
    dplyr::mutate(est_t_sick = target_time)
  
  pred_list <-imap(models_MS, function(model_MS, outcome_name){
    model_HC <- models_HC[[paste0(outcome_name, "_HC")]]
    get_prediction_ME(
      model_MS = model_MS, 
      model_HC = model_HC, 
      data_MS = data_MS, 
      target_time = target_time, 
      outcome_name =outcome_name,
      HC_adjust = HC_adjust
    )
  })
  pred_df <- reduce(pred_list, full_join, by = "id") %>% 
    left_join(base_df, by = "id") %>% 
    dplyr::select(id, est_age_onset, est_t_sick, everything())
}

# Full pipeline ----
run_full_PTD_pipeline <- function(
    data.MRI.MS, data.MRI.HC, data.OCT.MS, data.OCT.HC, data.Info,
    combined_id_data,
    MRI_outcomes, OCT_outcomes,
    target_year = 5, window_in_year = 2,
    B = 1000, alpha = 0.05, HC_adjust = TRUE,
    tuning_scheme = "Diagonal", seed = NULL, ipw = TRUE) {
  
  library(dplyr)
  library(purrr)
  library(tidyr)
  library(ggplot2)
  library(tictoc)
  
  if (!is.null(seed)) {
    message(">>> Setting seed to ", seed)
    set.seed(seed)
  } else {
    message(">>> No seed set (random behavior)")
  }
  
  message(">>> Filter common id (OCT, MRI) for target year = ", target_year)
  
  data.MRI.MS <- data.MRI.MS %>% 
    filter(id %in% combined_id_data$id) 
  data.OCT.MS <- data.OCT.MS %>% 
    filter(id %in% combined_id_data$id)
  
  message(">>> Splitting data for target year = ", target_year)
  
  # --- Split MRI & OCT by window ---
  split_MRI <- split_by_window(data.MRI.MS, target_year, window_in_year)
  split_OCT <- split_by_window(data.OCT.MS, target_year, window_in_year)
  
  data.MRI.w <- split_MRI$within
  data.MRI.o <- split_MRI$outside
  data.OCT.w <- split_OCT$within
  data.OCT.o <- split_OCT$outside

  # --- Fit models for MS and HC ---
  message(">>> Fitting lmer models for MRI and OCT ...")
  models_MRI_MS <- fit_lmer_models(data = data.MRI.o, outcomes = MRI_outcomes)
  models_MRI_HC <- fit_HC_models(data = data.MRI.HC, outcomes = MRI_outcomes)
  
  models_OCT_MS <- fit_lmer_models(data = data.OCT.o, outcomes = OCT_outcomes)
  models_OCT_HC <- fit_HC_models(data = data.OCT.HC, outcomes = OCT_outcomes)
  
  # --- Predictions (MS, HC, adjusted) ---
  message(">>> Predicting MRI and OCT outcomes ...")
  predict.MRI <- get_prediction_ME_multiple_outcomes(
    models_MS = models_MRI_MS,
    models_HC = models_MRI_HC,
    data_MS = data.MRI.o,
    target_time = target_year,
    HC_adjust = HC_adjust
  ) 
  
  predict.MRI <- predict.MRI %>% 
    rename_with(~ MRI_outcomes, ends_with("_pred_HC_adj"))
  
  predict.OCT <- get_prediction_ME_multiple_outcomes(
    models_MS = models_OCT_MS,
    models_HC = models_OCT_HC,
    data_MS = data.OCT.o,
    target_time = target_year,
    HC_adjust = HC_adjust
  ) %>% 
    rename_with(~ OCT_outcomes, ends_with("_pred_HC_adj"))
  
  # --- Observed data ---
  message(">>> Creating observed data ...")
  obs_data <- data.MRI.w %>%
    group_by(id) %>%
    slice_min(abs(est_t_sick - target_year), with_ties = FALSE) %>%
    ungroup() %>%
    select(id, all_of(MRI_outcomes))
  
  obs_data <- data.OCT.w %>%
    group_by(id) %>%
    slice_min(abs(est_t_sick - target_year), with_ties = FALSE) %>%
    ungroup() %>%
    select(id, all_of(OCT_outcomes)) %>%
    full_join(obs_data, by = "id") %>%
    left_join(data.Info, by = "id") %>%
    mutate(
      gender = as.factor(gender),
      type   = as.factor(type),
      dx     = as.factor(dx)
    ) %>%
    mutate(est_t_sick = target_year,
           age = est_age_onset + target_year) 
  
  if (HC_adjust) {
    message(">>> Adjusting observed data for HC ...")
    obs_data <- adjust_observed_data_for_HC(
      data_obs = obs_data,
      models_HC_list = list(models_MRI_HC, models_OCT_HC),
      outcome_names = c(MRI_outcomes, OCT_outcomes),
      HC_adjust = HC_adjust
    )
  }
  
  # --- Predicted data ---
  message(">>> Creating predicted data ...")
  pred_data <- predict.MRI %>%
    full_join(predict.OCT, by = "id") %>%
    select(id, all_of(MRI_outcomes), all_of(OCT_outcomes)) %>%
    left_join(data.Info, by = "id") %>%
    mutate(
      gender = as.factor(gender),
      type   = as.factor(type),
      dx     = as.factor(dx)
    )
  
  if (ipw != FALSE){
    # --- Propensity Score & IPW Calculation (Nonuniform Sampling Adjustment) ---
    message(">>> Calculating IPW for nonuniform sampling adjustment ...")
    
    complete_ids <- unique(obs_data$id)
    pred_data <- pred_data %>%
      mutate(I_complete = if_else(id %in% complete_ids, 1, 0))
    
    # Estimate pi(X): Probability of a patient being completely observed at year s
    # Using baseline covariates
    prop_model <- glm(I_complete ~ gender + type + est_age_onset,
                      family = binomial(link = "logit"),
                      data = pred_data)
    
    pred_data$pi_hat <- predict(prop_model, type = "response")
    
    pred_data <- pred_data %>%
      mutate(
        pi_hat = pmax(pmin(pi_hat, 0.95), 0.05), # Trimming extreme probs
        ipw = if_else(I_complete == 1, 1 / pi_hat, 1 / (1 - pi_hat))
      )
    
    obs_data <- obs_data %>%
      left_join(pred_data %>% select(id, pi_hat, ipw), by = "id")
  }
  
  
  # --- Prepare datasets for PTD ---
  message(">>> Preparing datasets for PTD analysis ...")
  datasets <- GetDataSets(
    obs_data = obs_data,
    pred_data = pred_data,
    responses_y = OCT_outcomes,
    covariates_x = MRI_outcomes
  )
  
  obs_data_c <- datasets$obs_data_c
  pred_data_c <- datasets$pred_data_c
  pred_data_m <- datasets$pred_data_m
  
  # --- Run PTD estimation ---
  message(">>> Running PTD analysis with bootstrap ...")
  PTD_results_list <- list()
  tic()
  for (oct_var in OCT_outcomes) {
    for (mri_var in setdiff(MRI_outcomes, "icv")) {
      regFormula <- paste0(oct_var, " ~ ", mri_var, "+ icv + est_age_onset + gender")

      cat("\nRunning model:", regFormula, "\n")
      tuning_scheme_model <- tuning_scheme
      eps <- NULL

      cat("Tuning scheme: ", tuning_scheme_model,"\n")
      cat("eps = ", eps, "\n")
      tunedPTDresult <- GetPointEstAndBootCI_2phase(
        obs_data_c = obs_data_c,
        pred_data_c = pred_data_c,
        pred_data_m = pred_data_m,
        regFormula = regFormula,
        B = B,
        alpha = alpha,
        tuning_scheme = tuning_scheme_model,
        eps = eps
      )
      PTD_results_list[[paste(oct_var, mri_var, sep = "_vs_")]] <- list(
        summary = tunedPTDresult$summary,
        OmegaHat = tunedPTDresult$OmegaHat
      )
    }
  }
  toc()
  
  # --- Generate plots ---
  message(">>> Generating plots ...")
  subtitle <- paste("Original PTD - Tuning scheme:", tuning_scheme,"\n", 
                    target_year,"years after onset - HC-adjusted:",HC_adjust,"\n",
                    regFormula)
  plots_list <- list()
  for(model_name in names(PTD_results_list)) {
    df_model <- PTD_results_list[[model_name]]$summary
    df_plot <- df_model %>%
      pivot_longer(
        cols = -coef_name,
        names_to = c("measure", "method"),
        names_pattern = "(point|CI_lower|CI_upper)_(classical|TPTD)"
      ) %>%
      pivot_wider(names_from = measure, values_from = value)
    p <- ggplot(df_plot, aes(y = coef_name, x = point, color = method)) +
      geom_point(position = position_dodge(width = 0.5), size = 3) +
      geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                     height = 0.2,
                     position = position_dodge(width = 0.5)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") + # Add vertical dashed line at 0
      labs(y = "Coefficient", x = "Estimate", color = "Method",
           title = paste("Classical vs TPTD Estimates:", model_name),
           subtitle = subtitle) +
      theme_minimal() +
      theme(axis.text.y = element_text(hjust = 1))
    plots_list[[model_name]] <- p
  }
  
  # --- MRI coefficient plots ---
  MRI_coeff_plots <- list()
  for(oct_var in OCT_outcomes){
    df_all <- map_dfr(setdiff(MRI_outcomes, "icv"), function(mri_var) {
      model_name <- paste0(oct_var, "_vs_", mri_var)
      if (!is.null(PTD_results_list[[model_name]]$summary)) {
        PTD_results_list[[model_name]]$summary %>% mutate(MRI_var = mri_var)
      }
    })
    df_plot <- df_all %>%
      filter(coef_name %in% setdiff(MRI_outcomes, "icv")) %>%
      pivot_longer(
        cols = c(point_classical, CI_lower_classical, CI_upper_classical,
                 point_TPTD, CI_lower_TPTD, CI_upper_TPTD),
        names_to = c("measure", "method"),
        names_pattern = "(point|CI_lower|CI_upper)_(classical|TPTD)"
      ) %>%
      pivot_wider(names_from = measure, values_from = value)
    
    
    p <- ggplot(df_plot, aes(y = MRI_var, x = point, color = method)) +
      geom_point(position = position_dodge(width = 0.5), size = 3) +
      geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                     height = 0.2,
                     position = position_dodge(width = 0.5)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
      labs(y = "MRI measurement", x = "Coefficient Estimate",
           color = "Method",
           title = paste("MRI coefficients in", oct_var, "models"),
           subtitle = subtitle) +
      theme_minimal()
    MRI_coeff_plots[[oct_var]] <- p
  }
  
  # --- Return structured output ---
  list(
    data.MRI.MS = data.MRI.MS,
    data.OCT.MS = data.OCT.MS,
    predict.MRI = predict.MRI,
    predict.OCT = predict.OCT,
    target_year = target_year,
    obs_data = obs_data,
    pred_data = pred_data,
    PTD_results = PTD_results_list,
    plots = plots_list,
    MRI_coeff_plots = MRI_coeff_plots
  )
}

# Run the result ----
MRI_outcomes <- c("caudate", "cortical_GM", "cerebellum_WM", "thalamus", "NAWM", "brain_stem", "icv")
OCT_outcomes <- c("GCL.IPL.macula")
years <- setNames(c(5, 10, 20), paste0(c(5, 10, 20), "y"))

years <- setNames(c(5, 10, 15, 20), paste0(c(5, 10, 15, 20), "y"))
allyears_results <- lapply(years, function(yr) {
  run_full_PTD_pipeline(
    data.MRI.MS, data.MRI.HC, data.OCT.MS, data.OCT.HC, data.Info,
    combined_id_data = out_list[[paste0(yr, "y")]]$scan_counts_combined,
    MRI_outcomes, OCT_outcomes,
    target_year = yr,
    B = 2000,
    HC_adjust = TRUE,
    tuning_scheme = "Optimal",
    seed = 1
  )
})

# plot the results
d.all_years.gcipl <- list(
  "5y"  = allyears_results$`5y`$MRI_coeff_plots$GCL.IPL.macula$data,
  "10y" = allyears_results$`10y`$MRI_coeff_plots$GCL.IPL.macula$data,
  "15y" = allyears_results$`15y`$MRI_coeff_plots$GCL.IPL.macula$data,
  "20y" = allyears_results$`20y`$MRI_coeff_plots$GCL.IPL.macula$data
) %>%
  imap_dfr(~ bind_rows(.x) %>% 
             bind_rows() %>% 
             mutate(year = .y), .id = NULL) %>%
  mutate(year = factor(year, levels = c("5y", "10y", "15y","20y")))

outcome_labels <- c(
  # --- MRI Outcomes ---
  "caudate"        = "Caudate",
  "cortical_GM"    = "Cortical gray matter",
  "cerebellum_WM"  = "Cerebellar \nwhite matter",
  "thalamus"       = "Thalamus",
  "NAWM"           = "Normal-Appearing \nwhite matter",
  "brain_stem"     = "Brain stem",
  "icv"            = "Intracranial volume (ICV)",
  
  # --- OCT Outcomes ---
  "GCL.IPL.macula" = "Macular GCL-IPL"
)

p <- ggplot(d.all_years.gcipl, aes(x = year, y = point, color = method)) +
  geom_point(position = position_dodge(width = 0.4), size = 3) +
  geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper),
                position = position_dodge(width = 0.4), width = 0.2) +
  
  facet_wrap(~ MRI_var, scales = "free_y", labeller = as_labeller(outcome_labels)) +
  
  scale_color_manual(
    values = c("TPTD" = "#629244", "classical" = "#65A0FF"),
    labels = c("TPTD" = "TPTD", "classical" = "Classical")
  ) +
  
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom", 
    strip.background = element_rect(fill = "#f0f0f0", color = "gray50")
  ) +
  labs(
    # title = "Coefficient Estimates of MRI Measurements in Macular GCL-IPL Models",
    x = "Years after onset",
    y = "Point estimate with 95% CI",
    color = "Method"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50"); p

