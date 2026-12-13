#==================================#
#  Helper functions for PTD in MS  #
#==================================#

get_scan_counts_in_window <- function(data, target_year, window_in_year = 2) {
  half_window <- window_in_year / 2
  
  out_of_window_ids <- data %>% #Identify ids that have at least one scan outside the window
    # to have prediction within window
    filter(!between(est_t_sick, target_year - half_window, target_year + half_window)) %>%
    distinct(id)
  
  data %>% # Get counts inside window but only for those have scans outside the window
    filter(between(est_t_sick, target_year - half_window, target_year + half_window)) %>%
    count(id) %>%
    right_join(out_of_window_ids, by= "id") %>% 
    mutate(n = replace_na(n, 0)) %>% 
    rename(n_scans = n)
}

combine_scan_counts <- function(scan_counts_MRI, scan_counts_OCT, year_label = "5y") {
  # OCT scan counts per id
  OCT_counts_per_id <- scan_counts_OCT %>% 
    mutate(has_OCT_scan = n_scans > 0) %>% 
    rename(n_scans_OCT = n_scans)
  
  # MRI scan counts per id 
  MRI_counts_per_id <- scan_counts_MRI %>% 
    mutate(has_MRI_scan = n_scans > 0) %>% 
    rename(n_scans_MRI = n_scans)
  
  # Merge and compute joint completeness
  scan_counts_combined <- MRI_counts_per_id %>% 
    inner_join(OCT_counts_per_id, by = "id")
  
  # Cross-tabulate completeness
  tab_complete <- table(
    MRI = scan_counts_combined$has_MRI_scan,
    OCT = scan_counts_combined$has_OCT_scan
  )
  
  list(
    year = year_label,
    scan_counts_combined = scan_counts_combined,
    tab_complete = tab_complete
  )
}

split_by_window <- function(data, target_year, window_in_year = 2) {
  half_window = window_in_year / 2
  list(
    within = data %>% filter(between(est_t_sick, target_year - half_window, target_year + half_window)),
    outside = data %>% filter(!between(est_t_sick, target_year - half_window, target_year + half_window))
  )
}

adjust_observed_data_for_HC <- function(data_obs, models_HC_list, outcome_names, HC_adjust = TRUE) {
  if (!HC_adjust) return(data_obs)
  
  # Combine MRI and OCT HC model lists into a single flat list
  all_HC_models <- unlist(models_HC_list, recursive = FALSE)
  model_names <- names(all_HC_models)
  
  data_adj <- data_obs
  
  for (outcome in outcome_names) {
    # find the model *ends with* "_HC", starts with the outcome name
    match_name <- grep(paste0("^", outcome, "_HC$"), model_names, value = TRUE)
    
    if (length(match_name) == 0) {
      warning(paste("No HC model found for outcome:", outcome))
      next
    }
    
    model_HC <- all_HC_models[[match_name]]
    
    # Predict and adjust observed values
    pred_col <- paste0(outcome, "_HC_pred")
    data_adj[[pred_col]] <- predict(model_HC, data_adj, re.form = NA)
    
    if (outcome %in% colnames(data_adj)) {
      data_adj[[outcome]] <- data_adj[[outcome]] - data_adj[[pred_col]]
    } else {
      warning(paste("Outcome", outcome, "not found in observed data"))
    }
  }
  
  return(data_adj)
}
GetDataSets <- function(obs_data, pred_data, responses_y, covariates_x, id_col = "id"){
  message("Size of input obs_data:", nrow(obs_data))
  message("Size of input pred_data:", nrow(pred_data))
  # Identify missingness patterns in observed data
  obs_data <- obs_data %>% 
    mutate(
      any_resp_miss = if_any(all_of(responses_y), is.na),
      any_cov_miss  = if_any(all_of(covariates_x), is.na),
      set_type = case_when(
        !any_resp_miss & !any_cov_miss ~ "complete",
        any_resp_miss & !any_cov_miss ~ "missing_resp",
        !any_resp_miss & any_cov_miss ~ "missing_cov"
      )
    )
  
  # Complete cases
  obs_data_c      <- obs_data %>%  filter(set_type == "complete") %>% arrange(.data[[id_col]])
  pred_data_c <- pred_data %>% semi_join(obs_data_c, by = id_col) %>% arrange(.data[[id_col]])
  stopifnot(identical(obs_data_c[[id_col]], pred_data_c[[id_col]]))
  message("Number of complete cases:", nrow(obs_data_c), ", nrow(pred_data_c):", nrow(pred_data_c))
  
  # Incomplete cases, both predicted
  ids_incomplete <- setdiff(pred_data[[id_col]], obs_data_c[[id_col]])
  pred_data_m <- pred_data %>% filter(.data[[id_col]] %in% ids_incomplete)
  message("Number of (semi-)incomplete cases:", nrow(pred_data_m))
  
  return(list(obs_data_c     = obs_data_c,
              pred_data_c    = pred_data_c,
              pred_data_m    = pred_data_m))
}
GetPointEstAndBootCI_2phase_withNaive <- function(obs_data_c, pred_data_c, pred_data_m,
                                                  regFormula, B, alpha, tuning_scheme, eps){

  B1 <- floor(B / 2)
  B2 <- B - B1
  PointEstAndBootEst <- GetPointAndBootComponents_withNaive(obs_data_c, pred_data_c, pred_data_m,
                                                            regFormula, B)
  
  theta.hat_c <- PointEstAndBootEst$theta.hat_c
  gamma.hat_c <- PointEstAndBootEst$gamma.hat_c
  gamma.hat_m <- PointEstAndBootEst$gamma.hat_m
  theta_c.Boot <- PointEstAndBootEst$theta_c.Boot # size B,p
  gamma_c.Boot <- PointEstAndBootEst$gamma_c.Boot
  gamma_m.Boot <- PointEstAndBootEst$gamma_m.Boot
  
  # Get Tuning matrix OmegaHat
  OmegaHat <- GetTuningMatrixOmegaHat(theta_c.Boot[1:B1,], 
                                      gamma_c.Boot[1:B1,], 
                                      gamma_m.Boot[1:B1,], tuning_scheme, eps)
  colnames(OmegaHat) <- rownames(OmegaHat)  <- names(theta.hat_c)
  
  # Get point estimate thetaTPTD
  thetaTPTD <- theta.hat_c + OmegaHat %*% (gamma.hat_m - gamma.hat_c)
  
  # Get Bootstrap CI
  thetaTPTD.Boot <- theta_c.Boot[(B1+1):B, ] + 
    t(OmegaHat %*% t(gamma_m.Boot[(B1+1):B,] - 
                       gamma_c.Boot[(B1+1):B,])) # size B,p
  CI.TPTD <- t(sapply(data.frame(thetaTPTD.Boot),
                      FUN = function(x) quantile(x, probs = c(alpha/2, 1 - alpha/2))))
  colnames(CI.TPTD) <- c("CI_lower_TPTD", "CI_upper_TPTD")
  
  # Classical estimate
  # classical_fit <-  lm(formula = as.formula(regFormula),
  #                      data = obs_data_c) # not using weight
  # point_classical <- coef(classical_fit)
  # theta_c_unweighted.Boot <- PointEstAndBootEst$theta_c_unweighted.Boot
  # 
  # CI_classical <- t(apply(theta_c_unweighted.Boot, 2, function(x)
  #   quantile(x, probs = c(alpha/2, 1 - alpha/2))
  # ))
  # colnames(CI_classical) <- c("CI_lower_classical", "CI_upper_classical")
  
  point_classical <- as.numeric(theta.hat_c)
  CI_classical <- t(apply(theta_c.Boot[(B1+1):B, ], 2, function(x)
    quantile(x, probs = c(alpha/2, 1 - alpha/2))
  ))
  colnames(CI_classical) <- c("CI_lower_classical", "CI_upper_classical")
  
  # Naive estimate
  point_naive <- PointEstAndBootEst$gamma.hat_naive
  CI_naive <- t(apply(PointEstAndBootEst$gamma_naive.Boot, 2, function(x) 
    quantile(x, probs = c(alpha/2, 1 - alpha/2))
  ))
  colnames(CI_naive) <- c("CI_lower_naive", "CI_upper_naive")
  
  summary_df <- data.frame(
    coef_name        = names(theta.hat_c),
    point_classical  = point_classical,
    CI_lower_classical = CI_classical[, "CI_lower_classical"],
    CI_upper_classical = CI_classical[, "CI_upper_classical"],
    point_TPTD       = as.numeric(thetaTPTD),
    CI_lower_TPTD    = CI.TPTD[, "CI_lower_TPTD"],
    CI_upper_TPTD    = CI.TPTD[, "CI_upper_TPTD"],
    point_naive        = as.numeric(point_naive),
    CI_lower_naive     = CI_naive[, "CI_lower_naive"],
    CI_upper_naive     = CI_naive[, "CI_upper_naive"]
  )
  return(list(
    summary = summary_df,
    thetaTPTD = thetaTPTD,
    thetaTPTD.Boot = thetaTPTD.Boot,
    OmegaHat = OmegaHat
  ))
}

GetPointAndBootComponents_withNaive <- function(obs_data_c, pred_data_c, pred_data_m,
                                                regFormula, B) {
  verbose = TRUE
  # Data for Naive estimator
  pred_data_all <- rbind(pred_data_c, pred_data_m)
  
  
  #---- Components of point estimate ----
  theta.hat_c <- GetEstCoeff(data = obs_data_c, regFormula = regFormula)
  gamma.hat_c <- GetEstCoeff(data = pred_data_c, regFormula = regFormula)
  gamma.hat_m <- GetEstCoeff(data = pred_data_m, regFormula = regFormula)
  gamma.hat_naive <- GetEstCoeff(data = pred_data_all, regFormula = regFormula, use_weights = FALSE)
  
  #---- Components of Bootstrapped point estimate ----
  # Define storing array for classical theta_c, debias gamma_c, naive gamma_m
  n <- nrow(obs_data_c)       # Size of complete data
  N <- n + nrow(pred_data_m)  # Size of Total = complete + incomplete data
  
  theta_c.Boot <- matrix(data = NA, nrow = B, ncol = length(theta.hat_c))
  gamma_c.Boot <- matrix(data = NA, nrow = B, ncol = length(gamma.hat_c))
  gamma_m.Boot <- matrix(data = NA, nrow = B, ncol = length(gamma.hat_m))
  theta_c_unweighted.Boot <- matrix(NA, B, length(theta.hat_c))
  gamma_naive.Boot <- matrix(data = NA, nrow = B, ncol = length(gamma.hat_naive)) # Naive bootstrap
  
  # Helper function to check if all levels of factor variables are bootstrapped
  has_incomplete_factor_levels <- function(df_boot, df_full, factor_vars) {
    any(sapply(factor_vars, function(v) {
      # original levels of that factor
      full_lvls <- levels(df_full[[v]])
      boot_lvls <- unique(df_boot[[v]])
      # check if any level is missing
      !all(full_lvls %in% boot_lvls)
    }))
  }
  # Identify factor variables used in the regression
  vars_in_formula <- all.vars(as.formula(regFormula))
  factor_vars <- vars_in_formula[vars_in_formula %in% names(obs_data_c)]
  factor_vars <- factor_vars[sapply(factor_vars, function(v) is.factor(obs_data_c[[v]]))]
  
  if (verbose && length(factor_vars) > 0) {
    message("Checking factor-level completeness for variables: ", paste(factor_vars, collapse = ", "))
  }
  
  
  n_redo <- 0
  max_redo <- 5000
  i <- 1
  
  #---- Bootstrap loop ----
  while (i <= B) {
    idxBoot <- sample(1:N, size = N, replace = TRUE)
    idxBoot_c <- idxBoot[idxBoot <= n]
    idxBoot_m <- idxBoot[idxBoot > n] - n
    
    obs_c.d.Boot  <- obs_data_c[idxBoot_c, ]
    pred_c.d.Boot <- pred_data_c[idxBoot_c, ]
    pred_m.d.Boot <- pred_data_m[idxBoot_m, ]
    pred_all.d.Boot <- rbind(pred_c.d.Boot, pred_m.d.Boot) # Naive Bootstrap sample
    
    # Skip if any factor loses a level
    if (length(factor_vars) > 0) {
      has_missing_levels <- (
        has_incomplete_factor_levels(obs_c.d.Boot, obs_data_c, factor_vars) ||
          has_incomplete_factor_levels(pred_c.d.Boot, pred_data_c, factor_vars) ||
          has_incomplete_factor_levels(pred_m.d.Boot, pred_data_m, factor_vars)
      )
      
      if (has_missing_levels) {
        n_redo <- n_redo + 1
        if (verbose && n_redo %% 100 == 0)
          message("Redo count: ", n_redo)
        if (n_redo > max_redo) {
          warning("Too many redos (", n_redo, "), stopping early.")
          break
        }
        next
      }
    }
    res_try <- try({
      theta_c.Boot[i, ] <- GetEstCoeff(data = obs_c.d.Boot, regFormula = regFormula)
      gamma_c.Boot[i, ] <- GetEstCoeff(data = pred_c.d.Boot, regFormula = regFormula)
      gamma_m.Boot[i, ] <- GetEstCoeff(data = pred_m.d.Boot, regFormula = regFormula)
      
      theta_c_unweighted.Boot[i, ]  <- GetEstCoeff(obs_c.d.Boot, regFormula, use_weights = FALSE)
      gamma_naive.Boot[i, ]         <- GetEstCoeff(pred_all.d.Boot, regFormula, use_weights = FALSE) # naive Bootstrap estimate 
    }, silent = TRUE)
    
    if (inherits(res_try, "try-error") || any(is.na(c(theta_c.Boot[i, ], gamma_c.Boot[i, ], gamma_m.Boot[i, ])))) {
      n_redo <- n_redo + 1
      next
    }
    
    if (verbose && (i %% as.integer(B/4) == 0 | i == B)) message("Completed bootstrap replicate ", i)
    i <- i + 1
  }
  
  if (verbose) message("Bootstrap done. Redraws skipped: ", n_redo)
  
  return(list(theta.hat_c = theta.hat_c,
              gamma.hat_c = gamma.hat_c,
              gamma.hat_m = gamma.hat_m,
              gamma.hat_naive = gamma.hat_naive,
              theta_c.Boot = theta_c.Boot,
              gamma_c.Boot = gamma_c.Boot,
              gamma_m.Boot = gamma_m.Boot,
              theta_c_unweighted.Boot = theta_c_unweighted.Boot,
              gamma_naive.Boot = gamma_naive.Boot)
  )
}

GetTuningMatrixOmegaHat <- function(theta_c.Boot, gamma_c.Boot, gamma_m.Boot, tuning_scheme, eps = NULL) {
  # Get matrices to calculate OmegaTuned
  Var.gamma.hat_c <- var(gamma_c.Boot)
  Var.gamma.hat_m <- var(gamma_m.Boot)
  Cov.theta.gamma.hat_c <- cov(theta_c.Boot, gamma_c.Boot)
  
  if (tuning_scheme == "Optimal"){
    OmegaTuned <- Cov.theta.gamma.hat_c %*% solve(Var.gamma.hat_c + Var.gamma.hat_m)
  } else if (tuning_scheme == "Diagonal") {
    OmegaTuned <- diag(diag(Cov.theta.gamma.hat_c)/diag(Var.gamma.hat_c + Var.gamma.hat_m))
  } else if (tuning_scheme == "None") { # No tuning then Omega = Identity
    OmegaTuned <- diag(nrow(Var.gamma.hat_c))
  }
  return(OmegaTuned)
}
GetEstCoeff <- function(data, regFormula, use_weights = TRUE) {
  if (use_weights && "ipw" %in% colnames(data)) {
    model <- lm(formula = as.formula(regFormula),
                data = data,
                weights = data$ipw)
  }
  else {
    model <- lm(formula = as.formula(regFormula),
                data = data)
  }
  
  return(model$coefficients)
}
