
# ============================================================
# SOILR THREE-POOL MODEL: INPUT SENSITIVITY ANALYSIS
#
# Compare annual C inputs of:
# 50, 100 and 500 g C m-2 yr-1
#
# Each input is independently fitted using modFit.
#
# Outputs:
# One CSV summary table containing model fit diagnostics,
# individual response RMSEs and fitted model parameters.
# ============================================================


# ============================================================
# 1. LOAD LIBRARIES
# ============================================================

library(here)
library(SoilR)
library(FME)
library(dplyr)


# ============================================================
# 2. SETTINGS
# ============================================================

# Choose treatment
model_treatment <- "Control"

# Carbon input values to compare
input_values <- c(50, 100, 500)

# Initial parameter values
inipars <- c(0.1, 0.05, 0.001, 0.05, 0.05)

# Parameter bounds
lower_bounds <- c(0.05, 0.005, 0.0001, 0, 0)
upper_bounds <- c(1.5, 0.5, 0.05, 0.5, 0.1)

# Output directory
output_dir <- here(
  "outputs",
  "model_input_sensitivity"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 3. LOAD AND CLEAN DATA
# ============================================================

radiocarbon_samples <- read.csv(
  here("outputs", "radiocarbon_samples.csv")
)

soil_BD_summary <- read.csv(
  here("outputs", "soil_BD_summary.csv")
)


# ------------------------------------------------------------
# Basic cleaning
# ------------------------------------------------------------

radiocarbon_samples <- radiocarbon_samples %>%
  mutate(
    SOM_fraction = as.factor(SOM_fraction),
    Tmt = as.character(Tmt),
    App_rate = as.numeric(App_rate)
  ) %>%
  filter(
    Tmt != "Huhnerberg" | App_rate == 50
  )


soil_BD_summary_Feb2026 <- soil_BD_summary %>%
  mutate(
    Tmt = as.character(Tmt),
    App_rate = as.numeric(App_rate)
  ) %>%
  filter(
    Date == "2026-02-28",
    Tmt != "Huhnerberg" | App_rate == 50
  )


# ------------------------------------------------------------
# Add bulk density
# ------------------------------------------------------------

radiocarbon_samples <- radiocarbon_samples %>%
  left_join(
    soil_BD_summary_Feb2026 %>%
      select(Tmt, App_rate, mean_BD) %>%
      rename(bulk_density = mean_BD),
    by = c("Tmt", "App_rate")
  )


# ------------------------------------------------------------
# Rename sampling year
# ------------------------------------------------------------

names(radiocarbon_samples)[
  names(radiocarbon_samples) == "Sampling_year"
] <- "Year"


# ------------------------------------------------------------
# Select treatment
#
# Always retain all 2023 baseline samples.
# Later samples are restricted to the selected treatment.
# ------------------------------------------------------------

radiocarbon_samples <- radiocarbon_samples %>%
  mutate(Year = as.numeric(Year)) %>%
  filter(
    Year == 2023 |
      Tmt == model_treatment
  ) %>%
  mutate(
    Tmt = model_treatment,
    Tmt = factor(Tmt)
  )


# Check bulk density
if (any(is.na(radiocarbon_samples$bulk_density))) {
  stop("Missing bulk density values after joining.")
}


# ============================================================
# 4. ATMOSPHERIC RADIOCARBON
# ============================================================

Atm14C <- Hua2021$NHZone1[, 1:2]

fAtm14C <- read.csv(
  here("csv_files", "NHZ1forecast.csv")
)

Atm14C <- rbind(
  Atm14C,
  data.frame(
    Year = fAtm14C$time,
    mean.Delta14C =
      Delta14C_from_AbsoluteFractionModern(
        fAtm14C$F14C
      )
  )
)


# ============================================================
# 5. CALCULATE CARBON STOCKS
# ============================================================

radiocarbon_samples <- radiocarbon_samples %>%
  mutate(
    C_stocks_gm2 =
      Ctotal *
      bulk_density *
      0.2 *
      10000 *
      (fraction_prop / 100)
  )


# ============================================================
# 6. SUMMARISE OBSERVATIONS
# ============================================================

summary_df <- radiocarbon_samples %>%
  group_by(Year, SOM_fraction) %>%
  summarise(
    
    C_stocks_mean = mean(
      C_stocks_gm2,
      na.rm = TRUE
    ),
    
    C_stocks_sd = sd(
      C_stocks_gm2,
      na.rm = TRUE
    ),
    
    d14C_mean = mean(
      X.14C.....,
      na.rm = TRUE
    ),
    
    d14C_sd = sd(
      X.14C.....,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


bulk <- subset(summary_df, SOM_fraction == "Bulk")
fPOM <- subset(summary_df, SOM_fraction == "fPOM")
oPOM <- subset(summary_df, SOM_fraction == "oPOM")
MAOM <- subset(summary_df, SOM_fraction == "MAOM")


# ============================================================
# 7. CREATE OBSERVATION DATASETS
# ============================================================

Cobs_bulk <- data.frame(
  Year = bulk$Year,
  Ct = bulk$C_stocks_mean,
  Ct_sd = bulk$C_stocks_sd
)

C14obs_bulk <- data.frame(
  Year = bulk$Year,
  C14t = bulk$d14C_mean,
  C14t_sd = bulk$d14C_sd
)

Cobs_fPOM <- data.frame(
  Year = fPOM$Year,
  Ct_fPOM = fPOM$C_stocks_mean,
  Ct_fPOM_sd = fPOM$C_stocks_sd
)

C14obs_fPOM <- data.frame(
  Year = fPOM$Year,
  C14t_fPOM = fPOM$d14C_mean,
  C14t_fPOM_sd = fPOM$d14C_sd
)

Cobs_oPOM <- data.frame(
  Year = oPOM$Year,
  Ct_oPOM = oPOM$C_stocks_mean,
  Ct_oPOM_sd = oPOM$C_stocks_sd
)

C14obs_oPOM <- data.frame(
  Year = oPOM$Year,
  C14t_oPOM = oPOM$d14C_mean,
  C14t_oPOM_sd = oPOM$d14C_sd
)

Cobs_MAOM <- data.frame(
  Year = MAOM$Year,
  Ct_MAOM = MAOM$C_stocks_mean,
  Ct_MAOM_sd = MAOM$C_stocks_sd
)

C14obs_MAOM <- data.frame(
  Year = MAOM$Year,
  C14t_MAOM = MAOM$d14C_mean,
  C14t_MAOM_sd = MAOM$d14C_sd
)


# ============================================================
# 8. FILL MISSING SD VALUES
# ============================================================

fill_missing_sd <- function(df, sd_col) {
  
  valid_sd <- is.finite(df[[sd_col]]) &
    df[[sd_col]] > 0
  
  fallback_sd <- median(
    df[[sd_col]][valid_sd],
    na.rm = TRUE
  )
  
  if (!is.finite(fallback_sd)) {
    stop(
      paste(
        "No valid SD values available for",
        sd_col
      )
    )
  }
  
  df[[sd_col]][!valid_sd] <- fallback_sd
  
  return(df)
}


Cobs_bulk <- fill_missing_sd(Cobs_bulk, "Ct_sd")
C14obs_bulk <- fill_missing_sd(C14obs_bulk, "C14t_sd")

Cobs_fPOM <- fill_missing_sd(Cobs_fPOM, "Ct_fPOM_sd")
C14obs_fPOM <- fill_missing_sd(C14obs_fPOM, "C14t_fPOM_sd")

Cobs_oPOM <- fill_missing_sd(Cobs_oPOM, "Ct_oPOM_sd")
C14obs_oPOM <- fill_missing_sd(C14obs_oPOM, "C14t_oPOM_sd")

Cobs_MAOM <- fill_missing_sd(Cobs_MAOM, "Ct_MAOM_sd")
C14obs_MAOM <- fill_missing_sd(C14obs_MAOM, "C14t_MAOM_sd")


# ============================================================
# 9. INITIAL CONDITIONS
#
# These are kept identical across all input scenarios.
# ============================================================

yr <- seq(
  2023,
  2026,
  by = 1/12
)

C0_fPOM <- mean(
  Cobs_fPOM$Ct_fPOM[
    Cobs_fPOM$Year == 2023
  ]
)

C0_oPOM <- mean(
  Cobs_oPOM$Ct_oPOM[
    Cobs_oPOM$Year == 2023
  ]
)

C0_MAOM <- mean(
  Cobs_MAOM$Ct_MAOM[
    Cobs_MAOM$Year == 2023
  ]
)

F0_fPOM <- mean(
  C14obs_fPOM$C14t_fPOM[
    C14obs_fPOM$Year == 2023
  ]
)

F0_oPOM <- mean(
  C14obs_oPOM$C14t_oPOM[
    C14obs_oPOM$Year == 2023
  ]
)

F0_MAOM <- mean(
  C14obs_MAOM$C14t_MAOM[
    C14obs_MAOM$Year == 2023
  ]
)


initial_values <- c(
  C0_fPOM,
  C0_oPOM,
  C0_MAOM,
  F0_fPOM,
  F0_oPOM,
  F0_MAOM
)

if (any(!is.finite(initial_values))) {
  stop(
    "Invalid initial conditions. Check 2023 observations."
  )
}


# ============================================================
# 10. DEFINE OBSERVATION DATASETS
# ============================================================

obs_list <- list(
  
  C_bulk = list(
    data = Cobs_bulk,
    obs = "Ct",
    sd = "Ct_sd",
    pred = "Ct"
  ),
  
  C14_bulk = list(
    data = C14obs_bulk,
    obs = "C14t",
    sd = "C14t_sd",
    pred = "C14t"
  ),
  
  C_fPOM = list(
    data = Cobs_fPOM,
    obs = "Ct_fPOM",
    sd = "Ct_fPOM_sd",
    pred = "Ct_fPOM"
  ),
  
  C14_fPOM = list(
    data = C14obs_fPOM,
    obs = "C14t_fPOM",
    sd = "C14t_fPOM_sd",
    pred = "C14t_fPOM"
  ),
  
  C_oPOM = list(
    data = Cobs_oPOM,
    obs = "Ct_oPOM",
    sd = "Ct_oPOM_sd",
    pred = "Ct_oPOM"
  ),
  
  C14_oPOM = list(
    data = C14obs_oPOM,
    obs = "C14t_oPOM",
    sd = "C14t_oPOM_sd",
    pred = "C14t_oPOM"
  ),
  
  C_MAOM = list(
    data = Cobs_MAOM,
    obs = "Ct_MAOM",
    sd = "Ct_MAOM_sd",
    pred = "Ct_MAOM"
  ),
  
  C14_MAOM = list(
    data = C14obs_MAOM,
    obs = "C14t_MAOM",
    sd = "C14t_MAOM_sd",
    pred = "C14t_MAOM"
  )
)


# ============================================================
# 11. MODEL FUNCTION
#
# The input value is now passed as an argument.
# This allows the same model to run with different inputs.
# ============================================================

run_mod <- function(pars, C_input) {
  
  c14_atm <- BoundFc(
    Atm14C,
    format = "Delta14C"
  )
  
  c14_initial <- ConstFc(
    values = c(
      F0_fPOM,
      F0_oPOM,
      F0_MAOM
    ),
    format = "Delta14C"
  )
  
  # System matrix
  A3 <- diag(-c(pars[1:3]))
  
  A3[2, 1] <- pars[1] * pars[4]
  A3[3, 2] <- pars[2] * pars[5]
  
  mod <- GeneralModel_14(
    
    t = yr,
    
    A = A3,
    
    ivList = c(
      C0_fPOM,
      C0_oPOM,
      C0_MAOM
    ),
    
    initialValF = c14_initial,
    
    inputFluxes = c(
      C_input,
      0,
      0
    ),
    
    inputFc = c14_atm
  )
  
  Ct_pools <- getC(mod)
  
  C14_pools <- getF14(mod)
  
  C14t <- getF14C(mod)
  
  mod_results <- data.frame(
    
    Year = yr,
    
    Ct = rowSums(Ct_pools),
    
    C14t = C14t,
    
    Ct_fPOM = Ct_pools[, 1],
    
    Ct_oPOM = Ct_pools[, 2],
    
    Ct_MAOM = Ct_pools[, 3],
    
    C14t_fPOM = C14_pools[, 1],
    
    C14t_oPOM = C14_pools[, 2],
    
    C14t_MAOM = C14_pools[, 3]
  )
  
  return(mod_results)
}


# ============================================================
# 12. COST FUNCTION
#
# Uses the same eight observation datasets and SD weighting
# as your original model.
# ============================================================

calculate_cost <- function(pars, C_input) {
  
  out <- run_mod(
    pars,
    C_input
  )
  
  cost <- NULL
  
  for (nm in names(obs_list)) {
    
    obs_info <- obs_list[[nm]]
    
    cost <- modCost(
      
      model = out,
      
      obs = obs_info$data,
      
      x = "Year",
      
      cost = cost,
      
      err = obs_info$sd
    )
  }
  
  return(cost)
}


# ============================================================
# 13. CALCULATE MODEL DIAGNOSTICS
#
# Predictions are interpolated to the actual observation years.
#
# RMSE = raw prediction error.
#
# Standardised RMSE = prediction error divided by observed SD.
# ============================================================

calculate_diagnostics <- function(out) {
  
  diagnostic_list <- lapply(
    names(obs_list),
    function(nm) {
      
      info <- obs_list[[nm]]
      
      obs <- info$data
      
      # Interpolate model predictions to observation years
      predicted <- approx(
        
        x = out$Year,
        
        y = out[[info$pred]],
        
        xout = obs$Year,
        
        rule = 1
      )$y
      
      observed <- obs[[info$obs]]
      
      observed_sd <- obs[[info$sd]]
      
      valid <- is.finite(observed) &
        is.finite(predicted) &
        is.finite(observed_sd) &
        observed_sd > 0
      
      residuals <- observed[valid] -
        predicted[valid]
      
      standardised_residuals <-
        residuals / observed_sd[valid]
      
      data.frame(
        
        Dataset = nm,
        
        N = length(residuals),
        
        RMSE = sqrt(
          mean(residuals^2)
        ),
        
        Mean_absolute_error = mean(
          abs(residuals)
        ),
        
        Standardised_RMSE = sqrt(
          mean(standardised_residuals^2)
        ),
        
        Weighted_SSE = sum(
          standardised_residuals^2
        )
      )
    }
  )
  
  diagnostics <- bind_rows(
    diagnostic_list
  )
  
  return(diagnostics)
}


# ============================================================
# 14. FIT ALL THREE INPUT SCENARIOS
#
# Each scenario is independently optimised.
#
# The same starting parameters and bounds are used.
# ============================================================

fit_results <- list()

for (input_value in input_values) {
  
  cat(
    "\n----------------------------------------\n"
  )
  
  cat(
    "Fitting model with C input:",
    input_value,
    "g C m-2 yr-1\n"
  )
  
  cat(
    "----------------------------------------\n"
  )
  
  # Objective function for this input
  objective_function <- function(pars) {
    
    calculate_cost(
      pars = pars,
      C_input = input_value
    )
  }
  
  # Fit model
  fitted_model <- modFit(
    
    f = objective_function,
    
    p = inipars,
    
    method = "Port",
    
    lower = lower_bounds,
    
    upper = upper_bounds,
    
    control = list(
      maxit = 5000
    )
  )
  
  # Best-fitting parameters
  bestpars <- fitted_model$par
  
  # Run model with optimised parameters
  out_best <- run_mod(
    pars = bestpars,
    C_input = input_value
  )
  
  # Calculate cost
  final_cost <- calculate_cost(
    pars = bestpars,
    C_input = input_value
  )
  
  # Calculate diagnostics
  diagnostics <- calculate_diagnostics(
    out_best
  )
  
  # Overall diagnostics
  total_N <- sum(diagnostics$N)
  
  total_weighted_SSE <- sum(
    diagnostics$Weighted_SSE
  )
  
  pooled_standardised_RMSE <- sqrt(
    total_weighted_SSE / total_N
  )
  
  mean_standardised_RMSE <- mean(
    diagnostics$Standardised_RMSE
  )
  
  # Store results
  fit_results[[as.character(input_value)]] <- list(
    
    input = input_value,
    
    fit = fitted_model,
    
    pars = bestpars,
    
    output = out_best,
    
    cost = final_cost,
    
    diagnostics = diagnostics,
    
    total_N = total_N,
    
    weighted_SSE = total_weighted_SSE,
    
    pooled_standardised_RMSE =
      pooled_standardised_RMSE,
    
    mean_standardised_RMSE =
      mean_standardised_RMSE
  )
  
  cat(
    "\nOptimisation completed.\n"
  )
  
  cat(
    "Weighted cost:",
    final_cost$model,
    "\n"
  )
  
  cat(
    "Pooled standardised RMSE:",
    pooled_standardised_RMSE,
    "\n"
  )
  
  cat(
    "Mean standardised RMSE:",
    mean_standardised_RMSE,
    "\n"
  )
  
  cat(
    "Fitted parameters:\n"
  )
  
  print(bestpars)
}


# ============================================================
# 15. CREATE FINAL COMPARISON TABLE
# ============================================================

comparison_list <- lapply(
  fit_results,
  function(result) {
    
    diagnostics <- result$diagnostics
    
    # Individual dataset diagnostics
    individual_metrics <- unlist(
      
      lapply(
        seq_len(nrow(diagnostics)),
        function(i) {
          
          nm <- diagnostics$Dataset[i]
          
          c(
            
            setNames(
              diagnostics$RMSE[i],
              paste0("RMSE_", nm)
            ),
            
            setNames(
              diagnostics$Standardised_RMSE[i],
              paste0("StdRMSE_", nm)
            ),
            
            setNames(
              diagnostics$N[i],
              paste0("N_", nm)
            )
          )
        }
      )
    )
    
    # Extract fitted parameters
    pars <- result$pars
    
    names(pars) <- c(
      "kf",
      "ki",
      "ks",
      "alpha_fi",
      "alpha_is"
    )
    
    # Convergence information
    convergence <- result$fit$istop
    
    if (is.null(convergence)) {
      convergence <- NA
    }
    
    # Combine all metrics
    metrics <- c(
      
      C_input = result$input,
      
      ModCost = as.numeric(
        result$cost$model
      ),
      
      Weighted_SSE = result$weighted_SSE,
      
      Pooled_StdRMSE =
        result$pooled_standardised_RMSE,
      
      Mean_StdRMSE =
        result$mean_standardised_RMSE,
      
      Total_N = result$total_N,
      
      Convergence_code = convergence,
      
      pars,
      
      individual_metrics
    )
    
    as.data.frame(
      as.list(metrics),
      check.names = FALSE
    )
  }
)


comparison_table <- bind_rows(
  comparison_list
)


# ============================================================
# 16. ROUND VALUES FOR OUTPUT
# ============================================================

comparison_table <- comparison_table %>%
  mutate(
    across(
      where(is.numeric),
      ~ round(.x, 4)
    )
  )


# Order by model input
comparison_table <- comparison_table %>%
  arrange(C_input)


# ============================================================
# 17. SAVE RESULTS
# ============================================================

output_file <- file.path(
  output_dir,
  paste0(
    "model_input_sensitivity_",
    model_treatment,
    ".csv"
  )
)

write.csv(
  
  comparison_table,
  
  output_file,
  
  row.names = FALSE
)


# Also save the fitted models and predictions for reproducibility
saveRDS(
  
  fit_results,
  
  file.path(
    output_dir,
    paste0(
      "model_input_sensitivity_fits_",
      model_treatment,
      ".rds"
    )
  )
)


# ============================================================
# 18. PRINT FINAL RESULTS
# ============================================================

cat(
  "\n\n========================================\n"
)

cat(
  "MODEL INPUT SENSITIVITY ANALYSIS COMPLETE\n"
)

cat(
  "========================================\n\n"
)

print(comparison_table)

cat(
  "\nResults saved to:\n"
)

cat(
  normalizePath(output_file),
  "\n"
)

cat(
  "\nFitted models saved to:\n"
)

cat(
  normalizePath(
    file.path(
      output_dir,
      paste0(
        "model_input_sensitivity_fits_",
        model_treatment,
        ".rds"
      )
    )
  ),
  "\n"
)
