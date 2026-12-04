
# =============================================================================
# MALLE ERW: PLOT-ONLY SCRIPT
# Load existing posterior correlation analysis and regenerate plots
#
# NO model fitting
# NO SoilR age/transit-time calculations
# NO correlation recalculation
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

# -----------------------------------------------------------------------------
# 0. Load existing statistical results
# -----------------------------------------------------------------------------

out_dir <- here::here(
  "outputs",
  "soilR_posterior_correlations_age_transfer"
)

analysis_file <- file.path(
  out_dir,
  "soilR_rates_transfer_ages_correlation_analysis.rds"
)

analysis <- readRDS(analysis_file)

# Restore previously calculated objects
correlation_summary <- analysis$correlation_summary
correlation_draws <- analysis$correlation_draws
persistence_draws <- analysis$persistence_draws
geochem_summary <- analysis$geochemistry_summary

all_outcomes <- analysis$outcomes
valid_predictors <- analysis$predictors

# Existing definitions from the original analysis
methods <- c("spearman", "kendall", "pearson")

age_outcomes <- c(
  "fPOM_age",
  "oPOM_age",
  "MAOM_age",
  "system_transit_time"
)

message("Existing statistical results successfully loaded.")

# -----------------------------------------------------------------------------
# 1. Outcome labels
# -----------------------------------------------------------------------------

outcome_labels <- c(
  kf = "kf: fPOM decomposition rate",
  ki = "ki: oPOM decomposition rate",
  ks = "ks: MAOM decomposition rate",
  alpha_fi = "alpha_fi: fPOM -> oPOM transfer",
  alpha_is = "alpha_is: oPOM -> MAOM transfer",
  fPOM_age = "fPOM mean age",
  oPOM_age = "oPOM mean age",
  MAOM_age = "MAOM mean age",
  system_transit_time = "System mean transit time"
)

# -----------------------------------------------------------------------------
# 2. Heatmap function
# -----------------------------------------------------------------------------

plot_heatmap <- function(
    method_name,
    outcome_subset,
    filename_stub,
    title_text
) {
  
  plot_dat <- correlation_summary %>%
    filter(
      method == method_name,
      outcome %in% outcome_subset
    ) %>%
    mutate(
      outcome = factor(
        outcome,
        levels = rev(outcome_subset),
        labels = rev(unname(outcome_labels[outcome_subset]))
      ),
      predictor = factor(
        predictor,
        levels = valid_predictors
      )
    )
  
  p <- ggplot(
    plot_dat,
    aes(
      x = predictor,
      y = outcome,
      fill = correlation_median
    )
  ) +
    geom_tile(
      colour = "white",
      linewidth = 0.25
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-1, 1),
      oob = scales::squish,
      name = ifelse(
        method_name == "spearman",
        "Median rho",
        ifelse(
          method_name == "kendall",
          "Median tau",
          "Median r"
        )
      )
    ) +
    labs(
      title = title_text,
      subtitle = paste0(
        "Five treatment-level observations; median ",
        method_name,
        " correlation across sampled SoilR posterior draws"
      ),
      x = "Geochemical predictor",
      y = NULL,
      caption = paste(
        "Exploratory only: posterior draws propagate SoilR uncertainty,",
        "but do not increase the number of independent treatments."
      )
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(
        face = "bold",
        colour = "black"
      ),
      plot.subtitle = element_text(
        colour = "black"
      ),
      axis.text.x = element_text(
        colour = "black",
        angle = 45,
        hjust = 1
      ),
      axis.text.y = element_text(
        colour = "black"
      ),
      axis.title = element_text(
        colour = "black"
      ),
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      panel.grid = element_blank()
    )
  
  width <- max(
    12,
    min(24, 0.28 * length(valid_predictors) + 5)
  )
  
  height <- max(
    5.5,
    0.48 * length(outcome_subset) + 2.5
  )
  
  ggsave(
    file.path(out_dir, paste0(filename_stub, ".png")),
    p,
    width = width,
    height = height,
    dpi = 300,
    limitsize = FALSE,
    bg = "white"
  )
  
  ggsave(
    file.path(out_dir, paste0(filename_stub, ".pdf")),
    p,
    width = width,
    height = height,
    limitsize = FALSE,
    bg = "white"
  )
  
  return(p)
}

# -----------------------------------------------------------------------------
# 3. Generate heatmaps
# -----------------------------------------------------------------------------

for (method_name in methods) {
  
  method_label <- stringr::str_to_title(method_name)
  
  # Combined rates, transfers, ages and transit time
  p_all <- plot_heatmap(
    method_name,
    all_outcomes,
    paste0(
      "heatmap_", method_name,
      "_all_rates_transfers_ages"
    ),
    paste0(
      "SoilR rates, transfer coefficients and ages vs geochemistry: ",
      method_label
    )
  )
  
  # Ages and transit time only
  p_ages <- plot_heatmap(
    method_name,
    age_outcomes,
    paste0(
      "heatmap_", method_name,
      "_ages_transit_only"
    ),
    paste0(
      "SoilR pool ages and system transit time vs geochemistry: ",
      method_label
    )
  )
  
  print(p_all)
  print(p_ages)
}

# -----------------------------------------------------------------------------
# 4. System transit time: weak Spearman correlations only
# -----------------------------------------------------------------------------

system_transit_plot_data <- correlation_summary %>%
  filter(
    outcome == "system_transit_time",
    method == "spearman",
    abs(correlation_median) <= 0.5
  ) %>%
  mutate(
    predictor = forcats::fct_reorder(
      predictor,
      correlation_median
    )
  )

if (nrow(system_transit_plot_data) > 0) {
  
  p_system_transit_weak <- ggplot(
    system_transit_plot_data,
    aes(
      x = predictor,
      y = correlation_median
    )
  ) +
    geom_point(size = 3) +
    geom_errorbar(
      aes(
        ymin = correlation_q025,
        ymax = correlation_q975
      ),
      width = 0.2
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey40"
    ) +
    geom_hline(
      yintercept = c(-0.5, 0.5),
      linetype = "dotted",
      colour = "grey50"
    ) +
    coord_flip() +
    scale_y_continuous(
      limits = c(-1, 1),
      breaks = seq(-1, 1, by = 0.25)
    ) +
    labs(
      title = "System transit time vs geochemistry",
      subtitle = paste(
        "Spearman correlations with |median rho| <= 0.5;",
        "posterior median and 95% interval"
      ),
      x = "Geochemical predictor",
      y = "Spearman correlation (rho)",
      caption = paste(
        "Five independent treatment-level observations.",
        "Intervals propagate SoilR posterior uncertainty;",
        "they are not significance intervals."
      )
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.background = element_rect(
        fill = "white", colour = NA
      ),
      panel.background = element_rect(
        fill = "white", colour = NA
      ),
      panel.grid.minor = element_blank(),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(colour = "black"),
      plot.title = element_text(
        face = "bold", colour = "black"
      ),
      plot.subtitle = element_text(colour = "black"),
      plot.caption = element_text(colour = "black")
    )
  
  ggsave(
    file.path(
      out_dir,
      "system_transit_time_spearman_absrho_le_0.5.png"
    ),
    p_system_transit_weak,
    width = 10,
    height = max(
      5,
      0.35 * nrow(system_transit_plot_data) + 2
    ),
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    file.path(
      out_dir,
      "system_transit_time_spearman_absrho_le_0.5.pdf"
    ),
    p_system_transit_weak,
    width = 10,
    height = max(
      5,
      0.35 * nrow(system_transit_plot_data) + 2
    ),
    bg = "white"
  )
  
  print(p_system_transit_weak)
  
} else {
  
  message(
    "No system transit time predictors with |median Spearman rho| <= 0.5."
  )
}

message("\nPlot-only workflow completed.")

# -----------------------------------------------------------------------------
# System transit time: correlation plot for weak correlations only
# -----------------------------------------------------------------------------

system_transit_plot_data <- correlation_summary %>%
  filter(
    outcome == "system_transit_time",
    method == "spearman",
    abs(correlation_median) <= 0.5
  ) %>%
  mutate(
    predictor = forcats::fct_reorder(
      predictor,
      correlation_median
    )
  )

if (nrow(system_transit_plot_data) > 0) {
  
  p_system_transit_weak <- ggplot(
    system_transit_plot_data,
    aes(
      x = predictor,
      y = correlation_median
    )
  ) +
    geom_point(size = 3) +
    geom_errorbar(
      aes(
        ymin = correlation_q025,
        ymax = correlation_q975
      ),
      width = 0.2
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey40"
    ) +
    geom_hline(
      yintercept = c(-0.5, 0.5),
      linetype = "dotted",
      colour = "grey50"
    ) +
    coord_flip() +
    scale_y_continuous(
      limits = c(-1, 1),
      breaks = seq(-1, 1, by = 0.25)
    ) +
    labs(
      title = "System transit time vs geochemistry",
      subtitle = paste(
        "Spearman correlations with |median rho| <= 0.5;",
        "posterior median and 95% interval"
      ),
      x = "Geochemical predictor",
      y = "Spearman correlation (rho)",
      caption = paste(
        "Five independent treatment-level observations.",
        "Intervals propagate SoilR posterior uncertainty;",
        "they are not significance intervals."
      )
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.grid.minor = element_blank(),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(colour = "black"),
      plot.title = element_text(face = "bold", colour = "black"),
      plot.subtitle = element_text(colour = "black"),
      plot.caption = element_text(colour = "black")
    )
  
  ggsave(
    file.path(
      out_dir,
      "system_transit_time_spearman_absrho_le_0.5.png"
    ),
    p_system_transit_weak,
    width = 10,
    height = max(5, 0.35 * nrow(system_transit_plot_data) + 2),
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    file.path(
      out_dir,
      "system_transit_time_spearman_absrho_le_0.5.pdf"
    ),
    p_system_transit_weak,
    width = 10,
    height = max(5, 0.35 * nrow(system_transit_plot_data) + 2),
    bg = "white"
  )
  
  print(p_system_transit_weak)
  
} else {
  message(
    "No system transit time predictors with |median Spearman rho| <= 0.5."
  )
}


# -----------------------------------------------------------------------------
# SoilR ages and system transit time:
# Combined heatmap retaining predictors with strong correlations
# (|median Spearman rho| >= 0.5) for at least one outcome
# -----------------------------------------------------------------------------

# Outcomes to include
persistence_outcomes <- c(
  "fPOM_age",
  "oPOM_age",
  "MAOM_age",
  "system_transit_time"
)

# -----------------------------------------------------------------------------
# 1. Identify predictors with at least one strong correlation
# -----------------------------------------------------------------------------

strong_persistence_predictors <- correlation_summary %>%
  filter(
    outcome %in% persistence_outcomes,
    method == "spearman"
  ) %>%
  group_by(predictor) %>%
  summarise(
    max_abs_rho = max(
      abs(correlation_median),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(
    max_abs_rho >= 0.5
  ) %>%
  pull(predictor)

# -----------------------------------------------------------------------------
# 2. Retain ALL correlations for the selected predictors
# -----------------------------------------------------------------------------

persistence_heatmap_data <- correlation_summary %>%
  filter(
    outcome %in% persistence_outcomes,
    method == "spearman",
    predictor %in% strong_persistence_predictors
  ) %>%
  mutate(
    outcome = factor(
      outcome,
      levels = rev(persistence_outcomes),
      labels = rev(c(
        "fPOM mean age",
        "oPOM mean age",
        "MAOM mean age",
        "System mean transit time"
      ))
    ),
    predictor = factor(
      predictor,
      levels = valid_predictors
    )
  )

# -----------------------------------------------------------------------------
# 3. Plot combined heatmap:
#    Decomposition rates, transfer coefficients, pool ages and transit time
# -----------------------------------------------------------------------------

# All SoilR outcomes to include
soilR_outcomes <- c(
  "kf",
  "ki",
  "ks",
  "alpha_fi",
  "alpha_is",
  "fPOM_age",
  "oPOM_age",
  "MAOM_age",
  "system_transit_time"
)

# Human-readable outcome labels
soilR_outcome_labels <- c(
  "kf"                  = "fPOM decomposition rate (kf)",
  "ki"                  = "oPOM decomposition rate (ki)",
  "ks"                  = "MAOM decomposition rate (ks)",
  "alpha_fi"             = "fPOM -> oPOM transfer (alpha_fi)",
  "alpha_is"             = "oPOM -> MAOM transfer (alpha_is)",
  "fPOM_age"             = "fPOM mean age",
  "oPOM_age"             = "oPOM mean age",
  "MAOM_age"             = "MAOM mean age",
  "system_transit_time"  = "System mean transit time"
)

# -----------------------------------------------------------------------------
# 3.1 Identify geochemical predictors with at least one strong correlation
# -----------------------------------------------------------------------------

strong_soilR_predictors <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes
  ) %>%
  group_by(predictor) %>%
  summarise(
    max_abs_rho = max(
      abs(correlation_median),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(
    max_abs_rho >= 0.5
  ) %>%
  pull(predictor)

# -----------------------------------------------------------------------------
# 3.2 Prepare combined heatmap data
#     Show ALL correlations for retained predictors
# -----------------------------------------------------------------------------

soilR_heatmap_data <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes,
    predictor %in% strong_soilR_predictors
  ) %>%
  mutate(
    outcome = factor(
      outcome,
      levels = rev(soilR_outcomes),
      labels = rev(
        unname(soilR_outcome_labels[soilR_outcomes])
      )
    ),
    predictor = factor(
      predictor,
      levels = strong_soilR_predictors
    )
  )

# -----------------------------------------------------------------------------
# 3. Plot combined heatmap:
#    Decomposition rates, transfer coefficients, pool ages and transit time
# -----------------------------------------------------------------------------

# All SoilR outcomes to include
soilR_outcomes <- c(
  "kf",
  "ki",
  "ks",
  "alpha_fi",
  "alpha_is",
  "fPOM_age",
  "oPOM_age",
  "MAOM_age",
  "system_transit_time"
)

# Human-readable outcome labels
soilR_outcome_labels <- c(
  "kf"                  = "fPOM decomposition rate (kf)",
  "ki"                  = "oPOM decomposition rate (ki)",
  "ks"                  = "MAOM decomposition rate (ks)",
  "alpha_fi"             = "fPOM -> oPOM transfer (alpha_fi)",
  "alpha_is"             = "oPOM -> MAOM transfer (alpha_is)",
  "fPOM_age"             = "fPOM mean age",
  "oPOM_age"             = "oPOM mean age",
  "MAOM_age"             = "MAOM mean age",
  "system_transit_time"  = "System mean transit time"
)

# -----------------------------------------------------------------------------
# 3.1 Identify geochemical predictors with at least one strong correlation
# -----------------------------------------------------------------------------

strong_soilR_predictors <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes
  ) %>%
  group_by(predictor) %>%
  summarise(
    max_abs_rho = max(
      abs(correlation_median),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(
    max_abs_rho >= 0.5
  ) %>%
  pull(predictor)

# -----------------------------------------------------------------------------
# 3.2 Prepare combined heatmap data
#     Show ALL correlations for retained predictors
# -----------------------------------------------------------------------------

soilR_heatmap_data <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes,
    predictor %in% strong_soilR_predictors
  ) %>%
  mutate(
    outcome = factor(
      outcome,
      levels = rev(soilR_outcomes),
      labels = rev(
        unname(soilR_outcome_labels[soilR_outcomes])
      )
    ),
    predictor = factor(
      predictor,
      levels = strong_soilR_predictors
    )
  )
# -----------------------------------------------------------------------------
# 3.1 Identify strong geochemical predictors
#     EXCLUDING all FTIR-derived variables
# -----------------------------------------------------------------------------

# Identify FTIR-derived predictor names
ftir_predictors <- correlation_summary %>%
  distinct(predictor) %>%
  filter(
    grepl(
      "FTIR|ftir|DRIFT|drift|aromatic|carbonate|carbonyl|carboxyl|aliphatic|spectral|peak",
      predictor
    )
  ) %>%
  pull(predictor)

# Select predictors with at least one strong correlation
# across the nine SoilR outcomes, excluding FTIR variables
strong_soilR_predictors <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes,
    !predictor %in% ftir_predictors
  ) %>%
  group_by(predictor) %>%
  summarise(
    max_abs_rho = max(
      abs(correlation_median),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(
    max_abs_rho >= 0.5
  ) %>%
  pull(predictor)

message(
  "\nExcluded ", length(ftir_predictors),
  " FTIR-derived predictors:"
)

print(ftir_predictors)


# -----------------------------------------------------------------------------
# 3. Plot combined heatmap:
#    Decomposition rates, transfer coefficients, pool ages and transit time
# -----------------------------------------------------------------------------

# All SoilR outcomes to include
soilR_outcomes <- c(
  "kf",
  "ki",
  "ks",
  "alpha_fi",
  "alpha_is",
  "fPOM_age",
  "oPOM_age",
  "MAOM_age",
  "system_transit_time"
)

# Human-readable outcome labels
soilR_outcome_labels <- c(
  "kf"                  = "fPOM decomposition rate (kf)",
  "ki"                  = "oPOM decomposition rate (ki)",
  "ks"                  = "MAOM decomposition rate (ks)",
  "alpha_fi"             = "fPOM -> oPOM transfer (alpha_fi)",
  "alpha_is"             = "oPOM -> MAOM transfer (alpha_is)",
  "fPOM_age"             = "fPOM mean age",
  "oPOM_age"             = "oPOM mean age",
  "MAOM_age"             = "MAOM mean age",
  "system_transit_time"  = "System mean transit time"
)

# -----------------------------------------------------------------------------
# 3.1 Identify strong geochemical predictors
#     EXCLUDING FTIR-derived variables
# -----------------------------------------------------------------------------

# Identify FTIR-derived predictor names
ftir_predictors <- correlation_summary %>%
  distinct(predictor) %>%
  filter(
    grepl(
      "FTIR|DRIFT|aromatic|carbonate|carbonyl|carboxyl|aliphatic|spectral|peak",
      predictor,
      ignore.case = TRUE
    )
  ) %>%
  pull(predictor)

# Identify retained predictors with at least one strong correlation
strong_soilR_predictors <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes,
    !predictor %in% ftir_predictors
  ) %>%
  group_by(predictor) %>%
  summarise(
    max_abs_rho = max(
      abs(correlation_median),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(
    max_abs_rho >= 0.5
  ) %>%
  pull(predictor)

# Report excluded predictors
message(
  "\nExcluded FTIR-derived predictors:"
)

print(ftir_predictors)

message(
  "\nRetained non-FTIR predictors:"
)

print(strong_soilR_predictors)

# -----------------------------------------------------------------------------
# 3.2 Prepare combined heatmap data
#     Show all correlations for retained non-FTIR predictors
# -----------------------------------------------------------------------------

soilR_heatmap_data <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes,
    predictor %in% strong_soilR_predictors,
    !predictor %in% ftir_predictors
  ) %>%
  mutate(
    outcome = factor(
      outcome,
      levels = rev(soilR_outcomes),
      labels = rev(
        unname(soilR_outcome_labels[soilR_outcomes])
      )
    ),
    predictor = factor(
      predictor,
      levels = strong_soilR_predictors
    )
  )

# Explicit check that no FTIR predictors remain
stopifnot(
  !any(
    as.character(soilR_heatmap_data$predictor) %in%
      ftir_predictors
  )
)

message(
  "\nNumber of non-FTIR predictors in heatmap: ",
  n_distinct(soilR_heatmap_data$predictor)
)


# =============================================================================
# 4. STRONG CORRELATIONS ONLY — EXCLUDING FTIR
# =============================================================================

# -----------------------------------------------------------------------------
# 4.1 Identify FTIR-derived predictors
# -----------------------------------------------------------------------------

ftir_predictors <- correlation_summary %>%
  distinct(predictor) %>%
  filter(
    grepl(
      "FTIR|DRIFT|aromatic|carbonate|carbonyl|carboxyl|aliphatic|spectral|peak",
      predictor,
      ignore.case = TRUE
    )
  ) %>%
  pull(predictor)

# -----------------------------------------------------------------------------
# 4.2 Identify non-FTIR predictors with at least one strong correlation
# -----------------------------------------------------------------------------

strong_soilR_predictors <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes,
    !predictor %in% ftir_predictors
  ) %>%
  group_by(predictor) %>%
  summarise(
    max_abs_rho = max(
      abs(correlation_median),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(
    max_abs_rho >= 0.5
  ) %>%
  pull(predictor)

# -----------------------------------------------------------------------------
# 4.3 Retain ONLY strong correlations
# -----------------------------------------------------------------------------

significant_heatmap_data <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% soilR_outcomes,
    predictor %in% strong_soilR_predictors,
    !predictor %in% ftir_predictors
  ) %>%
  mutate(
    outcome = factor(
      outcome,
      levels = rev(soilR_outcomes),
      labels = rev(
        unname(soilR_outcome_labels[soilR_outcomes])
      )
    ),
    predictor = factor(
      predictor,
      levels = strong_soilR_predictors
    )
  )

# -----------------------------------------------------------------------------
# 4.4 Plot strong correlations only
# -----------------------------------------------------------------------------

if (nrow(significant_heatmap_data) > 0) {
  
  p_significant_only <- ggplot(
    significant_heatmap_data,
    aes(
      x = predictor,
      y = outcome,
      fill = correlation_median
    )
  ) +
    geom_tile(
      colour = "white",
      linewidth = 0.25
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-1, 1),
      oob = scales::squish,
      name = "Median rho"
    ) +
    labs(
      title = "Strong persistence parameter correlations with geochemistry",
      subtitle = paste(
        "Only correlations with |median Spearman rho| >= 0.5",
        "are displayed"
      ),
      x = "Geochemical predictor",
      y = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      legend.background = element_rect(
        fill = "white",
        colour = NA
      ),
      legend.key = element_rect(
        fill = "white",
        colour = NA
      ),
      panel.grid = element_blank(),
      axis.text = element_text(
        colour = "black"
      ),
      axis.title = element_text(
        colour = "black"
      ),
      axis.ticks = element_line(
        colour = "black"
      ),
      plot.title = element_text(
        face = "bold",
        colour = "black"
      ),
      plot.subtitle = element_text(
        colour = "black"
      ),
      plot.caption = element_text(
        colour = "black"
      ),
      legend.text = element_text(
        colour = "black"
      ),
      legend.title = element_text(
        colour = "black"
      ),
      axis.text.x = element_text(
        angle = 65,
        hjust = 1,
        vjust = 1
      )
    )
  
  width <- max(
    12,
    min(
      24,
      0.28 * length(strong_soilR_predictors) + 5
    )
  )
  
  height <- 9
  
  # Save PNG
  ggsave(
    file.path(
      out_dir,
      "heatmap_spearman_significant_only_no_FTIR.png"
    ),
    p_significant_only,
    width = width,
    height = height,
    dpi = 300,
    limitsize = FALSE,
    bg = "white"
  )
  
  # Save PDF
  ggsave(
    file.path(
      out_dir,
      "heatmap_spearman_significant_only_no_FTIR.pdf"
    ),
    p_significant_only,
    width = width,
    height = height,
    limitsize = FALSE,
    bg = "white"
  )
  
  print(p_significant_only)
  
  message(
    "\nStrong non-FTIR predictors retained: ",
    length(strong_soilR_predictors)
  )
  
  message(
    "Strong correlation cells displayed: ",
    nrow(significant_heatmap_data)
  )
  
  print(strong_soilR_predictors)
  
} else {
  
  message(
    "No non-FTIR correlations met the |median Spearman rho| >= 0.5 threshold."
  )
}

# =============================================================================
# 5. SPEARMAN CORRELATION HEATMAP: STRONG CORRELATIONS ONLY (|rho| > 0.7)
# =============================================================================
# Uses the existing posterior correlation summaries in correlation_summary.
# No correlations are recalculated here.
# All SoilR outcomes and geochemical predictors are considered, including FTIR.
# Only cells with an absolute posterior-median Spearman rho > 0.7 are coloured
# and labelled. Other cells remain blank.
# =============================================================================

strong_rho_threshold <- 0.7

# Human-readable outcome labels, using the labels defined above
strong_rho_outcome_labels <- outcome_labels

# Select only strong posterior-median Spearman correlations
strong_rho_data <- correlation_summary %>%
  filter(
    method == "spearman",
    outcome %in% all_outcomes,
    abs(correlation_median) > strong_rho_threshold
  ) %>%
  mutate(
    rho_label = sprintf("%.2f", correlation_median)
  )

if (nrow(strong_rho_data) > 0) {

  # Keep only predictors and outcomes that have at least one strong value,
  # while preserving the original ordering from the analysis object.
  strong_rho_predictors <- valid_predictors[
    valid_predictors %in% unique(strong_rho_data$predictor)
  ]

  strong_rho_outcomes <- all_outcomes[
    all_outcomes %in% unique(strong_rho_data$outcome)
  ]

  # Complete the predictor-by-outcome grid so that non-strong correlations
  # appear as blank (white) cells rather than disappearing from the heatmap.
  strong_rho_heatmap_data <- tidyr::expand_grid(
    predictor = strong_rho_predictors,
    outcome = strong_rho_outcomes
  ) %>%
    left_join(
      strong_rho_data %>%
        select(predictor, outcome, correlation_median, rho_label),
      by = c("predictor", "outcome")
    ) %>%
    mutate(
      predictor = factor(
        predictor,
        levels = strong_rho_predictors
      ),
      outcome = factor(
        outcome,
        levels = rev(strong_rho_outcomes),
        labels = rev(unname(strong_rho_outcome_labels[strong_rho_outcomes]))
      ),
      label_colour = if_else(
        !is.na(correlation_median) & abs(correlation_median) >= 0.85,
        "white",
        "black"
      )
    )

  p_strong_rho_heatmap <- ggplot(
    strong_rho_heatmap_data,
    aes(
      x = predictor,
      y = outcome,
      fill = correlation_median
    )
  ) +
    geom_tile(
      colour = "white",
      linewidth = 0.35
    ) +
    geom_text(
      aes(
        label = if_else(is.na(rho_label), "", rho_label),
        colour = label_colour
      ),
      size = 3.2,
      fontface = "bold",
      na.rm = TRUE
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-1, 1),
      oob = scales::squish,
      na.value = "white",
      name = "Median rho"
    ) +
    scale_colour_identity() +
    labs(
      title = "Strong Spearman correlations between SoilR parameters and geochemistry",
      subtitle = paste0(
        "Only posterior-median correlations with |rho| > ",
        strong_rho_threshold,
        " are shown and labelled"
      ),
      x = "Geochemical predictor",
      y = NULL,
      caption = paste(
        "Values are posterior-median Spearman correlations.",
        "Correlations are exploratory and based on five independent treatment-level observations."
      )
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.grid = element_blank(),
      axis.text.x = element_text(
        colour = "black",
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = 8
      ),
      axis.text.y = element_text(colour = "black", size = 9),
      axis.title = element_text(colour = "black"),
      plot.title = element_text(face = "bold", colour = "black"),
      plot.subtitle = element_text(colour = "black"),
      plot.caption = element_text(colour = "black"),
      legend.title = element_text(colour = "black"),
      legend.text = element_text(colour = "black")
    )

  # Scale figure dimensions to the number of predictors and outcomes.
  strong_rho_plot_width <- max(
    10,
    min(24, 0.42 * length(strong_rho_predictors) + 4)
  )

  strong_rho_plot_height <- max(
    5,
    0.65 * length(strong_rho_outcomes) + 2.5
  )

  # Export PNG and PDF versions.
  ggsave(
    file.path(out_dir, "heatmap_spearman_strong_correlations_absrho_gt_0.7.png"),
    p_strong_rho_heatmap,
    width = strong_rho_plot_width,
    height = strong_rho_plot_height,
    dpi = 400,
    limitsize = FALSE,
    bg = "white"
  )

  ggsave(
    file.path(out_dir, "heatmap_spearman_strong_correlations_absrho_gt_0.7.pdf"),
    p_strong_rho_heatmap,
    width = strong_rho_plot_width,
    height = strong_rho_plot_height,
    limitsize = FALSE,
    bg = "white"
  )

  # Export the exact correlations displayed in the heatmap.
  readr::write_csv(
    strong_rho_data %>%
      arrange(outcome, desc(abs(correlation_median))) %>%
      select(
        outcome,
        predictor,
        method,
        correlation_median,
        correlation_q025,
        correlation_q975
      ),
    file.path(out_dir, "spearman_strong_correlations_absrho_gt_0.7.csv")
  )

  print(p_strong_rho_heatmap)

  message(
    "\nStrong-correlation heatmap exported. Number of displayed correlations: ",
    nrow(strong_rho_data)
  )

} else {

  message(
    "No posterior-median Spearman correlations exceeded |rho| > ",
    strong_rho_threshold,
    ". No strong-correlation heatmap was exported."
  )
}


# =============================================================================
# 5. GEOCHEMICAL-PARAMETER CORRELATIONS ACROSS THE 21 FIELD PLOTS
# =============================================================================
# This is a separate analysis from the SoilR-posterior correlations above.
# It calculates pairwise Spearman correlations among plot-level geochemical
# variables in integrated_geochemistry_for_bayesian.csv (one row per plot).
# It does NOT use treatment means or SoilR posterior parameters.
# Only cells with |rho| > 0.7 are coloured and labelled in the heatmap.
# Correlations are descriptive/exploratory; no p-values are used as filters.
# =============================================================================

geochem_input_file <- here::here(
  "outputs",
  "integrated_geochemistry_for_bayesian.csv"
)

geochem_corr_dir <- here::here(
  "outputs",
  "geochemical_parameter_correlations"
)
dir.create(
  geochem_corr_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(geochem_input_file)) {
  stop(
    "Cannot find plot-level geochemistry file: ", geochem_input_file,
    "\nExpected outputs/integrated_geochemistry_for_bayesian.csv."
  )
}

geochem_plot_data <- readr::read_csv(
  geochem_input_file,
  show_col_types = FALSE,
  na = c("", "NA", "#VALUE!")
)

if (!all(c("sample", "Treatment") %in% names(geochem_plot_data))) {
  stop("The integrated geochemistry file must contain 'sample' and 'Treatment'.")
}

geochem_plot_data <- geochem_plot_data %>%
  mutate(sample = suppressWarnings(as.integer(as.character(sample)))) %>%
  filter(!is.na(sample))

if (anyDuplicated(geochem_plot_data$sample)) {
  stop(
    "The integrated geochemistry file has more than one row per plot. ",
    "Resolve duplicate sample IDs before calculating plot-level correlations."
  )
}

if (nrow(geochem_plot_data) != 21L ||
    !setequal(geochem_plot_data$sample, 1:21)) {
  stop(
    "Expected exactly 21 plot-level rows with sample IDs 1-21; found ",
    nrow(geochem_plot_data), " rows. Check the input dataset."
  )
}

# Keep geochemical and related soil-property measurements, while excluding
# identifiers, treatment metadata, carbon concentrations/stocks and d14C.
# The patterns cover soil chemistry, CEC/exchangeable cations, oxalate/DCB
# pools and ratios, Tessier fractions, aggregate-stability metrics and FTIR.
geochem_variable_pattern <- paste(
  c(
    "^soil_(pH|EC)$",
    "^CEC_",
    "^(ox_|dcb_)",
    "_DCB_minus_ox_mg_g$",
    "_ox_over_DCB$",
    "^(Fe|Al)_ox_over_Si_ox$",
    "^Tessier_",
    "^(GMD|MWD|D)_",
    "^FTIR_"
  ),
  collapse = "|"
)

geochem_variable_names <- names(geochem_plot_data)[
  stringr::str_detect(names(geochem_plot_data), geochem_variable_pattern)
]

if (length(geochem_variable_names) < 2L) {
  stop(
    "Fewer than two geochemical variables matched the selection patterns. ",
    "Check the column names in integrated_geochemistry_for_bayesian.csv."
  )
}

# Retain numeric variables with at least three finite plot observations and
# non-zero variance. Missing values are handled pairwise in each correlation.
geochem_numeric <- geochem_plot_data %>%
  dplyr::select(all_of(geochem_variable_names)) %>%
  mutate(across(everything(), ~ suppressWarnings(as.numeric(.x)))) %>%
  select(where(~ {
    x <- .x[is.finite(.x)]
    length(x) >= 3L && is.finite(stats::sd(x)) && stats::sd(x) > 0
  }))

if (ncol(geochem_numeric) < 2L) {
  stop("Fewer than two usable numeric geochemical variables remain.")
}

geochem_vars <- names(geochem_numeric)
strong_rho_cutoff <- 0.7

# Calculate pairwise Spearman rho and the number of plots contributing to
# each pair. With missing data, pairwise n may be less than 21.
geochem_cor_matrix <- stats::cor(
  geochem_numeric,
  method = "spearman",
  use = "pairwise.complete.obs"
)

geochem_n_matrix <- matrix(
  NA_integer_,
  nrow = length(geochem_vars),
  ncol = length(geochem_vars),
  dimnames = list(geochem_vars, geochem_vars)
)

for (i in seq_along(geochem_vars)) {
  for (j in seq_along(geochem_vars)) {
    geochem_n_matrix[i, j] <- sum(
      is.finite(geochem_numeric[[geochem_vars[i]]]) &
        is.finite(geochem_numeric[[geochem_vars[j]]])
    )
  }
}

# Long-format symmetric matrix for plotting. The diagonal is omitted.
geochem_heatmap_data <- tidyr::expand_grid(
  variable_x = geochem_vars,
  variable_y = geochem_vars
) %>%
  filter(variable_x != variable_y) %>%
  mutate(
    rho = purrr::map2_dbl(
      variable_x,
      variable_y,
      ~ geochem_cor_matrix[.x, .y]
    ),
    n_pair = purrr::map2_int(
      variable_x,
      variable_y,
      ~ geochem_n_matrix[.x, .y]
    ),
    strong_rho = if_else(
      is.finite(rho) & abs(rho) > strong_rho_cutoff,
      rho,
      NA_real_
    ),
    rho_label = if_else(
      is.finite(rho) & abs(rho) > strong_rho_cutoff,
      sprintf("%.2f", rho),
      ""
    )
  ) %>%
  mutate(
    variable_x = factor(variable_x, levels = geochem_vars),
    variable_y = factor(variable_y, levels = rev(geochem_vars))
  )

p_geochem_correlations <- ggplot(
  geochem_heatmap_data,
  aes(x = variable_x, y = variable_y, fill = strong_rho)
) +
  geom_tile(colour = "grey88", linewidth = 0.25) +
  geom_text(
    aes(label = rho_label),
    colour = "black",
    size = 2.7,
    na.rm = TRUE
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-1, 1),
    na.value = "white",
    name = "Spearman rho"
  ) +
  coord_fixed() +
  labs(
    title = "Correlations among geochemical parameters",
    subtitle = paste0(
      "21 Malle field plots; only |Spearman rho| > ",
      strong_rho_cutoff,
      " shown and labelled"
    ),
    x = NULL,
    y = NULL,
    caption = paste(
      "Pairwise-complete plot-level observations; n is at most 21 and may vary by pair.",
      "Descriptive associations only; no p-value or significance filter applied."
    )
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", colour = "black"),
    plot.subtitle = element_text(colour = "black"),
    plot.caption = element_text(colour = "black", size = 8),
    axis.text.x = element_text(
      angle = 60, hjust = 1, vjust = 1, colour = "black", size = 7
    ),
    axis.text.y = element_text(colour = "black", size = 7),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(colour = "black"),
    legend.text = element_text(colour = "black")
  )

# Export heatmap in publication-friendly raster and vector formats.
geochem_plot_width <- max(12, min(22, 0.32 * length(geochem_vars) + 5))
geochem_plot_height <- geochem_plot_width

ggsave(
  file.path(
    geochem_corr_dir,
    "heatmap_geochemical_parameters_spearman_absrho_gt_0.7.png"
  ),
  p_geochem_correlations,
  width = geochem_plot_width,
  height = geochem_plot_height,
  dpi = 400,
  limitsize = FALSE,
  bg = "white"
)

ggsave(
  file.path(
    geochem_corr_dir,
    "heatmap_geochemical_parameters_spearman_absrho_gt_0.7.pdf"
  ),
  p_geochem_correlations,
  width = geochem_plot_width,
  height = geochem_plot_height,
  limitsize = FALSE,
  bg = "white"
)

# Export the unique strong pairs (one row per pair) with pairwise sample size.
geochem_strong_pairs <- geochem_heatmap_data %>%
  mutate(
    x_index = match(as.character(variable_x), geochem_vars),
    y_index = match(as.character(variable_y), geochem_vars)
  ) %>%
  filter(
    x_index < y_index,
    is.finite(rho),
    abs(rho) > strong_rho_cutoff
  ) %>%
  transmute(
    variable_1 = as.character(variable_x),
    variable_2 = as.character(variable_y),
    spearman_rho = rho,
    n_plots = n_pair
  ) %>%
  arrange(desc(abs(spearman_rho)))

readr::write_csv(
  geochem_strong_pairs,
  file.path(
    geochem_corr_dir,
    "geochemical_parameter_pairs_spearman_absrho_gt_0.7.csv"
  )
)

print(p_geochem_correlations)
message(
  "Geochemical correlation heatmap complete: ",
  nrow(geochem_strong_pairs),
  " unique variable pairs with |Spearman rho| > ",
  strong_rho_cutoff,
  ". Outputs saved to: ", geochem_corr_dir
)
