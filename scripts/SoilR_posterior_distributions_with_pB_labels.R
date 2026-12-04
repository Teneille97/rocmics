
# =============================================================================
# MALLE ERW: SoilR posterior treatment distributions (plot-only)
#
# Reads the saved treatment-level SoilR posterior/persistence draws.
# Does NOT refit MCMC models or recalculate SoilR ages/transit times.
#
# Figures:
#   Figure 1: decomposition rates (kf, ki, ks) + transfer coefficients
#             (alpha_fi, alpha_is)
#   Figure 2: pool mean ages (fPOM, oPOM, MAOM) + all three system
#             transit-time summaries (mean, median, 95th percentile)
#
# Displays posterior distributions for Control and all four treatments.
# Treatment-vs-Control probabilities are calculated by independently
# sampling from the separately fitted treatment-level posterior distributions.
# This is appropriate here because each treatment model was fitted separately;
# the draws are not paired by MCMC iteration and are not plot replicates.
#
# pB = 1 - max[P(Treatment > Control), P(Treatment < Control)]
# pB is a symmetric Bayesian directional-comparison measure, not a
# frequentist p-value.
# =============================================================================


suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(patchwork)
})

set.seed(20261204)


# -----------------------------------------------------------------------------
# 1. Paths
# -----------------------------------------------------------------------------

input_dir <- here::here(
  "outputs",
  "Bayesian_SoilR_Treatment_Comparisons",
  "posterior_draws"
)

rds_file <- file.path(
  input_dir,
  "SoilR_parameter_and_persistence_posterior_draws.rds"
)

csv_file <- file.path(
  input_dir,
  "SoilR_parameter_and_persistence_posterior_draws.csv"
)

plots_dir <- here::here(
  "outputs",
  "final_plots_main",
  "soilR_parameter_distributions"
)

dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

if (file.exists(rds_file)) {
  persistence_draws <- readRDS(rds_file)
} else if (file.exists(csv_file)) {
  persistence_draws <- readr::read_csv(csv_file, show_col_types = FALSE)
} else {
  stop(
    "Could not find the saved SoilR posterior draws. Expected either:\n",
    rds_file, "\n or \n", csv_file,
    "\nRun the SoilR treatment-comparison script first to generate them."
  )
}

persistence_draws <- as_tibble(persistence_draws)

required_columns <- c(
  "Treatment", "kf", "ki", "ks", "alpha_fi", "alpha_is",
  "fPOM_age", "oPOM_age", "MAOM_age",
  "system_transit_time", "system_transit_time_median",
  "system_transit_time_q95"
)

missing_columns <- setdiff(required_columns, names(persistence_draws))

if (length(missing_columns)) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}


# -----------------------------------------------------------------------------
# 2. Labels, order, colours and response groupings
# -----------------------------------------------------------------------------

treatment_order <- c("Control", "Lime", "HB 50", "EG 50", "BD 50")

treatment_colours <- c(
  "Control" = "#777777",
  "Lime" = "#78A641",
  "HB 50" = "#C65A9E",
  "EG 50" = "#D99A16",
  "BD 50" = "#2878B5"
)

treatment_display <- c(
  "Control" = "Control",
  "Lime" = "Lime",
  "HB 50" = "Hühnerberg",
  "EG 50" = "Eifelgold",
  "BD 50" = "Bolsdorfer"
)

outcome_labels <- c(
  kf = "fPOM decomposition rate, kf (yr\u207b\u00b9)",
  ki = "oPOM decomposition rate, ki (yr\u207b\u00b9)",
  ks = "MAOM decomposition rate, ks (yr\u207b\u00b9)",
  alpha_fi = "fPOM \u2192 oPOM transfer coefficient, \u03b1fi",
  alpha_is = "oPOM \u2192 MAOM transfer coefficient, \u03b1is",
  fPOM_age = "fPOM mean age (years)",
  oPOM_age = "oPOM mean age (years)",
  MAOM_age = "MAOM mean age (years)",
  system_transit_time = "Mean transit time (years)",
  system_transit_time_median = "Median transit time (years)",
  system_transit_time_q95 = "95th percentile transit time (years)"
)

plot_groups <- list(
  Decomposition_Rates = c("kf", "ki", "ks"),
  Transfer_Coefficients = c("alpha_fi", "alpha_is"),
  Pool_Mean_Ages = c("fPOM_age", "oPOM_age", "MAOM_age"),
  System_Transit_Time = c(
    "system_transit_time",
    "system_transit_time_median",
    "system_transit_time_q95"
  )
)

figure_1_left <- plot_groups$Decomposition_Rates
figure_1_right <- plot_groups$Transfer_Coefficients
figure_2_left <- plot_groups$Pool_Mean_Ages
figure_2_right <- plot_groups$System_Transit_Time


# Match the revised geochemistry posterior-density styling.

density_alpha <- 0.20
density_linewidth <- 0.85

common_theme <- theme_bw(base_size = 18) +
  theme(
    plot.title = element_text(
      face = "bold", size = 20, colour = "black"
    ),
    plot.subtitle = element_text(size = 15, colour = "black"),
    axis.title.x = element_text(size = 17, colour = "black"),
    axis.title.y = element_text(size = 17, colour = "black"),
    axis.text.x = element_text(size = 14, colour = "black"),
    axis.text.y = element_text(size = 14, colour = "black"),
    strip.text = element_text(
      face = "bold", size = 15, colour = "black"
    ),
    strip.background = element_rect(
      fill = "grey92", colour = "grey40", linewidth = 0.5
    ),
    legend.title = element_text(size = 15, face = "bold"),
    legend.text = element_text(size = 14),
    legend.position = "bottom",
    legend.key.width = grid::unit(1.1, "cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(
      colour = "grey88", linewidth = 0.35
    ),
    panel.spacing = grid::unit(1.0, "lines"),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(9, 10, 9, 10)
  )


# -----------------------------------------------------------------------------
# 3. Prepare posterior draws in long format
# -----------------------------------------------------------------------------

posterior_plot_data <- persistence_draws %>%
  mutate(
    Treatment = as.character(Treatment),
    Treatment = factor(Treatment, levels = treatment_order)
  ) %>%
  pivot_longer(
    cols = all_of(unname(unlist(plot_groups))),
    names_to = "Response",
    values_to = "Value"
  ) %>%
  filter(
    !is.na(Treatment),
    is.finite(Value)
  ) %>%
  mutate(
    Response = factor(
      Response,
      levels = names(outcome_labels),
      labels = unname(outcome_labels[names(outcome_labels)])
    )
  )


# Check that all treatments are represented for each response.

treatment_coverage <- posterior_plot_data %>%
  distinct(Response, Treatment) %>%
  count(Response, name = "n_treatments")

incomplete <- treatment_coverage %>%
  filter(n_treatments != 5)

if (nrow(incomplete)) {
  warning(
    "Some responses do not contain all five treatments: ",
    paste(as.character(incomplete$Response), collapse = ", ")
  )
}


# -----------------------------------------------------------------------------
# 4. Treatment medians and independent-posterior comparison probabilities
# -----------------------------------------------------------------------------

posterior_medians <- posterior_plot_data %>%
  group_by(Response, Treatment) %>%
  summarise(
    n_draws = n(),
    posterior_median = median(Value),
    posterior_mean = mean(Value),
    lower_95 = quantile(Value, 0.025),
    upper_95 = quantile(Value, 0.975),
    .groups = "drop"
  )

n_probability_draws <- 100000L

get_values <- function(response_label, treatment_label) {
  posterior_plot_data %>%
    filter(
      as.character(Response) == response_label,
      as.character(Treatment) == treatment_label
    ) %>%
    pull(Value) %>%
    .[is.finite(.)]
}

response_keys <- names(outcome_labels)

probability_results <- purrr::map_dfr(
  response_keys,
  function(response_key) {
    
    response_label <- unname(outcome_labels[[response_key]])
    control_values <- get_values(response_label, "Control")
    
    if (length(control_values) < 2L) {
      stop("Insufficient Control draws for ", response_key)
    }
    
    purrr::map_dfr(
      setdiff(treatment_order, "Control"),
      function(trt) {
        
        treatment_values <- get_values(response_label, trt)
        
        if (length(treatment_values) < 2L) {
          stop(
            "Insufficient posterior draws for ",
            response_key, " / ", trt
          )
        }
        
        # The treatment-specific models were fitted independently.
        # Therefore, draw independently from each posterior; do not pair
        # by row or MCMC iteration.
        
        control_sample <- sample(
          control_values,
          n_probability_draws,
          replace = TRUE
        )
        
        treatment_sample <- sample(
          treatment_values,
          n_probability_draws,
          replace = TRUE
        )
        
        p_greater <- mean(treatment_sample > control_sample)
        p_lower <- mean(treatment_sample < control_sample)
        
        p_b <- 1 - max(p_greater, p_lower)
        
        tibble(
          Response = response_key,
          Treatment = trt,
          Comparison = paste(treatment_display[[trt]], "vs Control"),
          P_Treatment_greater_than_Control = p_greater,
          P_Treatment_lower_than_Control = p_lower,
          pB = p_b,
          n_independent_posterior_comparisons = n_probability_draws
        )
      }
    )
  }
)


# Export posterior summaries using the original response variable names.

posterior_medians_export <- posterior_medians %>%
  mutate(
    Response = names(outcome_labels)[
      match(as.character(Response), unname(outcome_labels))
    ],
    Treatment = as.character(Treatment)
  )

probability_results <- probability_results %>%
  left_join(
    posterior_medians_export %>%
      dplyr::select(
        Response, Treatment, posterior_median, lower_95, upper_95
      ),
    by = c("Response", "Treatment")
  )

readr::write_csv(
  posterior_medians_export,
  file.path(plots_dir, "SoilR_posterior_treatment_summaries.csv")
)

readr::write_csv(
  probability_results,
  file.path(plots_dir, "SoilR_treatment_vs_Control_probabilities_pB.csv")
)


# -----------------------------------------------------------------------------
# 5. Density panel function
# -----------------------------------------------------------------------------

make_density_panel <- function(
    data,
    responses,
    panel_title,
    show_legend = TRUE
) {
  
  response_labels <- unname(outcome_labels[responses])
  
  plot_data <- data %>%
    filter(as.character(Response) %in% response_labels) %>%
    mutate(
      Response = factor(
        as.character(Response),
        levels = response_labels
      )
    )
  
  median_data <- posterior_medians %>%
    filter(as.character(Response) %in% response_labels) %>%
    mutate(
      Response = factor(
        as.character(Response),
        levels = response_labels
      )
    )
  
  if (!nrow(plot_data)) {
    stop("No posterior draws available for panel: ", panel_title)
  }
  
  
  # Put each treatment's Bayesian pB value directly above its own density.
  # Control is the reference and therefore has no treatment-vs-Control pB.
  
  label_data <- probability_results %>%
    filter(Response %in% responses) %>%
    mutate(
      Response = factor(
        unname(outcome_labels[as.character(Response)]),
        levels = response_labels
      ),
      Treatment = factor(
        Treatment,
        levels = setdiff(treatment_order, "Control")
      ),
      p_label = paste0("p = ", sprintf("%.2f", pB))
    ) %>%
    left_join(
      plot_data %>%
        group_by(Response, Treatment) %>%
        summarise(
          label_x = median(Value, na.rm = TRUE),
          .groups = "drop"
        ),
      by = c("Response", "Treatment")
    ) %>%
    group_by(Response) %>%
    mutate(
      panel_density_max = max(
        vapply(
          split(
            plot_data$Value[
              as.character(plot_data$Response) ==
                as.character(first(Response))
            ],
            as.character(
              plot_data$Treatment[
                as.character(plot_data$Response) ==
                  as.character(first(Response))
              ]
            )
          ),
          function(x) {
            x <- x[is.finite(x)]
            
            if (length(x) < 2) {
              return(0)
            }
            
            max(stats::density(x)$y)
          },
          numeric(1)
        ),
        na.rm = TRUE
      ),
      treatment_rank = match(
        as.character(Treatment),
        setdiff(treatment_order, "Control")
      ),
      label_y = panel_density_max *
        (1.08 + 0.12 * (treatment_rank - 1))
    ) %>%
    ungroup()
  
  
  # Density distributions, dotted posterior medians and pB labels.
  
  ggplot(
    plot_data,
    aes(
      x = Value,
      fill = Treatment,
      colour = Treatment
    )
  ) +
    
    geom_density(
      alpha = density_alpha,
      linewidth = density_linewidth,
      adjust = 1,
      na.rm = TRUE
    ) +
    
    # Vertical dotted lines indicate posterior medians.
    
    geom_vline(
      data = median_data,
      aes(
        xintercept = posterior_median,
        colour = Treatment
      ),
      linewidth = 0.55,
      linetype = "dotted",
      show.legend = FALSE
    ) +
    
    # Bayesian pB labels displayed directly on the density plots.
    
    geom_text(
      data = label_data,
      aes(
        x = label_x,
        y = label_y,
        label = p_label,
        colour = Treatment
      ),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 5.4,
      vjust = 0,
      show.legend = FALSE
    ) +
    
    facet_wrap(
      ~ Response,
      scales = "free",
      ncol = 1
    ) +
    
    scale_fill_manual(
      values = treatment_colours,
      breaks = treatment_order,
      labels = treatment_display[treatment_order],
      drop = FALSE,
      name = "Treatment"
    ) +
    
    scale_colour_manual(
      values = treatment_colours,
      breaks = treatment_order,
      labels = treatment_display[treatment_order],
      drop = FALSE,
      name = "Treatment"
    ) +
    
    labs(
      title = panel_title,
      x = "Posterior value",
      y = "Posterior density"
    ) +
    
    common_theme +
    
    # Retain the original 0.15 upper expansion.
    
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.15))
    ) +
    
    theme(
      plot.title = element_text(size = 18, face = "bold"),
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 12.5),
      strip.text = element_text(size = 13.5),
      legend.position = if (show_legend) "bottom" else "none"
    )
}


# -----------------------------------------------------------------------------
# 6. Composite figure helper
# -----------------------------------------------------------------------------

save_two_panel_figure <- function(
    panel_a,
    panel_b,
    figure_title,
    filename,
    width,
    height
) {
  
  combined <- (panel_a | panel_b) +
    plot_layout(
      ncol = 2,
      widths = c(1.15, 1),
      guides = "collect"
    ) +
    plot_annotation(
      title = figure_title,
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(
          face = "bold", size = 21, colour = "black"
        ),
        plot.tag = element_text(
          face = "bold", size = 17, colour = "black"
        )
      )
    ) &
    theme(legend.position = "bottom")
  
  ggsave(
    file.path(plots_dir, paste0(filename, ".png")),
    combined,
    width = width,
    height = height,
    dpi = 400,
    bg = "white"
  )
  
  ggsave(
    file.path(plots_dir, paste0(filename, ".pdf")),
    combined,
    width = width,
    height = height,
    bg = "white"
  )
  
  print(combined)
  
  combined
}


# -----------------------------------------------------------------------------
# 7. Figure 1: decomposition rates + transfer coefficients
# -----------------------------------------------------------------------------

p_decomposition <- make_density_panel(
  posterior_plot_data,
  figure_1_left,
  "Decomposition rates"
)

p_transfer <- make_density_panel(
  posterior_plot_data,
  figure_1_right,
  "Transfer coefficients"
)

figure_1_decomposition_transfer <- save_two_panel_figure(
  p_decomposition,
  p_transfer,
  "SoilR posterior treatment distributions: decomposition and transfer",
  "SoilR_fig1_decomposition_transfer",
  width = 16,
  height = 11
)


# -----------------------------------------------------------------------------
# 8. Figure 2: pool mean ages + all three transit-time summaries
# -----------------------------------------------------------------------------

p_pool_ages <- make_density_panel(
  posterior_plot_data,
  figure_2_left,
  "Mean carbon-pool ages"
)

p_transit_time <- make_density_panel(
  posterior_plot_data,
  figure_2_right,
  "System transit time: mean, median and 95th percentile"
)

figure_2_ages_transit_time <- save_two_panel_figure(
  p_pool_ages,
  p_transit_time,
  "SoilR posterior treatment distributions: pool ages and transit time",
  "SoilR_fig2_ages_transit_time",
  width = 16,
  height = 13
)


# -----------------------------------------------------------------------------
# 9. Also save individual grouped figures
# -----------------------------------------------------------------------------

grouped_plots <- list(
  Decomposition_Rates = p_decomposition,
  Transfer_Coefficients = p_transfer,
  Pool_Mean_Ages = p_pool_ages,
  System_Transit_Time = p_transit_time
)

for (nm in names(grouped_plots)) {
  
  p <- grouped_plots[[nm]]
  
  ggsave(
    file.path(plots_dir, paste0("SoilR_", nm, ".png")),
    p,
    width = 9,
    height = if (nm == "Transfer_Coefficients") 8 else 10,
    dpi = 400,
    bg = "white"
  )
  
  ggsave(
    file.path(plots_dir, paste0("SoilR_", nm, ".pdf")),
    p,
    width = 9,
    height = if (nm == "Transfer_Coefficients") 8 else 10,
    bg = "white"
  )
}


# -----------------------------------------------------------------------------
# 10. Report
# -----------------------------------------------------------------------------

cat("\nSoilR posterior distribution plots saved to:\n")

cat(
  normalizePath(
    plots_dir,
    winslash = "/",
    mustWork = FALSE
  ),
  "\n\n"
)

cat("Transit-time outcomes included:\n")
cat("  - Mean: system_transit_time\n")
cat("  - Median: system_transit_time_median\n")
cat("  - 95th percentile: system_transit_time_q95\n\n")

cat("Treatment-versus-Control probability summaries:\n")

print(
  probability_results %>%
    mutate(
      across(
        c(
          P_Treatment_greater_than_Control,
          P_Treatment_lower_than_Control,
          pB
        ),
        ~ round(.x, 4)
      )
    ),
  n = Inf
)

cat("\nNo MCMC refitting or SoilR persistence recalculation was performed.\n")

cat(
  "The probability comparisons use independent draws ",
  "from separately fitted treatment posteriors.\n"
)
