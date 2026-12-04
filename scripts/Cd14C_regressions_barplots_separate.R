# =============================================================================
# MALLE ERW: PREDICTOR RELATIVE IMPORTANCE BAR PLOTS PER RESPONSE (STANDALONE)
#
# Purpose:
#   1. Load existing best-model coefficient CSV files (coefficients_*_bestmod.csv).
#   2. Compute relative predictor importance (%) from |standardised posterior mean|
#      coefficients (excluding intercepts).
#   3. Generate individual predictor-importance bar plots per response and
#      multi-panel figures grouped by response family (e.g., C pools, d14C pools),
#      excluding "all_responses".
#   4. Save PNG and PDF figures and CSV summaries to:
#        outputs/final_plots_main/regressions
#
# IMPORTANT:
#   - Standalone script: does NOT modify or regenerate observed-vs-predicted plots.
#   - Does NOT fit/refit models or run CmdStanR/projpred.
#   - Reads existing *_bestmod.csv files only.
# =============================================================================


# =============================================================================
# 1. PACKAGES
# =============================================================================

required_packages <- c(
  "tidyverse",
  "patchwork",
  "scales"
)

missing_packages <- required_packages[
  !required_packages %in% installed.packages()[, "Package"]
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

invisible(
  lapply(required_packages, library, character.only = TRUE)
)


# =============================================================================
# 2. PATHS, RESPONSE GROUPS, AND FONT SCALES
# =============================================================================

plot_base_size <- 14
importance_label_size <- 4.2

project_dir <- normalizePath(
  "C:/Users/tnel/OneDrive - Universiteit Antwerpen/Documents/rocmics",
  winslash = "/",
  mustWork = TRUE
)

setwd(project_dir)

# Input directory containing best-model coefficient CSVs
tables_dir <- file.path(
  project_dir,
  "outputs",
  "bayesian_C_d14C_predictions_withftir",
  "best_model",
  "tables"
)

# Target output directory: outputs/final_plots_main/regressions
output_dir <- file.path(
  project_dir,
  "outputs",
  "final_plots_main",
  "regressions"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(tables_dir)) {
  stop("Best-model tables directory does not exist: ", tables_dir)
}

# Response panels (each entry creates a multi-panel figure for those responses)
response_panels <- list(
  C_pools = c("C_Bulk", "C_fPOM", "C_oPOM", "C_MAOM"),
  d14C_pools = c(
    "d14C_2026_Bulk",
    "d14C_2026_fPOM",
    "d14C_2026_oPOM",
    "d14C_2026_MAOM"
  )
)

message("Project directory: ", project_dir)
message("Input best-model tables: ", tables_dir)
message("Output regressions directory: ", output_dir)


# =============================================================================
# 3. VARIABLE DISPLAY LABELS
# =============================================================================

variable_labels <- c(
  # Aggregate stability
  "GMD_h2o" = "GMD-H₂O (mm)",
  "D_h2o" = "D-H₂O",
  "MWD_h2o" = "MWD-H₂O (mm)",
  "GMD_oxalate_over_h2o" = "GMD-Oxalate / GMD-H₂O",
  "D_oxalate_over_h2o" = "D-Oxalate / D-H₂O",
  "MWD_oxalate_over_h2o" = "MWD-Oxalate / MWD-H₂O",
  
  # Carbon and radiocarbon
  "C_Bulk" = "Bulk Carbon (%)",
  "C_MAOM" = "MAOM Carbon (%)",
  "C_oPOM" = "oPOM Carbon (%)",
  "C_fPOM" = "fPOM Carbon (%)",
  "d14C_2026_Bulk" = "Bulk Δ¹⁴C (‰)",
  "D14C_2026_Bulk" = "Bulk Δ¹⁴C (‰)",
  "d14C_2026_MAOM" = "MAOM Δ¹⁴C (‰)",
  "D14C_2026_MAOM" = "MAOM Δ¹⁴C (‰)",
  "d14C_2026_oPOM" = "oPOM Δ¹⁴C (‰)",
  "D14C_2026_oPOM" = "oPOM Δ¹⁴C (‰)",
  "d14C_2026_fPOM" = "fPOM Δ¹⁴C (‰)",
  "D14C_2026_fPOM" = "fPOM Δ¹⁴C (‰)",
  
  # CEC and exchangeable cations
  "CEC_CEC" = "CEC",
  "CEC_Base_saturation" = "Base saturation (%)",
  "CEC_H" = "Exchangeable H",
  "CEC_Ca" = "Exchangeable Ca",
  "CEC_K" = "Exchangeable K",
  "CEC_Mg" = "Exchangeable Mg",
  "CEC_Na" = "Exchangeable Na",
  "CEC_Mn" = "Exchangeable Mn",
  
  # FTIR
  "FTIR_delta_aromatic" = "Aromatic",
  "FTIR_delta_Carbonate_bend" = "Carbonate bend",
  "FTIR_delta_carbonate_stretch" = "Carbonate stretch",
  "FTIR_delta_carbonate stretch" = "Carbonate stretch",
  "FTIR_delta_carbonyl" = "Carbonyl",
  "FTIR_delta_Alphatic_total" = "Aliphatic",
  "FTIR_delta_Aliphatic_total" = "Aliphatic",
  "FTIR_delta_COO_total" = "Carboxylic",
  "FTIR_delta_polysaccharide" = "Polysaccharide",
  "FTIR_delta_poorly_crystalline" = "Amorphous",
  "FTIR_delta_Silicate" = "Silicate",
  "FTIR_delta_total_area" = "Total",
  
  # Oxalate / DCB ratios
  "Fe_ox_over_DCB" = "Fe-ox / Fe-DCB",
  "Al_ox_over_DCB" = "Al-ox / Al-DCB",
  "Mn_ox_over_DCB" = "Mn-ox / Mn-DCB",
  "Si_ox_over_DCB" = "Si-ox / Si-DCB",
  "Fe_ox_over_Si_ox" = "Fe-ox / Si-ox",
  "Al_ox_over_Si_ox" = "Al-ox / Si-ox",
  
  # Soil chemistry
  "soil_pH" = "Soil pH",
  "soil_EC" = "Soil EC (μS cm⁻¹)",
  
  # Tessier fractions
  "Tessier_Acetic_Ca_mg_g" = "Ca-Acetic",
  "Tessier_Acetic_Na_mg_g" = "Na-Acetic",
  "Tessier_Acetic_Mg_mg_g" = "Mg-Acetic",
  "Tessier_Acetic_K_mg_g" = "K-Acetic",
  "Tessier_H2O2_Ca_mg_g" = "Ca-H₂O₂",
  "Tessier_H2O2_Na_mg_g" = "Na-H₂O₂",
  "Tessier_H2O2_Mg_mg_g" = "Mg-H₂O₂",
  "Tessier_H2O2_K_mg_g" = "K-H₂O₂",
  "Tessier_Hydroxylamine_Ca_mg_g" = "Ca-Hydroxylamine",
  "Tessier_Hydroxylamine_Na_mg_g" = "Na-Hydroxylamine",
  "Tessier_Hydroxylamine_Mg_mg_g" = "Mg-Hydroxylamine",
  "Tessier_Hydroxylamine_K_mg_g" = "K-Hydroxylamine",
  "Tessier_Hydroxylamine_Fe_mg_g" = "Fe-Hydroxylamine",
  "Tessier_Hydroxylamine_Si_mg_g" = "Si-Hydroxylamine",
  
  "pH_Oct2023" = "pH Oct 2023",
  "Al_Oct2023" = "Al Oct 2023",
  "Mn_Oct2023" = "Mn Oct 2023"
)

get_variable_labels <- function(variable_names) {
  variable_names <- as.character(variable_names)
  labels <- unname(variable_labels[variable_names])
  missing_labels <- is.na(labels)
  labels[missing_labels] <- variable_names[missing_labels]
  labels
}

get_variable_label <- function(variable_name) {
  get_variable_labels(variable_name)
}


# =============================================================================
# 4. HELPER FUNCTIONS
# =============================================================================

identify_predictor_column <- function(coef_data) {
  possible_columns <- c(
    "term",
    "predictor",
    "variable",
    "parameter",
    "Parameter"
  )
  found <- intersect(possible_columns, names(coef_data))
  if (length(found) == 0) {
    stop(
      "Could not identify predictor column in coefficient CSV. Expected one of: ",
      paste(possible_columns, collapse = ", ")
    )
  }
  found[1]
}

identify_estimate_column <- function(coef_data) {
  possible_columns <- c(
    "Estimate",
    "estimate",
    "mean",
    "posterior_mean"
  )
  found <- intersect(possible_columns, names(coef_data))
  if (length(found) == 0) {
    stop(
      "Could not identify standardised coefficient column. Expected one of: ",
      paste(possible_columns, collapse = ", ")
    )
  }
  found[1]
}

is_intercept <- function(x) {
  tolower(trimws(as.character(x))) %in% c(
    "intercept",
    "(intercept)",
    "constant",
    "alpha",
    "beta0"
  )
}

calculate_relative_importance <- function(coef_data, zero_tolerance = 1e-8) {
  predictor_column <- identify_predictor_column(coef_data)
  estimate_column <- identify_estimate_column(coef_data)
  
  importance_data <- coef_data %>%
    transmute(
      predictor = as.character(.data[[predictor_column]]),
      Estimate = as.numeric(.data[[estimate_column]])
    ) %>%
    filter(
      !is.na(predictor),
      is.finite(Estimate),
      !is_intercept(predictor)
    ) %>%
    group_by(predictor) %>%
    summarise(
      Estimate = mean(Estimate, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(abs(Estimate) > zero_tolerance) %>%
    mutate(absolute_estimate = abs(Estimate))
  
  total_absolute_estimate <- sum(
    importance_data$absolute_estimate,
    na.rm = TRUE
  )
  
  if (
    nrow(importance_data) == 0 ||
    !is.finite(total_absolute_estimate) ||
    total_absolute_estimate == 0
  ) {
    return(
      tibble(
        predictor = character(),
        Estimate = numeric(),
        absolute_estimate = numeric(),
        relative_importance = numeric()
      )
    )
  }
  
  importance_data %>%
    mutate(
      relative_importance =
        absolute_estimate / total_absolute_estimate * 100
    ) %>%
    arrange(relative_importance)
}

identify_model_id_from_coef_filename <- function(file_name) {
  base <- basename(file_name)
  base <- sub("^coefficients_", "", base)
  base <- sub("\\.csv$", "", base)
  base
}

identify_response_from_model_id <- function(model_id) {
  sub("_bestmod$", "", model_id)
}

response_key <- function(x) {
  tolower(gsub("[^[:alnum:]]", "", x))
}


# =============================================================================
# 5. THEME AND IMPORTANCE BAR PLOT FUNCTION
# =============================================================================

theme_importance_bar <- function(base_size = plot_base_size) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = rel(1.15),
        hjust = 0,
        colour = "black"
      ),
      plot.subtitle = element_text(
        size = rel(0.88),
        hjust = 0,
        colour = "grey30"
      ),
      axis.title.x = element_text(
        face = "bold",
        size = rel(0.98),
        colour = "black"
      ),
      axis.title.y = element_blank(),
      axis.text.x = element_text(
        size = rel(0.92),
        colour = "black"
      ),
      axis.text.y = element_text(
        size = rel(0.95),
        colour = "black"
      ),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.65),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(
        colour = "grey88",
        linetype = "dashed",
        linewidth = 0.35
      ),
      plot.margin = margin(10, 22, 10, 10)
    )
}

plot_predictor_importance_bar <- function(
    importance_data,
    response,
    model_id = NULL,
    bar_fill = scales::alpha("grey82", 0.38),
    bar_outline = "black"
) {
  if (nrow(importance_data) == 0) {
    return(
      ggplot() +
        annotate(
          "text",
          x = 0.5,
          y = 0.5,
          label = paste0("No predictors for ", get_variable_label(response)),
          size = 4.5
        ) +
        labs(title = get_variable_label(response)) +
        theme_void()
    )
  }
  
  plot_data <- importance_data %>%
    arrange(relative_importance) %>%
    mutate(
      predictor_label = get_variable_labels(predictor),
      predictor_label = make.unique(predictor_label, sep = " "),
      predictor_label = factor(predictor_label, levels = predictor_label)
    )
  
  max_val <- max(plot_data$relative_importance, na.rm = TRUE)
  
  subtitle_txt <- if (!is.null(model_id) && nzchar(model_id)) {
    paste0("Best model: ", model_id)
  } else {
    "Relative importance (% of sum |standardised mean|)"
  }
  
  ggplot(
    plot_data,
    aes(x = relative_importance, y = predictor_label)
  ) +
    geom_col(
      fill = bar_fill,
      colour = bar_outline,
      linewidth = 0.65,
      width = 0.58
    ) +
    geom_text(
      aes(label = sprintf("%.1f%%", relative_importance)),
      hjust = -0.15,
      size = importance_label_size,
      fontface = "bold",
      colour = "black"
    ) +
    scale_x_continuous(
      limits = c(0, max_val * 1.25),
      expand = expansion(mult = c(0, 0.02)),
      labels = function(x) paste0(x, "%")
    ) +
    labs(
      title = get_variable_label(response),
      subtitle = subtitle_txt,
      x = "Relative predictor importance (%)",
      y = NULL
    ) +
    theme_importance_bar(base_size = plot_base_size)
}


# =============================================================================
# 6. LOAD BEST-MODEL COEFFICIENT FILES AND BUILD PER-RESPONSE PLOTS
# =============================================================================

coef_files <- sort(
  list.files(
    path = tables_dir,
    pattern = "^coefficients_.*_bestmod\\.csv$",
    full.names = TRUE,
    recursive = FALSE
  )
)

if (length(coef_files) == 0) {
  stop(
    "No best-model coefficient CSV files (*_bestmod.csv) found in:\n  ",
    tables_dir
  )
}

message("Found ", length(coef_files), " best-model coefficient files.")

importance_list <- list()
individual_plots <- list()
predictor_counts <- integer()

for (f in coef_files) {
  model_id <- identify_model_id_from_coef_filename(f)
  response <- identify_response_from_model_id(model_id)
  
  coef_df <- tryCatch(
    readr::read_csv(f, show_col_types = FALSE, progress = FALSE),
    error = function(e) {
      warning("Failed reading ", basename(f), ": ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(coef_df)) next
  
  imp_df <- tryCatch(
    calculate_relative_importance(coef_df),
    error = function(e) {
      warning("Failed computing importance for ", model_id, ": ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(imp_df) || nrow(imp_df) == 0) {
    warning("No non-zero predictors for ", model_id, ". Skipping.")
    next
  }
  
  imp_df <- imp_df %>%
    mutate(
      model = model_id,
      response = response,
      response_label = get_variable_label(response),
      predictor_label = get_variable_labels(predictor)
    ) %>%
    select(
      model,
      response,
      response_label,
      predictor,
      predictor_label,
      Estimate,
      absolute_estimate,
      relative_importance
    ) %>%
    arrange(desc(relative_importance))
  
  importance_list[[response]] <- imp_df
  predictor_counts[[response]] <- nrow(imp_df)
  
  p_resp <- plot_predictor_importance_bar(
    importance_data = imp_df,
    response = response,
    model_id = model_id,
    bar_fill = scales::alpha("grey82", 0.38),
    bar_outline = "black"
  )
  individual_plots[[response]] <- p_resp
  
  # Save individual response importance barplot
  indiv_height <- max(4.2, 1.5 + 0.42 * nrow(imp_df))
  ggsave(
    filename = file.path(output_dir, paste0("importance_bar_", model_id, ".png")),
    plot = p_resp,
    width = 8.5,
    height = indiv_height,
    dpi = 400,
    bg = "white"
  )
  ggsave(
    filename = file.path(output_dir, paste0("importance_bar_", model_id, ".pdf")),
    plot = p_resp,
    width = 8.5,
    height = indiv_height,
    bg = "white"
  )
}

if (length(individual_plots) == 0) {
  stop("No valid importance plots were generated.")
}


# =============================================================================
# 7. SAVE MULTI-PANEL FIGURES PER RESPONSE GROUP (EXCLUDING "all_responses")
# =============================================================================

save_response_importance_panel <- function(
    responses,
    panel_name,
    plots_by_response,
    counts_by_response,
    out_dir,
    ncol = 2
) {
  if (identical(tolower(panel_name), "all_responses")) {
    return(invisible(NULL))
  }
  
  avail_keys <- response_key(names(plots_by_response))
  req_keys <- response_key(responses)
  matched_idx <- match(req_keys, avail_keys)
  matched_idx <- matched_idx[!is.na(matched_idx)]
  matched_responses <- names(plots_by_response)[matched_idx]
  
  if (length(matched_responses) == 0) {
    warning("No matching responses found for panel '", panel_name, "'. Skipping.")
    return(invisible(NULL))
  }
  
  panel_plots <- plots_by_response[matched_responses]
  n_panels <- length(panel_plots)
  nrows <- ceiling(n_panels / ncol)
  
  row_heights <- vapply(
    seq_len(nrows),
    function(r) {
      idx_start <- (r - 1) * ncol + 1
      idx_end <- min(r * ncol, n_panels)
      row_resps <- matched_responses[seq.int(idx_start, idx_end)]
      max_preds <- max(counts_by_response[row_resps], na.rm = TRUE)
      max(4.2, 1.4 + 0.38 * max_preds)
    },
    numeric(1)
  )
  
  panel_fig <- patchwork::wrap_plots(
    panel_plots,
    ncol = ncol,
    heights = row_heights
  ) +
    patchwork::plot_annotation(
      title = paste0("Relative Predictor Importance — ", gsub("_", " ", panel_name)),
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = rel(1.3),
          hjust = 0,
          colour = "black"
        )
      )
    )
  
  fig_width <- 8.2 * min(ncol, n_panels)
  fig_height <- sum(row_heights) + 0.8
  
  ggsave(
    filename = file.path(out_dir, paste0("importance_panel_", panel_name, ".png")),
    plot = panel_fig,
    width = fig_width,
    height = fig_height,
    dpi = 400,
    bg = "white"
  )
  ggsave(
    filename = file.path(out_dir, paste0("importance_panel_", panel_name, ".pdf")),
    plot = panel_fig,
    width = fig_width,
    height = fig_height,
    bg = "white"
  )
  
  message(
    "Saved panel '", panel_name, "' (",
    paste(matched_responses, collapse = ", "),
    ") -> ", out_dir
  )
}

for (panel_nm in names(response_panels)) {
  if (identical(tolower(panel_nm), "all_responses")) next
  save_response_importance_panel(
    responses = response_panels[[panel_nm]],
    panel_name = panel_nm,
    plots_by_response = individual_plots,
    counts_by_response = predictor_counts,
    out_dir = output_dir,
    ncol = 2
  )
}


# =============================================================================
# 8. SAVE COMBINED IMPORTANCE TABLE
# =============================================================================

combined_importance_df <- bind_rows(importance_list)
readr::write_csv(
  combined_importance_df,
  file.path(output_dir, "relative_importance_by_response_bestmod.csv")
)

message("\nDone. Saved ", length(individual_plots), " individual plots and group panels to:\n  ", output_dir)


# =============================================================================
# 9. COMBINE C_POOLS (A) AND d14C_POOLS (B) PANELS INTO ONE FIGURE
# =============================================================================

build_grouped_panel <- function(responses, panel_title, plots_by_response, counts_by_response, ncol = 2) {
  avail_keys <- response_key(names(plots_by_response))
  req_keys <- response_key(responses)
  matched_idx <- match(req_keys, avail_keys)
  matched_idx <- matched_idx[!is.na(matched_idx)]
  matched_responses <- names(plots_by_response)[matched_idx]
  
  if (length(matched_responses) == 0) {
    stop("No matching responses found for group: ", panel_title)
  }
  
  panel_plots <- plots_by_response[matched_responses]
  n_panels <- length(panel_plots)
  nrows <- ceiling(n_panels / ncol)
  
  row_heights <- vapply(
    seq_len(nrows),
    function(r) {
      idx_start <- (r - 1) * ncol + 1
      idx_end <- min(r * ncol, n_panels)
      row_resps <- matched_responses[seq.int(idx_start, idx_end)]
      max_preds <- max(counts_by_response[row_resps], na.rm = TRUE)
      max(4.2, 1.4 + 0.38 * max_preds)
    },
    numeric(1)
  )
  
  patchwork::wrap_plots(
    panel_plots,
    ncol = ncol,
    heights = row_heights
  ) +
    patchwork::plot_annotation(
      title = panel_title,
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = rel(1.35),
          hjust = 0,
          colour = "black"
        )
      )
    )
}

panel_a <- build_grouped_panel(
  responses = response_panels[["C_pools"]],
  panel_title = " ",
  plots_by_response = individual_plots,
  counts_by_response = predictor_counts,
  ncol = 2
)

panel_b <- build_grouped_panel(
  responses = response_panels[["d14C_pools"]],
  panel_title = " ",
  plots_by_response = individual_plots,
  counts_by_response = predictor_counts,
  ncol = 2
)

combined_ab_panel <- (
  patchwork::wrap_elements(full = panel_a) /
    patchwork::wrap_elements(full = panel_b)
) +
  patchwork::plot_annotation(
    tag_levels = list(c("A", "B"))
  ) &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 18,
      colour = "black"
    )
  )

ggsave(
  filename = file.path(output_dir, "importance_panel_AB_C_and_d14C_pools.png"),
  plot = combined_ab_panel,
  width = 16.5,
  height = 18.5,
  dpi = 400,
  bg = "white"
)

ggsave(
  filename = file.path(output_dir, "importance_panel_AB_C_and_d14C_pools.pdf"),
  plot = combined_ab_panel,
  width = 16.5,
  height = 18.5,
  bg = "white"
)

message("Saved combined A/B figure to:\n  ", file.path(output_dir, "importance_panel_AB_C_and_d14C_pools.png"))