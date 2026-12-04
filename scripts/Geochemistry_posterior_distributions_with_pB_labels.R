# =============================================================================
# POSTERIOR DENSITY PLOTS FOR BAYESIAN TREATMENT COMPARISONS
# =============================================================================
# Standalone plotting script. Does NOT fit or rerun any models.
#
# Extracts mu[1:5] from saved CmdStan RDS files and from soil_pH chain CSVs,
# plots the five treatment posterior distributions, adds paired-draw
# treatment-versus-Control probabilities and Bayesian p-values, and builds
# composite figures (fig1_composite, fig2_composite, and fig3_composite).
# Outputs CSV, PNG and PDF files. No models are refitted.
#
# Confirmed parameter order:
# mu[1] = Control; mu[2] = Lime; mu[3] = HB 50;
# mu[4] = EG 50; mu[5] = BD 50.
#
# All mu draws are on the standardised response scale.
# =============================================================================

# 1. PACKAGES -----------------------------------------------------------------

required_packages <- c("cmdstanr", "posterior", "tidyverse", "ggtext", "here")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Install these packages first: ",
    paste(missing_packages, collapse = ", "),
    ". Use install.packages() for CRAN packages and install cmdstanr as needed."
  )
}
suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(tidyverse)
  library(ggtext)
  library(here)
})

# 2. PATHS --------------------------------------------------------------------
# Assumes this script is saved in the rocmics project root. If not, replace
# here::here() with the full path to that project directory.

project_dir <- here::here()
# Example:
# project_dir <- "C:/Users/tnel/OneDrive - Universiteit Antwerpen/Documents/rocmics"

# Existing model files remain in their original location.
model_output_dir <- file.path(
  project_dir, "outputs", "Bayesian_treatment_comparisons"
)
model_dir <- file.path(model_output_dir, "models")
means_file <- file.path(
  model_output_dir, "Bayesian_treatment_posterior_means.csv"
)

# All newly generated figures and draw summaries go here.
plots_dir <- file.path(
  project_dir, "outputs", "final_plots_main", "treatment_distributions"
)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(model_dir)) stop("Model directory not found: ", model_dir)
if (!file.exists(means_file)) stop("Posterior means CSV not found: ", means_file)

# 3. TREATMENT ORDER, COLOURS AND LABELS --------------------------------------

treatment_levels <- c("Control", "Lime", "HB 50", "EG 50", "BD 50")
contrast_levels <- c("Lime", "HB 50", "EG 50", "BD 50")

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
  "HB 50" = "Hühnerberg 50",
  "EG 50" = "Eifelgold 50",
  "BD 50" = "Bolsdorfer 50"
)
mu_treatment_map <- c(
  "1" = "Control",
  "2" = "Lime",
  "3" = "HB 50",
  "4" = "EG 50",
  "5" = "BD 50"
)

# 4. RESPONSE GROUPS & COMPOSITE DEFINITIONS ----------------------------------
# Edit response names here only if the corresponding saved model filenames
# use different names. Missing model files are reported and skipped.

plot_groups <- list(
  Soil_Chemistry = c("soil_pH", "soil_EC"),
  Aggregate_Stability = c(
    "GMD_h2o", "D_h2o", "MWD_h2o",
    "GMD_oxalate_over_h2o", "D_oxalate_over_h2o",
    "MWD_oxalate_over_h2o"
  ),
  Carbon_and_Radiocarbon = c(
    "C_Bulk", "C_MAOM", "C_oPOM", "C_fPOM",
    "d14C_2026_Bulk", "d14C_2026_MAOM",
    "d14C_2026_oPOM", "d14C_2026_fPOM"
  ),
  CEC = c(
    "CEC_CEC", "CEC_Base_saturation", "CEC_H", "CEC_Ca",
    "CEC_K", "CEC_Mg", "CEC_Na", "CEC_Al", "CEC_Fe", "CEC_Mn"
  ),
  Tessier_Acetic = c(
    "Tessier_Acetic_Ca_mg_g", "Tessier_Acetic_K_mg_g",
    "Tessier_Acetic_Na_mg_g", "Tessier_Acetic_Mg_mg_g"
  ),
  Tessier_H2O2 = c(
    "Tessier_H2O2_Fe_mg_g", "Tessier_H2O2_Al_mg_g",
    "Tessier_H2O2_Mn_mg_g", "Tessier_H2O2_Si_mg_g"
  ),
  Tessier_Hydroxylamine = c(
    "Tessier_Hydroxylamine_Fe_mg_g",
    "Tessier_Hydroxylamine_Al_mg_g",
    "Tessier_Hydroxylamine_Mn_mg_g",
    "Tessier_Hydroxylamine_Si_mg_g"
  ),
  FTIR = c(
    "FTIR_delta_aromatic", "FTIR_delta_Carbonate_bend",
    "FTIR_delta_carbonate_stretch", "FTIR_delta_carbonyl",
    "FTIR_delta_Aliphatic_total", "FTIR_delta_COO_total",
    "FTIR_delta_polysaccharide", "FTIR_delta_poorly_crystalline",
    "FTIR_delta_Silicate", "FTIR_delta_total_area"
  ),
  Oxalate_DCB_Ratios = c(
    "Fe_ox_over_DCB", "Al_ox_over_DCB", "Mn_ox_over_DCB",
    "Si_ox_over_DCB", "Fe_ox_over_Si_ox", "Al_ox_over_Si_ox"
  )
)

# Composite Figure 1: soil pH + exchangeable Ca, K, Mg, Na
fig1_composite_responses <- c(
  "soil_pH",
  "CEC_Ca",
  "CEC_K",
  "CEC_Mg",
  "CEC_Na"
)

# Composite Figure 2: Tessier acetic-acid + Tessier hydroxylamine fractions
# (excluding H2O2 fractions)
fig2_composite_responses <- c(
  "Tessier_Acetic_Ca_mg_g",
  "Tessier_Acetic_K_mg_g",
  "Tessier_Acetic_Na_mg_g",
  "Tessier_Acetic_Mg_mg_g",
  "Tessier_Hydroxylamine_Fe_mg_g",
  "Tessier_Hydroxylamine_Al_mg_g",
  "Tessier_Hydroxylamine_Mn_mg_g",
  "Tessier_Hydroxylamine_Si_mg_g"
)

# Composite Figure 3: selected oxalate/DCB ratios only
fig3_composite_responses <- c(
  "Si_ox_over_DCB",
  "Fe_ox_over_Si_ox",
  "Al_ox_over_Si_ox"
)

# 5. LABEL HELPERS ------------------------------------------------------------

display_group <- function(x) {
  recode(
    x,
    Soil_Chemistry = "Soil chemistry",
    Aggregate_Stability = "Aggregate stability",
    Carbon_and_Radiocarbon = "Carbon and radiocarbon",
    CEC = "Cation exchange capacity",
    Tessier_Acetic = "Tessier: acetic acid fraction",
    Tessier_H2O2 = "Tessier: H2O2 fraction",
    Tessier_Hydroxylamine = "Tessier: hydroxylamine fraction",
    Oxalate_DCB_Ratios = "Oxalate and DCB ratios",
    fig1_composite = "Soil pH and exchangeable cations",
    fig2_composite = "Tessier acetic and hydroxylamine fractions",
    fig3_composite = "Selected oxalate and DCB ratios",
    .default = str_replace_all(x, "_", " ")
  )
}

display_response <- function(x) {
  x <- as.character(x)
  labels <- c(
    soil_pH = "Soil pH",
    soil_EC = "Electrical conductivity",
    GMD_h2o = "GMD (H2O)",
    D_h2o = "D (H2O)",
    MWD_h2o = "MWD (H2O)",
    GMD_oxalate_over_h2o = "GMD (oxalate / H2O)",
    D_oxalate_over_h2o = "D (oxalate / H2O)",
    MWD_oxalate_over_h2o = "MWD (oxalate / H2O)",
    C_Bulk = "Bulk soil C",
    C_MAOM = "MAOM-C",
    C_oPOM = "oPOM-C",
    C_fPOM = "fPOM-C",
    CEC_CEC = "CEC",
    CEC_Base_saturation = "Base saturation",
    CEC_H = "Exchangeable H",
    CEC_Ca = "Exchangeable Ca",
    CEC_K = "Exchangeable K",
    CEC_Mg = "Exchangeable Mg",
    CEC_Na = "Exchangeable Na",
    CEC_Al = "Exchangeable Al",
    CEC_Fe = "Exchangeable Fe",
    CEC_Mn = "Exchangeable Mn",
    Tessier_Acetic_Ca_mg_g = "Tessier Acetic Ca (mg/g)",
    Tessier_Acetic_K_mg_g = "Tessier Acetic K (mg/g)",
    Tessier_Acetic_Na_mg_g = "Tessier Acetic Na (mg/g)",
    Tessier_Acetic_Mg_mg_g = "Tessier Acetic Mg (mg/g)",
    Tessier_Hydroxylamine_Fe_mg_g = "Tessier Hydroxylamine Fe (mg/g)",
    Tessier_Hydroxylamine_Al_mg_g = "Tessier Hydroxylamine Al (mg/g)",
    Tessier_Hydroxylamine_Mn_mg_g = "Tessier Hydroxylamine Mn (mg/g)",
    Tessier_Hydroxylamine_Si_mg_g = "Tessier Hydroxylamine Si (mg/g)",
    Si_ox_over_DCB = "Si_ox / DCB",
    Fe_ox_over_Si_ox = "Fe_ox / Si_ox",
    Al_ox_over_Si_ox = "Al_ox / Si_ox",
    Fe_ox_over_DCB = "Fe_ox / DCB",
    Al_ox_over_DCB = "Al_ox / DCB",
    Mn_ox_over_DCB = "Mn_ox / DCB",
    FTIR_delta_aromatic = "Aromatic C",
    FTIR_delta_Carbonate_bend = "Carbonate bend",
    FTIR_delta_carbonate_stretch = "Carbonate stretch",
    FTIR_delta_carbonyl = "Carbonyl",
    FTIR_delta_Aliphatic_total = "Aliphatic groups",
    FTIR_delta_COO_total = "COO groups",
    FTIR_delta_polysaccharide = "Polysaccharides",
    FTIR_delta_poorly_crystalline = "Poorly crystalline minerals",
    FTIR_delta_Silicate = "Silicate",
    FTIR_delta_total_area = "Total spectral area"
  )
  out <- unname(labels[x])
  out[is.na(out)] <- str_replace_all(x[is.na(out)], "_", " ")
  out
}

# 6. READ SUMMARY CSV FOR EXTRACTION VALIDATION -------------------------------

posterior_means <- readr::read_csv(means_file, show_col_types = FALSE)
needed <- c("Response", "Treatment", "Mean_standardized")
if (!all(needed %in% names(posterior_means))) {
  stop(
    "Posterior means CSV must contain: ",
    paste(needed, collapse = ", ")
  )
}
posterior_means <- posterior_means |>
  mutate(
    Response = as.character(Response),
    Treatment = as.character(Treatment)
  )

# 7. EXTRACT MU DRAWS FROM SAVED CMDSTAN RDS & PH CSV CHAINS -----------------

draws_to_long_mu <- function(draws_df, response_name) {
  mu_columns <- paste0("mu[", 1:5, "]")
  absent <- setdiff(mu_columns, names(draws_df))
  if (length(absent)) {
    stop("Missing parameters: ", paste(absent, collapse = ", "))
  }
  
  draws_df |>
    as_tibble() |>
    mutate(
      .chain = if (".chain" %in% names(draws_df)) .chain else NA_integer_,
      .iteration = if (".iteration" %in% names(draws_df)) .iteration else seq_len(n()),
      .draw = if (".draw" %in% names(draws_df)) .draw else seq_len(n())
    ) |>
    dplyr::select(
      any_of(c(".chain", ".iteration", ".draw")),
      all_of(mu_columns)
    ) |>
    pivot_longer(
      cols = all_of(mu_columns),
      names_to = "Parameter",
      values_to = "Value"
    ) |>
    mutate(
      Parameter_index = str_extract(Parameter, "[0-9]+"),
      Treatment = unname(mu_treatment_map[Parameter_index]),
      Response = response_name
    ) |>
    dplyr::select(
      Response, .chain, .iteration, .draw, Treatment, Value
    ) |>
    filter(!is.na(Treatment), is.finite(Value))
}

all_rds_files <- list.files(
  model_dir,
  pattern = "\\.rds$",
  full.names = TRUE,
  ignore.case = TRUE
)

model_files <- all_rds_files[
  grepl(
    "_Bayesian_treatment_model\\.rds$",
    basename(all_rds_files),
    ignore.case = TRUE
  )
]

pH_alias_files <- all_rds_files[
  grepl("(^|[_-])pH([_-]|\\.)", basename(all_rds_files), ignore.case = TRUE)
]
model_files <- unique(c(model_files, pH_alias_files))

response_from_filename <- function(path) {
  file_name <- basename(path)
  response <- sub(
    "_Bayesian_treatment_model\\.rds$",
    "",
    file_name,
    ignore.case = TRUE
  )
  
  if (grepl("(^|[_-])pH([_-]|$)", response, ignore.case = TRUE) ||
      identical(tolower(response), "ph")) {
    return("soil_pH")
  }
  
  response
}

extract_one_rds <- function(model_file) {
  response_name <- response_from_filename(model_file)
  message("Extracting RDS: ", response_name)
  
  tryCatch({
    fit <- readRDS(model_file)
    draws <- posterior::as_draws_df(
      fit$draws(variables = paste0("mu[", 1:5, "]"))
    ) |>
      as.data.frame()
    draws_to_long_mu(draws, response_name)
  }, error = function(e) {
    warning(
      "Skipping ", response_name, " (", basename(model_file), "): ",
      conditionMessage(e)
    )
    NULL
  })
}

extract_ph_csv_chains <- function(search_dirs) {
  expected_files <- paste0("soil_pH_chain-", 1:4, ".csv")
  found_files <- character(0)
  
  for (d in search_dirs) {
    if (!dir.exists(d)) next
    candidates <- file.path(d, expected_files)
    if (all(file.exists(candidates))) {
      found_files <- candidates
      break
    }
    rec <- list.files(
      d,
      pattern = "^soil_pH_chain-[1-4]\\.csv$",
      full.names = TRUE,
      recursive = TRUE,
      ignore.case = TRUE
    )
    if (length(rec) >= 4) {
      found_files <- sort(rec)[seq_len(4)]
      break
    }
  }
  
  if (length(found_files) != 4) {
    warning(
      "Could not find all four soil_pH_chain-[1-4].csv files in: ",
      paste(search_dirs, collapse = ", ")
    )
    return(NULL)
  }
  
  message(
    "Extracting soil_pH from 4 CmdStan chain CSVs:\n  ",
    paste(basename(found_files), collapse = ", ")
  )
  
  tryCatch({
    cmdstan_fit <- cmdstanr::as_cmdstan_fit(found_files)
    draws <- posterior::as_draws_df(
      cmdstan_fit$draws(variables = paste0("mu[", 1:5, "]"))
    ) |>
      as.data.frame()
    draws_to_long_mu(draws, "soil_pH")
  }, error = function(e_cmdstan) {
    tryCatch({
      chain_list <- lapply(seq_along(found_files), function(i) {
        df <- readr::read_csv(found_files[i], comment = "#", show_col_types = FALSE)
        mu_cols <- intersect(paste0("mu[", 1:5, "]"), names(df))
        if (!length(mu_cols)) {
          stop("No mu[1:5] columns found in ", found_files[i])
        }
        df |>
          mutate(
            .chain = i,
            .iteration = seq_len(n())
          ) |>
          dplyr::select(.chain, .iteration, all_of(mu_cols))
      })
      combined <- bind_rows(chain_list) |>
        mutate(.draw = seq_len(n()))
      draws_to_long_mu(combined, "soil_pH")
    }, error = function(e_csv) {
      warning(
        "Failed to read soil_pH chain CSVs: ", conditionMessage(e_csv)
      )
      NULL
    })
  })
}

rds_draw_list <- purrr::map(model_files, extract_one_rds) |>
  purrr::compact()

ph_csv_draws <- extract_ph_csv_chains(c(model_dir, model_output_dir, project_dir))

has_rds_ph <- any(vapply(
  rds_draw_list,
  function(df) is.data.frame(df) && "soil_pH" %in% df$Response,
  logical(1)
))

draw_list <- rds_draw_list
if (!has_rds_ph && !is.null(ph_csv_draws)) {
  draw_list <- c(list(ph_csv_draws), draw_list)
}

if (!length(draw_list)) {
  stop("No posterior draws could be extracted from model RDS or pH CSV files.")
}

posterior_treatment_draws <- bind_rows(draw_list) |>
  mutate(
    Treatment = factor(Treatment, levels = treatment_levels),
    Response = as.character(Response)
  )

if (!nrow(posterior_treatment_draws)) {
  stop("Extracted posterior draw table is empty.")
}

# Report incomplete response models
treatment_check <- posterior_treatment_draws |>
  distinct(Response, Treatment) |>
  count(Response, name = "n_treatments")
incomplete <- treatment_check |> filter(n_treatments != 5)
if (nrow(incomplete)) {
  warning(
    "These responses do not have all five treatments: ",
    paste(incomplete$Response, collapse = ", ")
  )
}

# 8. VALIDATE AGAINST EXISTING POSTERIOR MEANS -------------------------------

extracted_means <- posterior_treatment_draws |>
  group_by(Response, Treatment) |>
  summarise(
    Extracted_mean_standardized = mean(Value),
    .groups = "drop"
  ) |>
  mutate(Treatment = as.character(Treatment))

validation <- extracted_means |>
  left_join(
    posterior_means |>
      dplyr::select(Response, Treatment, Mean_standardized),
    by = c("Response", "Treatment")
  ) |>
  mutate(
    Difference = Extracted_mean_standardized - Mean_standardized
  )

write_csv(
  validation,
  file.path(plots_dir, "Posterior_draw_extraction_validation.csv")
)

cat("\nsoil_pH extraction validation:\n")
print(validation |> filter(Response == "soil_pH"))

cat("\nCEC_Ca extraction validation:\n")
print(validation |> filter(Response == "CEC_Ca"))

if (any(abs(validation$Difference) > 0.03, na.rm = TRUE)) {
  warning(
    "Some extracted means differ from the saved posterior means by > 0.03. ",
    "Inspect Posterior_draw_extraction_validation.csv."
  )
}

# 9. COMMON PLOT THEME --------------------------------------------------------

density_theme <- theme_bw(base_size = 19) +
  theme(
    strip.background = element_rect(
      fill = "grey92", colour = "grey35", linewidth = 0.7
    ),
    strip.text = element_text(face = "bold", size = 16, colour = "black"),
    axis.title = element_text(size = 17, face = "bold", colour = "black"),
    axis.text = element_text(size = 15, colour = "black"),
    plot.title = element_text(face = "bold", size = 21, colour = "black"),
    plot.subtitle = element_text(size = 16, colour = "black"),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 15),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(1.4, "lines"),
    plot.margin = margin(12, 16, 12, 12)
  )

# 10. PAIRED POSTERIOR COMPARISON PROBABILITIES -------------------------------

# Pair treatment and Control estimates from the same posterior draw.
# .chain + .iteration identify the joint draw; .draw is retained as an
# additional safeguard and for traceability.
posterior_comparison_wide <- posterior_treatment_draws |>
  mutate(Treatment = as.character(Treatment)) |>
  dplyr::select(Response, .chain, .iteration, .draw, Treatment, Value) |>
  pivot_wider(
    id_cols = c(Response, .chain, .iteration, .draw),
    names_from = Treatment,
    values_from = Value
  )

needed_treatments <- c("Control", contrast_levels)
absent_treatments <- setdiff(needed_treatments, names(posterior_comparison_wide))
if (length(absent_treatments)) {
  stop(
    "Cannot calculate treatment probabilities; missing columns: ",
    paste(absent_treatments, collapse = ", ")
  )
}

posterior_comparison_draws <- posterior_comparison_wide |>
  filter(is.finite(Control)) |>
  pivot_longer(
    cols = all_of(contrast_levels),
    names_to = "Treatment",
    values_to = "Treatment_value"
  ) |>
  filter(is.finite(Treatment_value)) |>
  mutate(
    Treatment = factor(Treatment, levels = contrast_levels),
    treatment_higher = Treatment_value > Control,
    treatment_lower = Treatment_value < Control
  )

posterior_medians <- posterior_treatment_draws |>
  group_by(Response, Treatment) |>
  summarise(posterior_median = median(Value), .groups = "drop") |>
  mutate(Treatment = as.character(Treatment))

readr::write_csv(
  posterior_medians,
  file.path(plots_dir, "Posterior_treatment_medians_standardized.csv")
)

comparison_probabilities <- posterior_comparison_draws |>
  group_by(Response, Treatment) |>
  summarise(
    n_paired_draws = n(),
    probability_higher = mean(treatment_higher),
    probability_lower = mean(treatment_lower),
    bayesian_p = 1 - pmax(probability_higher, probability_lower),
    .groups = "drop"
  ) |>
  mutate(Treatment = as.character(Treatment)) |>
  left_join(posterior_medians, by = c("Response", "Treatment")) |>
  mutate(
    comparison_label = paste0(
      unname(treatment_display[Treatment]),
      ": median = ",
      sprintf("%.2f", posterior_median),
      "; P(T > Control) = ",
      scales::percent(probability_higher, accuracy = 0.1),
      "; pB = ",
      sprintf("%.3f", bayesian_p)
    )
  )

readr::write_csv(
  comparison_probabilities,
  file.path(plots_dir, "Bayesian_treatment_comparison_probabilities.csv")
)

# Save the extracted posterior draws as well, so all comparisons are auditable.
readr::write_csv(
  posterior_treatment_draws,
  file.path(plots_dir, "Posterior_treatment_draws_standardized.csv")
)

# 11. FUNCTION: POSTERIOR TREATMENT DISTRIBUTIONS ------------------------------

make_treatment_density_plot <- function(
    data,
    responses,
    group_name,
    file_prefix = "Posterior_Treatment_Densities_",
    title_prefix = "Posterior treatment distributions:"
) {
  responses_available <- responses[
    responses %in% unique(data$Response)
  ]
  if (!length(responses_available)) {
    message("No available models for group: ", group_name)
    return(NULL)
  }

  plot_data <- data |>
    filter(Response %in% responses_available) |>
    mutate(
      Response = factor(
        Response,
        levels = responses_available,
        labels = display_response(responses_available)
      ),
      Treatment = factor(Treatment, levels = treatment_levels)
    )

  median_data <- plot_data |>
    group_by(Response, Treatment) |>
    summarise(posterior_median = median(Value), .groups = "drop")

  # Put each treatment's Bayesian pB value directly above its own density.
  # Control is the reference and therefore has no treatment-vs-Control pB.
  probability_data <- comparison_probabilities |>
    filter(Response %in% responses_available) |>
    mutate(
      Response = factor(
        Response,
        levels = responses_available,
        labels = display_response(responses_available)
      ),
      Treatment = factor(Treatment, levels = contrast_levels),
      p_label = paste0("p = ", sprintf("%.2f", bayesian_p))
    ) |>
    left_join(
      plot_data |>
        group_by(Response, Treatment) |>
        summarise(label_x = median(Value, na.rm = TRUE), .groups = "drop"),
      by = c("Response", "Treatment")
    ) |>
    group_by(Response) |>
    mutate(
      panel_density_max = max(vapply(
        split(
          plot_data$Value[as.character(plot_data$Response) == as.character(first(Response))],
          as.character(plot_data$Treatment[as.character(plot_data$Response) == as.character(first(Response))])
        ),
        function(x) {
          x <- x[is.finite(x)]
          if (length(x) < 2) return(0)
          max(stats::density(x)$y)
        },
        numeric(1)
      ), na.rm = TRUE),
      treatment_rank = as.integer(Treatment),
      label_y = panel_density_max * (1.08 + 0.12 * (treatment_rank - 1))
    ) |>
    ungroup()

  p <- ggplot(
    plot_data,
    aes(x = Value, colour = Treatment, fill = Treatment)
  ) +
    # Same treatment colours are used for both outlines and fills.
    geom_density(alpha = 0.20, linewidth = 1.05, adjust = 1) +
    geom_vline(
      data = median_data,
      aes(xintercept = posterior_median, colour = Treatment),
      inherit.aes = FALSE,
      linetype = "dashed",
      linewidth = 0.75,
      show.legend = FALSE
    ) +
    geom_text(
      data = probability_data,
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
    facet_wrap(~Response, scales = "free", ncol = 2) +
    scale_colour_manual(
      values = treatment_colours,
      breaks = treatment_levels,
      labels = treatment_display[treatment_levels],
      drop = FALSE
    ) +
    scale_fill_manual(
      values = treatment_colours,
      breaks = treatment_levels,
      labels = treatment_display[treatment_levels],
      drop = FALSE
    ) +
    labs(
      title = paste(title_prefix, display_group(group_name)),
      subtitle = NULL,
      x = "Standardised posterior treatment estimate",
      y = "Posterior density",
      colour = "Treatment",
      fill = "Treatment"
    ) +
    density_theme+
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))

  plot_height <- max(6.5, ceiling(length(responses_available) / 2) * 4.1)
  file_base <- file.path(plots_dir, paste0(file_prefix, group_name))
  ggsave(
    paste0(file_base, ".png"), p,
    width = 15, height = plot_height, dpi = 320, bg = "white",
    limitsize = FALSE
  )
  ggsave(
    paste0(file_base, ".pdf"), p,
    width = 15, height = plot_height, bg = "white",
    limitsize = FALSE
  )
  print(p)
  p
}

# 12. GENERATE GROUP & COMPOSITE FIGURES --------------------------------------

cat("\\nCreating posterior treatment distribution plots with comparison probabilities...\\n")
treatment_density_plots <- purrr::imap(
  plot_groups,
  ~ make_treatment_density_plot(
    posterior_treatment_draws, .x, .y
  )
)

cat("\\nCreating composite figures (fig1_composite, fig2_composite, fig3_composite)...\\n")

fig1_composite_treatment <- make_treatment_density_plot(
  posterior_treatment_draws,
  fig1_composite_responses,
  group_name = "fig1_composite",
  file_prefix = "",
  title_prefix = "Composite posterior treatments:"
)
fig2_composite_treatment <- make_treatment_density_plot(
  posterior_treatment_draws,
  fig2_composite_responses,
  group_name = "fig2_composite",
  file_prefix = "",
  title_prefix = "Composite posterior treatments:"
)
fig3_composite_treatment <- make_treatment_density_plot(
  posterior_treatment_draws,
  fig3_composite_responses,
  group_name = "fig3_composite",
  file_prefix = "",
  title_prefix = "Composite posterior treatments:"
)

# 13. REPORT ------------------------------------------------------------------

available_responses <- sort(unique(posterior_treatment_draws$Response))
requested_responses <- sort(unique(c(
  unlist(plot_groups),
  fig1_composite_responses,
  fig2_composite_responses,
  fig3_composite_responses
)))
missing_models <- setdiff(requested_responses, available_responses)

if (!"soil_pH" %in% available_responses) {
  warning(
    "soil_pH is included in plot_groups and fig1_composite, but no pH ",
    "posterior draws were loaded from RDS or soil_pH_chain-[1-4].csv. ",
    "Check model_dir, model_output_dir, and project_dir."
  )
}

cat("\\n============================================================\\n")
cat("POSTERIOR TREATMENT DISTRIBUTION PLOTTING COMPLETE\\n")
cat("============================================================\\n")
cat("Saved model responses extracted: ", length(available_responses), "\\n")
cat("Requested responses: ", length(requested_responses), "\\n")
if (length(missing_models)) {
  cat(
    "Responses without a matching saved model:\\n",
    paste(missing_models, collapse = ", "), "\\n"
  )
}
cat(
  "Treatment density figures: ",
  sum(!vapply(treatment_density_plots, is.null, logical(1))), "\\n"
)
cat(
  "Composite figures created: fig1_composite.png/.pdf, ",
  "fig2_composite.png/.pdf, fig3_composite.png/.pdf\\n"
)
cat(
  "Comparison probabilities: Bayesian_treatment_comparison_probabilities.csv\\n"
)
cat(
  "Output directory:\\n",
  normalizePath(plots_dir, winslash = "/", mustWork = FALSE), "\\n"
)
cat("All posterior distributions use the standardised response scale.\\n")

# =============================================================================
# FINAL SELECTED COMPOSITE FIGURES: FIGURE 1 AND FIGURE 2
# =============================================================================

# FIGURE 1: SOIL pH + EXCHANGEABLE CATIONS
# Retain pH and exchangeable H, Ca, K, Mg, Na and Al.
# Exclude EC, total CEC, base saturation, exchangeable Fe and Mn.

fig1_composite_responses <- c(
  "soil_pH",
  "CEC_Ca",
  "CEC_K",
  "CEC_Mg",
  "CEC_Na",
  "CEC_Al"
)


# FIGURE 2: TESSIER FRACTIONS + SELECTED OXALATE RATIOS
# Retain:
#   - Tessier acetic acid (carbonate) fraction
#   - Tessier hydroxylamine (reducible) fraction
#   - Si_ox / DCB
#   - Fe_ox / Si_ox
#   - Al_ox / Si_ox
#
# Exclude:
#   - Tessier H2O2 (oxidizable) fraction
#   - Fe_ox / DCB, Al_ox / DCB and Mn_ox / DCB

fig2_composite_responses <- c(
  # Tessier acetic acid fraction
  "Tessier_Acetic_Ca_mg_g",
  "Tessier_Acetic_K_mg_g",
  "Tessier_Acetic_Na_mg_g",
  "Tessier_Acetic_Mg_mg_g",
  
  # Tessier hydroxylamine (reducible) fraction
  "Tessier_Hydroxylamine_Fe_mg_g",
  "Tessier_Hydroxylamine_Al_mg_g",
  "Tessier_Hydroxylamine_Mn_mg_g",
  "Tessier_Hydroxylamine_Si_mg_g"
  
)

# Check which requested responses have saved posterior draws
available_responses <- unique(posterior_treatment_draws$Response)

missing_fig1 <- setdiff(fig1_composite_responses, available_responses)
missing_fig2 <- setdiff(fig2_composite_responses, available_responses)

if (length(missing_fig1)) {
  warning(
    "Missing posterior models for Figure 1: ",
    paste(missing_fig1, collapse = ", ")
  )
}

if (length(missing_fig2)) {
  warning(
    "Missing posterior models for Figure 2: ",
    paste(missing_fig2, collapse = ", ")
  )
}

# Generate Figure 1
fig1_composite_treatment <- make_treatment_density_plot(
  data = posterior_treatment_draws,
  responses = fig1_composite_responses,
  group_name = "fig1_composite",
  file_prefix = "",
  title_prefix = "Composite posterior treatments:"
)

# Generate Figure 2
fig2_composite_treatment <- make_treatment_density_plot(
  data = posterior_treatment_draws,
  responses = fig2_composite_responses,
  group_name = "fig2_composite",
  file_prefix = "",
  title_prefix = "Composite posterior treatments:"
)

cat("\nSelected composite figures regenerated successfully.\n")
cat("  fig1_composite.png / .pdf\n")
cat("  fig2_composite.png / .pdf\n")
cat("Output directory: ", plots_dir, "\n")