# =============================================================================
# POSTERIOR DENSITY PLOTS FOR BAYESIAN TREATMENT COMPARISONS
# =============================================================================
# Standalone plotting script. Does NOT fit or rerun any models.
#
# Extracts mu[1:5] from saved CmdStan RDS files and from soil_pH chain CSVs,
# plots treatment posterior densities, calculates draw-by-draw
# treatment-minus-Control contrasts, plots contrast densities, and builds
# composite figures (fig1_composite, fig2_composite, and fig3_composite).
# Outputs CSV, PNG and PDF files.
#
# Confirmed parameter order:
# mu[1] = Control; mu[2] = Lime; mu[3] = HB 50;
# mu[4] = EG 50; mu[5] = BD 50.
#
# All mu draws and contrasts are on the standardised response scale.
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

output_dir <- file.path(
  project_dir, "outputs", "Bayesian_treatment_comparisons"
)
model_dir <- file.path(output_dir, "models")
plots_dir <- file.path(output_dir, "plots", "posterior_density")
means_file <- file.path(
  output_dir, "Bayesian_treatment_posterior_means.csv"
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
    select(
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
    select(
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
          select(.chain, .iteration, all_of(mu_cols))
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

ph_csv_draws <- extract_ph_csv_chains(c(model_dir, output_dir, project_dir))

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
      select(Response, Treatment, Mean_standardized),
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

write_csv(
  posterior_treatment_draws,
  file.path(plots_dir, "Posterior_treatment_draws_standardized.csv")
)

# 9. COMMON PLOT THEME --------------------------------------------------------

density_theme <- theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(
      fill = "grey92", colour = "grey45", linewidth = 0.4
    ),
    strip.text = element_text(face = "bold", size = 11),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10, colour = "black"),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(1.2, "lines")
  )

# 10. FUNCTION: TREATMENT POSTERIOR DENSITIES -------------------------------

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
  
  p <- ggplot(
    plot_data,
    aes(x = Value, colour = Treatment, fill = Treatment)
  ) +
    geom_density(alpha = 0.20, linewidth = 0.75, adjust = 1) +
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
      subtitle = "Posterior draws of treatment-level means (standardised scale)",
      x = "Standardised posterior treatment estimate",
      y = "Posterior density",
      colour = "Treatment",
      fill = "Treatment"
    ) +
    density_theme
  
  plot_height <- max(5.5, ceiling(length(responses_available) / 2) * 3.2)
  file_base <- file.path(
    plots_dir, paste0(file_prefix, group_name)
  )
  ggsave(
    paste0(file_base, ".png"), p,
    width = 13, height = plot_height, dpi = 300, bg = "white"
  )
  ggsave(
    paste0(file_base, ".pdf"), p,
    width = 13, height = plot_height, bg = "white"
  )
  print(p)
  p
}

# 11. CALCULATE DRAW-BY-DRAW TREATMENT MINUS CONTROL CONTRASTS ---------------

posterior_contrast_wide <- posterior_treatment_draws |>
  mutate(Treatment = as.character(Treatment)) |>
  select(Response, .chain, .iteration, .draw, Treatment, Value) |>
  pivot_wider(names_from = Treatment, values_from = Value)

needed_treatments <- c("Control", contrast_levels)
absent_treatments <- setdiff(
  needed_treatments, names(posterior_contrast_wide)
)
if (length(absent_treatments)) {
  stop(
    "Cannot calculate contrasts; missing treatment columns: ",
    paste(absent_treatments, collapse = ", ")
  )
}

posterior_contrast_draws <- posterior_contrast_wide |>
  filter(is.finite(Control)) |>
  pivot_longer(
    cols = all_of(contrast_levels),
    names_to = "Treatment",
    values_to = "Treatment_value"
  ) |>
  mutate(
    Difference = Treatment_value - Control,
    Treatment = factor(Treatment, levels = contrast_levels)
  ) |>
  filter(is.finite(Difference))

write_csv(
  posterior_contrast_draws,
  file.path(
    plots_dir,
    "Posterior_treatment_minus_Control_contrast_draws_standardized.csv"
  )
)

# 12. FUNCTION: POSTERIOR CONTRAST DENSITIES -------------------------------

make_contrast_density_plot <- function(
    data,
    responses,
    group_name,
    file_prefix = "Posterior_Contrast_Densities_",
    title_prefix = "Posterior treatment contrasts:"
) {
  responses_available <- responses[
    responses %in% unique(data$Response)
  ]
  if (!length(responses_available)) {
    message("No available contrasts for group: ", group_name)
    return(NULL)
  }
  
  plot_data <- data |>
    filter(
      Response %in% responses_available,
      is.finite(Difference)
    ) |>
    mutate(
      Response = factor(
        Response,
        levels = responses_available,
        labels = display_response(responses_available)
      ),
      Treatment = factor(Treatment, levels = contrast_levels)
    )
  
  contrast_colours <- treatment_colours[contrast_levels]
  contrast_labels <- treatment_display[contrast_levels]
  
  p <- ggplot(
    plot_data,
    aes(x = Difference, colour = Treatment, fill = Treatment)
  ) +
    geom_density(alpha = 0.20, linewidth = 0.75, adjust = 1) +
    # geom_vline does not expand free facet scales. This blank layer makes
    # zero part of each panel's x range, ensuring the reference line is visible.
    geom_blank(aes(x = 0)) +
    geom_vline(
      xintercept = 0,
      linetype = "dotted",
      colour = "black",
      linewidth = 0.7
    ) +
    facet_wrap(~Response, scales = "free", ncol = 2) +
    scale_colour_manual(
      values = contrast_colours,
      breaks = contrast_levels,
      labels = contrast_labels,
      drop = FALSE
    ) +
    scale_fill_manual(
      values = contrast_colours,
      breaks = contrast_levels,
      labels = contrast_labels,
      drop = FALSE
    ) +
    labs(
      title = paste(title_prefix, display_group(group_name)),
      subtitle = "Treatment minus Control; dotted line indicates zero difference",
      x = "Standardised posterior treatment difference",
      y = "Posterior density",
      colour = "Treatment contrast",
      fill = "Treatment contrast"
    ) +
    density_theme
  
  plot_height <- max(5.5, ceiling(length(responses_available) / 2) * 3.2)
  file_base <- file.path(
    plots_dir, paste0(file_prefix, group_name)
  )
  ggsave(
    paste0(file_base, ".png"), p,
    width = 13, height = plot_height, dpi = 300, bg = "white"
  )
  ggsave(
    paste0(file_base, ".pdf"), p,
    width = 13, height = plot_height, bg = "white"
  )
  print(p)
  p
}

# 13. GENERATE GROUP & COMPOSITE FIGURES --------------------------------------

cat("\nCreating treatment posterior density plots...\n")
treatment_density_plots <- purrr::imap(
  plot_groups,
  ~ make_treatment_density_plot(
    posterior_treatment_draws, .x, .y
  )
)

cat("\nCreating treatment-minus-Control posterior density plots...\n")
contrast_density_plots <- purrr::imap(
  plot_groups,
  ~ make_contrast_density_plot(
    posterior_contrast_draws, .x, .y
  )
)

cat("\nCreating composite figures (fig1_composite, fig2_composite, fig3_composite)...\n")

composite_groups <- list(
  fig1_composite = fig1_composite_responses,
  fig2_composite = fig2_composite_responses,
  fig3_composite = fig3_composite_responses
)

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

fig1_composite_contrasts <- make_contrast_density_plot(
  posterior_contrast_draws,
  fig1_composite_responses,
  group_name = "fig1_composite",
  file_prefix = "contrasts_",
  title_prefix = "Composite posterior contrasts:"
)
fig2_composite_contrasts <- make_contrast_density_plot(
  posterior_contrast_draws,
  fig2_composite_responses,
  group_name = "fig2_composite",
  file_prefix = "contrasts_",
  title_prefix = "Composite posterior contrasts:"
)
fig3_composite_contrasts <- make_contrast_density_plot(
  posterior_contrast_draws,
  fig3_composite_responses,
  group_name = "fig3_composite",
  file_prefix = "contrasts_",
  title_prefix = "Composite posterior contrasts:"
)

# 14. REPORT ------------------------------------------------------------------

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
    "Check model_dir, output_dir, and project_dir."
  )
}

cat("\n============================================================\n")
cat("POSTERIOR DENSITY PLOTTING COMPLETE\n")
cat("============================================================\n")
cat("Saved model responses extracted: ", length(available_responses), "\n")
cat("Requested responses: ", length(requested_responses), "\n")
if (length(missing_models)) {
  cat(
    "Responses without a matching saved model:\n",
    paste(missing_models, collapse = ", "), "\n"
  )
}
cat(
  "Treatment density figures: ",
  sum(!vapply(treatment_density_plots, is.null, logical(1))), "\n"
)
cat(
  "Contrast density figures: ",
  sum(!vapply(contrast_density_plots, is.null, logical(1))), "\n"
)
cat(
  "Composite figures created: fig1_composite.png/.pdf, ",
  "fig2_composite.png/.pdf, fig3_composite.png/.pdf, ",
  "contrasts_fig1_composite.png/.pdf, contrasts_fig2_composite.png/.pdf, ",
  "contrasts_fig3_composite.png/.pdf\n"
)
cat(
  "Output directory:\n",
  normalizePath(plots_dir, winslash = "/", mustWork = FALSE), "\n"
)
cat("All posterior density plots use the standardised response scale.\n")