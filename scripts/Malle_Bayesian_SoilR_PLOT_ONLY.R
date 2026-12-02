theme_bw(base_size = 14) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 18
    ),
    plot.subtitle = element_text(size = 14),
    axis.title.x = element_text(size = 15),
    axis.title.y = element_text(size = 15),
    axis.text.x = element_text(size = 13),
    axis.text.y = element_text(size = 13),
    strip.text = element_text(
      face = "bold",
      size = 14
    ),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13),
    panel.grid.minor = element_blank()
  )


# =============================================================================
# 14B. COMPOSITE POSTERIOR CONTRAST DENSITY FIGURES
#
# FIGURE 1:
#   Decomposition rates and transfer coefficients
#
# FIGURE 2:
#   Carbon-pool mean ages and system transit-time summaries
#
# Treatment contrasts are calculated as Treatment - Control.
# No MCMC refitting.
# =============================================================================


# ---------------------------------------------------------------------------
# 1. Packages and plotting settings
# ---------------------------------------------------------------------------

library(patchwork)

composite_treatment_order <- c(
  "Lime",
  "HB 50",
  "EG 50",
  "BD 50"
)

composite_treatment_colours <- treatment_colours[
  composite_treatment_order
]

composite_treatment_labels <- treatment_display[
  composite_treatment_order
]


# Larger and consistent typography throughout both figures

composite_theme <- theme_bw(base_size = 14) +
  theme(
    
    plot.title = element_text(
      face = "bold",
      size = 18,
      colour = "black"
    ),
    
    plot.subtitle = element_text(
      size = 14,
      colour = "black"
    ),
    
    axis.title.x = element_text(
      size = 15,
      colour = "black"
    ),
    
    axis.title.y = element_text(
      size = 15,
      colour = "black"
    ),
    
    axis.text.x = element_text(
      size = 13,
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 13,
      colour = "black"
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 14,
      colour = "black"
    ),
    
    strip.background = element_rect(
      fill = "grey92",
      colour = "grey40"
    ),
    
    legend.title = element_text(
      size = 14,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 13
    ),
    
    legend.position = "bottom",
    
    panel.grid.minor = element_blank(),
    
    panel.grid.major = element_line(
      colour = "grey88",
      linewidth = 0.35
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
    
  )


# ---------------------------------------------------------------------------
# 2. Prepare contrast data
# ---------------------------------------------------------------------------

composite_contrast_data <- contrast_draws %>%
  
  filter(
    Treatment %in% composite_treatment_order
  ) %>%
  
  mutate(
    
    Treatment = factor(
      Treatment,
      levels = composite_treatment_order
    )
    
  )


# ---------------------------------------------------------------------------
# 3. Function to create a vertically faceted density plot
# ---------------------------------------------------------------------------

make_composite_density_column <- function(
    data,
    responses,
    column_title,
    show_x_title = TRUE
) {
  
  selected_data <- data %>%
    
    filter(
      Response %in% responses,
      is.finite(Difference)
    ) %>%
    
    mutate(
      
      Response = factor(
        Response,
        levels = responses,
        labels = unname(
          outcome_display_labels[responses]
        )
      )
      
    )
  
  if (nrow(selected_data) == 0L) {
    
    stop(
      "No contrast data available for: ",
      column_title
    )
    
  }
  
  p <- ggplot(
    
    selected_data,
    
    aes(
      x = Difference,
      fill = Treatment,
      colour = Treatment
    )
    
  ) +
    
    geom_density(
      alpha = 0.35,
      linewidth = 0.8,
      adjust = 1
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "black",
      linewidth = 0.65
    ) +
    
    facet_wrap(
      ~ Response,
      ncol = 1,
      scales = "free"
    ) +
    
    scale_fill_manual(
      values = composite_treatment_colours,
      breaks = composite_treatment_order,
      labels = composite_treatment_labels,
      name = "Treatment"
    ) +
    
    scale_colour_manual(
      values = composite_treatment_colours,
      breaks = composite_treatment_order,
      labels = composite_treatment_labels,
      guide = "none"
    ) +
    
    labs(
      title = column_title,
      
      x = if (show_x_title) {
        "Treatment − Control difference"
      } else {
        NULL
      },
      
      y = "Density"
    ) +
    
    composite_theme +
    
    theme(
      
      plot.title = element_text(
        face = "bold",
        size = 16,
        hjust = 0
      ),
      
      axis.title.x = element_text(
        size = 14
      ),
      
      axis.title.y = element_text(
        size = 14
      )
      
    )
  
  p
  
}


# ---------------------------------------------------------------------------
# 4. FIGURE 1: DECOMPOSITION RATES AND TRANSFER COEFFICIENTS
# ---------------------------------------------------------------------------

decomposition_responses <- c(
  "kf",
  "ki",
  "ks"
)

transfer_responses <- c(
  "alpha_fi",
  "alpha_is"
)


# Left column: three decomposition rates

p_decomposition <- make_composite_density_column(
  
  data = composite_contrast_data,
  
  responses = decomposition_responses,
  
  column_title = "A   Decomposition rates"
  
)


# Right column: two transfer coefficients

p_transfer <- make_composite_density_column(
  
  data = composite_contrast_data,
  
  responses = transfer_responses,
  
  column_title = "B   Transfer coefficients"
  
)


# Combine the two columns

figure_1_decomposition_transfer <-
  
  p_decomposition +
  
  p_transfer +
  
  plot_layout(
    ncol = 2,
    widths = c(1.15, 1)
  ) +
  
  plot_annotation(
    
    title = paste(
      "Posterior treatment contrasts:",
      "decomposition and transfer"
    ),
    
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 19,
        colour = "black"
      )
    )
    
  ) &
  
  theme(
    legend.position = "bottom"
  )


# Save Figure 1

ggsave(
  
  filename = file.path(
    plots_dir,
    "Posterior_Contrast_Densities_Figure_1_Decomposition_Transfer.png"
  ),
  
  plot = figure_1_decomposition_transfer,
  
  width = 15,
  height = 10.5,
  dpi = 400,
  bg = "white"
  
)


ggsave(
  
  filename = file.path(
    plots_dir,
    "Posterior_Contrast_Densities_Figure_1_Decomposition_Transfer.pdf"
  ),
  
  plot = figure_1_decomposition_transfer,
  
  width = 15,
  height = 10.5,
  bg = "white"
  
)


print(figure_1_decomposition_transfer)


# ---------------------------------------------------------------------------
# 5. FIGURE 2: POOL AGES AND SYSTEM TRANSIT TIME
# ---------------------------------------------------------------------------

pool_age_responses <- c(
  "fPOM_age",
  "oPOM_age",
  "MAOM_age"
)

transit_time_responses <- c(
  "system_transit_time",
  "system_transit_time_median",
  "system_transit_time_95th"
)


# Left column: mean ages of the three carbon pools

p_pool_ages <- make_composite_density_column(
  
  data = composite_contrast_data,
  
  responses = pool_age_responses,
  
  column_title = "A   Mean carbon-pool ages"
  
)


# Right column: three summaries of system transit time

p_transit_time <- make_composite_density_column(
  
  data = composite_contrast_data,
  
  responses = transit_time_responses,
  
  column_title = "B   System transit time"
  
)


# Combine the two columns

figure_2_ages_transit_time <-
  
  p_pool_ages +
  
  p_transit_time +
  
  plot_layout(
    ncol = 2,
    widths = c(1.15, 1)
  ) +
  
  plot_annotation(
    
    title = paste(
      "Posterior treatment contrasts:",
      "carbon-pool ages and transit time"
    ),
    
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 19,
        colour = "black"
      )
    )
    
  ) &
  
  theme(
    legend.position = "bottom"
  )


# Save Figure 2

ggsave(
  
  filename = file.path(
    plots_dir,
    "Posterior_Contrast_Densities_Figure_2_Ages_Transit_Time.png"
  ),
  
  plot = figure_2_ages_transit_time,
  
  width = 15,
  height = 10.5,
  dpi = 400,
  bg = "white"
  
)


ggsave(
  
  filename = file.path(
    plots_dir,
    "Posterior_Contrast_Densities_Figure_2_Ages_Transit_Time.pdf"
  ),
  
  plot = figure_2_ages_transit_time,
  
  width = 15,
  height = 10.5,
  bg = "white"
  
)


print(figure_2_ages_transit_time)


# ---------------------------------------------------------------------------
# 6. Confirm outputs
# ---------------------------------------------------------------------------

cat(
  "\nComposite posterior density figures saved successfully:\n"
)

cat(
  file.path(
    plots_dir,
    "Posterior_Contrast_Densities_Figure_1_Decomposition_Transfer.png"
  ),
  "\n"
)

cat(
  file.path(
    plots_dir,
    "Posterior_Contrast_Densities_Figure_2_Ages_Transit_Time.png"
  ),
  "\n"
)
