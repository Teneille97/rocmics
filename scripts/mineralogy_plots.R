
library(ggplot2)
library(dplyr)
library(tidyr)

# --------------------------------------------------
# 1. Mineralogical composition (wt%)
# --------------------------------------------------

mineralogy <- tibble(
  Treatment = c(
    "Bolsdorfer basalt",
    "Eifelgold tephrite",
    "Hühnerberg basalt",
    "Lime"
  ),
  Diopside = c(45, 41.5, 23, 0),
  Nepheline = c(31, 10.5, 0, 0),
  Magnetite = c(7.5, 0, 5.5, 0),
  Akermanite = c(6.5, 0, 0, 0),
  Fluorapatite = c(4.5, 0, 0, 0),
  Plagioclase = c(0, 14.5, 26.5, 0),
  Leucite = c(0, 12, 0, 0),
  Muscovite = c(0, 6.5, 0, 0),
  `2:1 layer silicates` = c(0, 0, 27.5, 0),
  Forsterite = c(0, 0, 6.5, 0),
  `CaCO3` = c(0, 0, 0, 100)
)

# --------------------------------------------------
# 2. Long format and calculate Other
# --------------------------------------------------

plot_data <- mineralogy %>%
  pivot_longer(
    cols = -Treatment,
    names_to = "Mineral",
    values_to = "Percentage"
  ) %>%
  group_by(Treatment) %>%
  mutate(
    Other = 100 - sum(Percentage)
  ) %>%
  ungroup() %>%
  filter(Percentage > 0) %>%
  select(Treatment, Mineral, Percentage) %>%
  bind_rows(
    mineralogy %>%
      rowwise() %>%
      mutate(
        Other = 100 - sum(c_across(-Treatment))
      ) %>%
      ungroup() %>%
      filter(Other > 0) %>%
      transmute(
        Treatment,
        Mineral = "Other",
        Percentage = Other
      )
  )

# --------------------------------------------------
# 3. Mineral ordering and segment positions
# --------------------------------------------------

mineral_levels <- c(
  "Diopside",
  "Nepheline",
  "Magnetite",
  "Akermanite",
  "Fluorapatite",
  "Plagioclase",
  "Leucite",
  "Muscovite",
  "2:1 layer silicates",
  "Forsterite",
  "CaCO3",
  "Other"
)

plot_data <- plot_data %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c(
        "Bolsdorfer basalt",
        "Eifelgold tephrite",
        "Hühnerberg basalt",
        "Lime"
      )
    ),
    Mineral = factor(
      Mineral,
      levels = mineral_levels
    )
  ) %>%
  arrange(Treatment, Mineral) %>%
  group_by(Treatment) %>%
  mutate(
    ymax = cumsum(Percentage),
    ymin = lag(ymax, default = 0),
    label_position = (ymin + ymax) / 2,
    label = ifelse(
      Percentage >= 4.5,
      paste0(round(Percentage, 1), "%"),
      ""
    )
  ) %>%
  ungroup()

# --------------------------------------------------
# 4. Geological colour palette
# --------------------------------------------------

mineral_colours <- c(
  "Diopside" = "#668F83",
  "Nepheline" = "#D6A15D",
  "Magnetite" = "#59636B",
  "Akermanite" = "#B58A73",
  "Fluorapatite" = "#9DAD78",
  "Plagioclase" = "#83A9C5",
  "Leucite" = "#C98170",
  "Muscovite" = "#9785AD",
  "2:1 layer silicates" = "#B5A4C6",
  "Forsterite" = "#91AFA4",
  "CaCO3" = "#D9CBA6",
  "Other" = "#D5D8D3"
)

# --------------------------------------------------
# 5. Donut chart
# --------------------------------------------------

p <- ggplot(
  plot_data,
  aes(
    ymin = ymin,
    ymax = ymax,
    xmin = 2.1,
    xmax = 3.5,
    fill = Mineral
  )
) +
  geom_rect(
    colour = "#43514C",
    linewidth = 0.45,
    alpha = 0.88
  ) +
  geom_text(
    aes(
      x = 2.8,
      y = label_position,
      label = label
    ),
    size = 3.4,
    fontface = "bold",
    colour = "#263B36"
  ) +
  coord_polar(theta = "y") +
  xlim(0.5, 3.7) +
  facet_wrap(
    ~Treatment,
    nrow = 1
  ) +
  scale_fill_manual(
    values = mineral_colours,
    drop = FALSE
  ) +
  labs(
    title = "Mineralogical composition of soil amendments",
    subtitle = "Dominant mineral phases (wt%)",
    fill = "Mineral phase"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.background = element_rect(
      fill = "#FAFAF7",
      colour = NA
    ),
    panel.background = element_rect(
      fill = "#FAFAF7",
      colour = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 12,
      colour = "#34443F"
    ),
    strip.background = element_rect(
      fill = "#E9EDE8",
      colour = NA
    ),
    plot.title = element_text(
      face = "bold",
      size = 16,
      colour = "#34443F",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 10,
      colour = "#75817B",
      hjust = 0.5
    ),
    legend.position = "bottom",
    legend.title = element_text(
      face = "bold",
      colour = "#34443F"
    ),
    legend.text = element_text(
      size = 9,
      colour = "#495653"
    ),
    legend.key.size = unit(0.4, "cm"),
    legend.spacing.x = unit(0.2, "cm"),
    panel.spacing = unit(1.5, "lines"),
    plot.margin = margin(15, 15, 10, 15)
  ) +
  guides(
    fill = guide_legend(
      nrow = 3,
      byrow = TRUE
    )
  )

p

# --------------------------------------------------
# 6. Export
# --------------------------------------------------

ggsave(
  "treatment_mineralogy_donutcharts.png",
  p,
  width = 14,
  height = 6,
  dpi = 600,
  bg = "#FAFAF7"
)

ggsave(
  "treatment_mineralogy_donutcharts.pdf",
  p,
  width = 14,
  height = 6,
  bg = "#FAFAF7"
)

# --------------------------------------------------
# 7. Export mineralogical composition table
# --------------------------------------------------

mineralogy_table <- plot_data %>%
  select(Treatment, Mineral, Percentage) %>%
  arrange(Treatment, desc(Percentage))

print(mineralogy_table)
