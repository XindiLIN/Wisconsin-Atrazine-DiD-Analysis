# =============================================================================
# Mean DiD Figure
# Four-panel plot: one panel per atrazine compound (Wisconsin statewide).
# Atrazine panel overlays statewide (All PAs) and Dane County estimates.
# =============================================================================

library(dplyr)
library(ggplot2)
library(patchwork)

source("code/functions.r")

# =============================================================================
# 1. Load Data
# =============================================================================

# Statewide: all four compounds; make_solid_segments restores solid_seg for plotting
mean_did_wi <- read.csv("results/mean_DiD_CI.csv") |>
  make_solid_segments(group_vars = "Chemical")

# Dane County: atrazine only, used for the overlay in the Atrazine panel
mean_did_dane <- read.csv("results/mean_DiD_CI_dane.csv") |>
  filter(Chemical == "ATRAZINE")

# =============================================================================
# 2. Plot Settings
# =============================================================================

chemical_colors <- c(
  "ATRAZINE"             = "#2b2b2b",
  "DE-ETHYL ATRAZINE"    = "#4a5a38",
  "DEISOPROPYL ATRAZINE" = "#8a7040",
  "DIAMINO ATRAZINE"     = "#c47878"
)

chem_labels <- c(
  "ATRAZINE"             = "Atrazine",
  "DE-ETHYL ATRAZINE"    = "De-ethyl atrazine",
  "DEISOPROPYL ATRAZINE" = "Deisopropyl atrazine",
  "DIAMINO ATRAZINE"     = "Diamino atrazine"
)

chemicals_ordered <- names(chem_labels)

# Two-series color map used only in the Atrazine panel
series_colors <- c("All PAs" = "#2b2b2b", "Dane Co." = "#757575")

# Shared theme applied to every panel
panel_theme <- theme_bw() +
  theme(
    legend.position    = "none",
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_line(color = "gray88", linewidth = 0.3, linetype = "dashed"),
    panel.grid.major.y = element_line(color = "gray88", linewidth = 0.3),
    axis.title.y       = element_text(size = 16),
    axis.title.x       = element_blank(),
    axis.text          = element_text(size = 14),
    plot.title         = element_text(size = 17, hjust = 0.5, face = "plain"),
    plot.margin        = margin(4, 10, 2, 6)
  )

# =============================================================================
# 3. Build Panels
# =============================================================================

# One plot per compound; the Atrazine panel overlays All PAs and Dane Co.
# Dashed line = interpolated years; solid line = directly estimated (n >= 10)
panel_plots <- lapply(seq_along(chemicals_ordered), function(i) {
  chem <- chemicals_ordered[i]
  dat  <- mean_did_wi |> filter(Chemical == chem)

  if (chem == "ATRAZINE") {
    combined <- bind_rows(
      dat           |> mutate(Series = "All PAs"),
      mean_did_dane |> mutate(Series = "Dane Co.")
    ) |>
      make_solid_segments(group_vars = "Series")

    p <- ggplot(combined, aes(x = Year, y = Did, color = Series, fill = Series)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.4) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
      geom_line(linewidth = 0.5, linetype = "22") +
      geom_line(data = ~filter(.x, !Interpolated), aes(group = solid_seg),
                linewidth = 0.5, linetype = "solid") +
      geom_point(aes(shape = Series), size = 1.5) +
      scale_color_manual(values = series_colors) +
      scale_fill_manual(values = series_colors) +
      scale_shape_manual(values = c("All PAs" = 16, "Dane Co." = 15)) +
      coord_cartesian(ylim = c(-1, 0.8)) +
      labs(title = chem_labels[chem], y = "DiD [μg/L]",
           color = NULL, fill = NULL, shape = NULL) +
      panel_theme +
      theme(legend.position   = c(0.78, 0.78),
            legend.background = element_rect(fill = "white", color = NA),
            legend.text       = element_text(size = 12))
  } else {
    p <- ggplot(dat, aes(x = Year, y = Did, color = Chemical, fill = Chemical)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.4) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
      geom_line(linewidth = 0.5, linetype = "22") +
      geom_line(data = ~filter(.x, !Interpolated), aes(group = solid_seg),
                linewidth = 0.5, linetype = "solid") +
      geom_point(size = 1.5, shape = 16) +
      scale_color_manual(values = chemical_colors) +
      scale_fill_manual(values = chemical_colors) +
      coord_cartesian(ylim = c(-1, 0.8)) +
      labs(title = chem_labels[chem], y = "DiD [μg/L]") +
      panel_theme
  }

  # Add x-axis label only on the bottom panel
  if (i == length(chemicals_ordered)) {
    p <- p + labs(x = "Year") +
      theme(axis.title.x = element_text(size = 16),
            plot.margin  = margin(4, 10, 6, 6))
  }
  p
})

# =============================================================================
# 4. Combine and Save
# =============================================================================

fig_mean_did <- wrap_plots(panel_plots, ncol = 1)

ggsave(
  filename = "figures/mean_DiD_trends.png",
  plot     = fig_mean_did,
  width    = 5,
  height   = 10,
  dpi      = 300
)
