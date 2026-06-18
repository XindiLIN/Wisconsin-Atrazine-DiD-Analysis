# =============================================================================
# Quantile DiD Figure
# Plots 90th, 95th, and 98th percentile DiD estimates for atrazine (Wisconsin)
# =============================================================================

library(dplyr)
library(ggplot2)

source("code/functions.r")

# =============================================================================
# 1. Load Data
# =============================================================================

high_q_levels <- c("90th quantile", "95th quantile", "98th quantile")

# Read Wisconsin quantile results; filter to high quantiles only
q_did_wi <- read.csv("results/quantile_DiD_CI.csv") |>
  filter(Quantile %in% high_q_levels) |>
  mutate(Quantile = factor(Quantile, levels = high_q_levels)) |>
  make_solid_segments(group_vars = "Quantile")

# =============================================================================
# 2. Plot
# =============================================================================

quantile_colors <- c(
  "90th quantile" = "#b5a32a",
  "95th quantile" = "#c07878",
  "98th quantile" = "#6e1515"
)

# Dashed line = interpolated years; solid line = directly estimated (n >= 10)
fig_quantile <- ggplot(q_did_wi, aes(x = Year, y = Did, color = Quantile, fill = Quantile)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lower, ymax = upper), color = NA, alpha = 0.15) +
  geom_line(linewidth = 0.7, linetype = "22") +
  geom_line(data = ~filter(.x, !Interpolated),
            aes(group = interaction(Quantile, solid_seg)),
            linewidth = 0.7, linetype = "solid") +
  geom_point(size = 1.8, shape = 16) +
  scale_color_manual(values = quantile_colors) +
  scale_fill_manual(values = quantile_colors) +
  labs(
    title = "Atrazine DiD Quantile",
    x     = "Year",
    y     = "DiD [μg/L]",
    color = NULL,
    fill  = NULL
  ) +
  theme_bw() +
  theme(
    plot.title         = element_text(size = 17, hjust = 0.5, face = "bold"),
    axis.title         = element_text(size = 16),
    axis.text          = element_text(size = 14),
    legend.position    = c(0.7, 0.8),
    legend.background  = element_rect(fill = "white", color = NA),
    legend.text        = element_text(size = 12),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_line(color = "gray88", linewidth = 0.3),
    panel.grid.major.y = element_line(color = "gray88", linewidth = 0.3)
  )

# =============================================================================
# 3. Save
# =============================================================================

ggsave(
  filename = "figures/quantile_DiD.png",
  plot     = fig_quantile,
  width    = 5,
  height   = 3.6,
  dpi      = 300
)
