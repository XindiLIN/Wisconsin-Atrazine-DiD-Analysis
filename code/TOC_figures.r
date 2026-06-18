# =============================================================================
# TOC Figures
# (1) Wisconsin Atrazine Prohibition Areas map
# (2) Mean DiD trends for all four compounds
# =============================================================================

library(sf)
library(ggplot2)
library(tigris)

# =============================================================================
# 1. Wisconsin Atrazine Prohibition Areas Map
# =============================================================================

atrazine_areas <- st_read("data/prohibition_shp/Atrazine_prohibition_areas_all.shp")
wi_counties    <- counties(state = "WI", cb = TRUE, class = "sf")

# Transform both layers to WGS84 for consistent alignment
atrazine_areas <- st_transform(atrazine_areas, 4326)
wi_counties    <- st_transform(wi_counties, 4326)

fig_pa_map <- ggplot() +
  geom_sf(data = wi_counties, fill = "ivory", color = "gray60", linewidth = 0.3) +
  geom_sf(data = atrazine_areas,
          aes(fill = "Wisconsin Atrazine Prohibition Areas"),
          color = "brown") +
  scale_fill_manual(values = c("Wisconsin Atrazine Prohibition Areas" = "brown"),
                    name = NULL) +
  theme_void() +
  theme(
    legend.position      = c(1, -0.05),
    legend.justification = c("right", "bottom"),
    legend.background    = element_rect(fill = "white", color = NA),
    legend.key           = element_rect(fill = NA, color = NA),
    legend.text          = element_text(size = 13, face = "bold"),
    plot.margin          = margin(t = 5, r = 5, b = 80, l = 5)
  )

ggsave("figures/atrazine_prohibition_area.png",
       plot = fig_pa_map, width = 6, height = 6, dpi = 150)

# =============================================================================
# 2. Mean DiD Trends — All Four Compounds
# =============================================================================

mean_DiD_CI <- read.csv("results/mean_DiD_CI.csv")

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

# 2025 atrazine DiD value used for the annotation arrow
atrazine_did_2025 <- mean_DiD_CI[mean_DiD_CI$Chemical == "ATRAZINE" &
                                    mean_DiD_CI$Year == 2025, "Did"]

fig_did_summary <- ggplot(mean_DiD_CI, aes(x = Year, y = Did, color = Chemical)) +
  geom_hline(yintercept = 0,                color = "gray20", linewidth = 0.6, linetype = "dashed") +
  geom_hline(yintercept = atrazine_did_2025, color = "gray20", linewidth = 0.6, linetype = "dashed") +
  # Double-headed arrow showing the PA effect magnitude at 2025
  annotate("segment",
           x = 2026, xend = 2026,
           y = 0, yend = atrazine_did_2025,
           arrow  = arrow(ends = "both", type = "closed", length = unit(0.08, "inches")),
           color  = "black", linewidth = 1) +
  annotate("text",
           x     = 2026.5,
           y     = atrazine_did_2025 / 2,
           label = "Prohibition\narea (PA)\neffect",
           hjust = 0, size = 5, color = "black") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5, shape = 16) +
  scale_color_manual(values = chemical_colors, labels = chem_labels, name = NULL) +
  scale_x_continuous(breaks = seq(1995, 2025, by = 5)) +
  coord_cartesian(clip = "off") +
  labs(x = "Year", y = "DiD [μg/L]") +
  theme_minimal() +
  theme(
    legend.position      = c(0.99, 0.99),
    legend.justification = c("right", "top"),
    legend.background    = element_rect(fill = "white", color = NA),
    legend.key           = element_blank(),
    legend.text          = element_text(size = 16),
    axis.title.x         = element_text(size = 16),
    axis.title.y         = element_text(size = 16),
    axis.text.x          = element_text(size = 15, color = "black"),
    axis.text.y          = element_text(size = 15, color = "black"),
    plot.margin          = margin(t = 5, r = 80, b = 5, l = 5)
  )

ggsave("figures/did_summary.png",
       plot = fig_did_summary, width = 6.2, height = 4.8, dpi = 150)
