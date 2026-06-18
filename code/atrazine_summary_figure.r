# =============================================================================
# Atrazine Data Summary Figures
# Visualize cumulative prohibition area coverage and atrazine detection over time
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(scico)
library(patchwork)

# =============================================================================
# 1. Load Data
# =============================================================================

atrazine_data <- read.csv("data/cleaned_Atrizine_data_all.csv")

# =============================================================================
# 2. Cumulative Prohibition Area (PA) by Year
# =============================================================================

# Unique PA polygons with their establishment years
pa_area_data <- unique(atrazine_data[, c("PA_ID_2", "SHAPE_area_2", "Year.add")])

# Annual cumulative area across all PAs established up to each year
cumulative_pa <- pa_area_data |>
  group_by(Year.add) |>
  summarise(area = sum(SHAPE_area_2, na.rm = TRUE), .groups = "drop") |>
  arrange(Year.add) |>
  mutate(cumulative_area_km2 = cumsum(area) / 1e6)

# Expand to full 1986–2025 range: forward-fill, then zero-fill leading NAs
cumulative_pa <- tibble(Year = 1986:2025) |>
  left_join(cumulative_pa, by = c("Year" = "Year.add")) |>
  fill(cumulative_area_km2, .direction = "down") |>
  replace_na(list(cumulative_area_km2 = 0)) |>
  select(Year, cumulative_area_km2)

# =============================================================================
# 3. Detection Count Function
# =============================================================================

# Returns per-year mean concentration and sample counts for a given Storet code.
# PA:     within 1 km of a PA boundary AND after the PA was established
#         (year >= 1993 for pre-1993 PAs; year > Year.add otherwise).
# Non-PA: outside 1 km, or inside 1 km before the PA was established.
detection_counts <- function(df, storet = "39033") {
  summarised <- df |>
    filter(Storet.Parameter.Code == as.character(storet)) |>
    mutate(
      is_pa     = (distance < 1) &
                    ((Year <= 1993 & Year.add == 1993) | (Year > 1993 & Year > Year.add)),
      is_non_pa = (distance > 1) | (distance < 1 & Year < Year.add)
    ) |>
    group_by(Year) |>
    summarise(
      pa          = mean(Sample.Analytical.Result.Amount[is_pa],     na.rm = TRUE),
      n_pa        = sum(!is.na(Sample.Analytical.Result.Amount[is_pa])),
      n_pa_nz     = sum(Sample.Analytical.Result.Amount[is_pa] > 0,  na.rm = TRUE),
      non_pa      = mean(Sample.Analytical.Result.Amount[is_non_pa], na.rm = TRUE),
      n_non_pa    = sum(!is.na(Sample.Analytical.Result.Amount[is_non_pa])),
      n_non_pa_nz = sum(Sample.Analytical.Result.Amount[is_non_pa] > 0, na.rm = TRUE),
      n_total     = n(),
      .groups = "drop"
    )

  # Expand to full 1985–2025 range, filling count NAs with 0
  tibble(Year = 1985:2025) |>
    left_join(summarised, by = "Year") |>
    mutate(across(c(n_pa, n_pa_nz, n_non_pa, n_non_pa_nz, n_total), ~replace_na(.x, 0)))
}

# =============================================================================
# 4. Compute Detection Counts per Compound
# =============================================================================

counts_atrazine <- detection_counts(atrazine_data, storet = "39033")
counts_dea      <- detection_counts(atrazine_data, storet = "46373")  # de-ethyl atrazine
counts_dei      <- detection_counts(atrazine_data, storet = "46374")  # deisopropyl atrazine
counts_dia      <- detection_counts(atrazine_data, storet = "4442")   # diamino atrazine

# =============================================================================
# 5. Color Palette and Helpers
# =============================================================================

# cm.batlow(np.linspace(0,1,12)) indices 1, 4, 6 (0-based) → [2], [5], [7] in R
batlow12  <- scico(12, palette = "batlow")
col_blue  <- batlow12[2]   # navy blue
col_green <- batlow12[5]   # green
col_olive <- batlow12[7]   # olive/golden

# Alpha-blend a hex color against a white background
blend <- function(hex, alpha) {
  v <- col2rgb(hex) / 255
  rgb(alpha * v[1] + (1 - alpha), alpha * v[2] + (1 - alpha), alpha * v[3] + (1 - alpha))
}

# =============================================================================
# 6. Subplot 1 — Atrazine Concentration and Sample Counts Over Time
# =============================================================================

bar_width <- 0.4

# Maps sample counts onto the concentration y-axis; *1.05 keeps bars ~5% below axis max
conc_scale <- max(c(counts_atrazine$n_pa, counts_atrazine$n_non_pa), na.rm = TRUE) /
  max(c(counts_atrazine$non_pa, counts_atrazine$pa), na.rm = TRUE) * 1.05

bar_fills <- c(
  "Atrazine samples in PA"      = blend(col_blue,  0.25),
  "Atrazine detects in PA"      = blend(col_blue,  0.65),
  "Atrazine samples outside PA" = blend(col_olive, 0.25),
  "Atrazine detects outside PA" = blend(col_olive, 0.65)
)

# Samples drawn first so detects render on top (mimics matplotlib layering)
bar_data <- bind_rows(
  counts_atrazine |> transmute(x = Year - bar_width / 2, y = n_pa        / conc_scale, grp = "Atrazine samples in PA"),
  counts_atrazine |> transmute(x = Year + bar_width / 2, y = n_non_pa    / conc_scale, grp = "Atrazine samples outside PA"),
  counts_atrazine |> transmute(x = Year - bar_width / 2, y = n_pa_nz     / conc_scale, grp = "Atrazine detects in PA"),
  counts_atrazine |> transmute(x = Year + bar_width / 2, y = n_non_pa_nz / conc_scale, grp = "Atrazine detects outside PA")
) |>
  mutate(grp = factor(grp, levels = names(bar_fills)))

p1 <- ggplot() +
  geom_col(data = bar_data, aes(x = x, y = y, fill = grp),
           width = bar_width, position = "identity") +
  # Outside-PA concentration (solid, blue)
  geom_line( data = counts_atrazine, aes(x = Year, y = non_pa), color = col_blue, linewidth = 0.8) +
  geom_point(data = counts_atrazine, aes(x = Year, y = non_pa), color = col_blue, size = 2) +
  # Inside-PA concentration: dashed pre-1993, solid post-1993 (olive)
  geom_line( data = filter(counts_atrazine, Year <= 1993), aes(x = Year, y = pa),
             color = col_olive, linetype = "dashed", linewidth = 0.8) +
  geom_line( data = filter(counts_atrazine, Year >= 1993), aes(x = Year, y = pa),
             color = col_olive, linewidth = 0.8) +
  geom_point(data = filter(counts_atrazine, Year >= 1993), aes(x = Year, y = pa),
             color = col_olive, size = 2) +
  scale_fill_manual(values = bar_fills, name = NULL) +
  scale_x_continuous(limits = c(1987, 2025), breaks = seq(1990, 2025, by = 5)) +
  scale_y_continuous(
    limits   = c(-0.1, 1.6),
    name     = expression("Mean Concentration [" * mu * "g/L]"),
    expand   = expansion(mult = c(0, 0.05)),
    sec.axis = sec_axis(~ . * conc_scale, name = "Number of samples")
  ) +
  labs(x = "Year") +
  guides(fill = guide_legend(ncol = 1)) +
  theme_classic(base_size = 12) +
  theme(
    legend.position    = c(0.73, 0.72),
    legend.background  = element_blank(),
    legend.key.size    = unit(0.45, "cm"),
    legend.text        = element_text(size = 12),
    axis.title         = element_text(size = 16),
    axis.text          = element_text(size = 14),
    axis.line.y.right  = element_line(),
    axis.ticks.y.right = element_line(),
    axis.text.y.right  = element_text(size = 14)
  )

# =============================================================================
# 7. Subplot 2 — Cumulative PA Area and Total Sample Counts Over Time
# =============================================================================

stacked <- bind_rows(
  counts_atrazine |> transmute(Year, count = n_total, compound = "Atrazine"),
  counts_dea      |> transmute(Year, count = n_total, compound = "De-ethyl atrazine"),
  counts_dei      |> transmute(Year, count = n_total, compound = "Deisopropyl atrazine"),
  counts_dia      |> transmute(Year, count = n_total, compound = "Diamino atrazine")
) |>
  mutate(compound = factor(compound, levels = c(
    "Atrazine", "De-ethyl atrazine", "Deisopropyl atrazine", "Diamino atrazine"
  )))

# Maps stacked sample totals onto the cumulative area y-axis; *1.05 keeps bars ~5% below axis max
area_scale <- stacked |>
  group_by(Year) |>
  summarise(total = sum(count, na.rm = TRUE), .groups = "drop") |>
  pull(total) |>
  max(na.rm = TRUE) /
  max(cumulative_pa$cumulative_area_km2, na.rm = TRUE) * 1.05

compound_fills <- c(
  "Atrazine"             = blend(col_green, 0.99),
  "De-ethyl atrazine"    = blend(col_green, 0.75),
  "Deisopropyl atrazine" = blend(col_green, 0.50),
  "Diamino atrazine"     = blend(col_green, 0.25)
)

p2 <- ggplot() +
  geom_col(data = stacked,
           aes(x = Year, y = count / area_scale, fill = compound),
           width = 0.8, position = "stack") +
  geom_line(data = cumulative_pa,
            aes(x = Year, y = cumulative_area_km2),
            color = "black", linewidth = 1.2, alpha = 0.7) +
  scale_fill_manual(values = compound_fills, name = NULL) +
  scale_x_continuous(limits = c(1987, 2025), breaks = seq(1990, 2025, by = 5)) +
  scale_y_continuous(
    name     = expression("Cumulative PA [km" ^ 2 * "]"),
    expand   = expansion(mult = c(0, 0.05)),
    sec.axis = sec_axis(~ . * area_scale, name = "Number of samples")
  ) +
  labs(x = "Year") +
  guides(fill = guide_legend(nrow = 1)) +
  theme_classic(base_size = 12) +
  theme(
    legend.position    = "bottom",
    legend.background  = element_blank(),
    legend.key.size    = unit(0.45, "cm"),
    legend.text        = element_text(size = 12),
    axis.title         = element_text(size = 16),
    axis.text          = element_text(size = 14),
    axis.line.y.right  = element_line(),
    axis.ticks.y.right = element_line(),
    axis.text.y.right  = element_text(size = 14)
  )

# =============================================================================
# 8. Combine and Save
# =============================================================================

p1 / p2 + plot_layout(heights = c(1, 1))

ggsave("figures/dataset_statistics2.png", width = 10, height = 7.5, dpi = 150)
