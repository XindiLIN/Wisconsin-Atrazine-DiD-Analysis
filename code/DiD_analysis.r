# =============================================================================
# Difference-in-Differences Analysis
# Estimates average causal effects of atrazine prohibition areas (PAs) on
# atrazine concentrations — statewide (Wisconsin) and Dane County
# =============================================================================

library(dplyr)
library(zoo)
library(qte)
library(did)
library(sf)
library(ggplot2)
library(tigris)
library(rnaturalearthdata)
library(GpGp)
library(quantreg)
library(tidyr)
library(patchwork)
library(scico)

source("code/functions.r")

# =============================================================================
# 1. Load Data
# =============================================================================

atrazine_data <- read.csv("data/cleaned_Atrizine_data_all.csv")

# Storet codes and display names for the four atrazine-related compounds
compound_codes <- data.frame(
  code = c("39033",    "46373",             "46374",               "4442"),
  name = c("ATRAZINE", "DE-ETHYL ATRAZINE", "DEISOPROPYL ATRAZINE","DIAMINO ATRAZINE")
)

# =============================================================================
# 2. Helpers
# =============================================================================

# Runs mean DiD for every compound in compound_codes and returns a single
# data frame with a Chemical column and solid_seg IDs for plotting.
run_did_by_compound <- function(df) {
  lapply(seq_len(nrow(compound_codes)), function(i) {
    did_mean(df, storet = compound_codes$code[i])$interpolated |>
      filter(Year >= 1994, Year <= 2025) |>
      mutate(Chemical = compound_codes$name[i])
  }) |>
    bind_rows() |>
    make_solid_segments(group_vars = "Chemical")
}

# Adds 95% CI bounds and selects output columns; group_col is "Chemical" or "Quantile".
# Interpolated is retained so figure files can call make_solid_segments() after reading the CSV.
add_ci <- function(df, group_col) {
  df |>
    mutate(lower = Did - 1.96 * SE, upper = Did + 1.96 * SE) |>
    select(Year, Did, SE, lower, upper, Interpolated, all_of(group_col))
}

target_qs    <- c(0.25, 0.50, 0.75, 0.90, 0.95, 0.98)
all_q_levels <- paste0(target_qs * 100, "th quantile")

# Runs quantile DiD across all target quantiles and returns a single data frame
# with a Quantile factor column and solid_seg IDs for plotting.
run_quantile_did <- function(df) {
  lapply(target_qs, function(q_val) {
    did_quantile(df, storet = "39033", q = q_val)$interpolated |>
      filter(Year >= 1994, Year <= 2025) |>
      mutate(Quantile = factor(paste0(q_val * 100, "th quantile"), levels = all_q_levels))
  }) |>
    bind_rows() |>
    make_solid_segments(group_vars = "Quantile")
}

# =============================================================================
# 3. Wisconsin — All Compounds
# =============================================================================

# Mean DiD
did_results_wi <- run_did_by_compound(atrazine_data)
did_ci_wi      <- add_ci(did_results_wi, "Chemical")
write.csv(did_ci_wi, "results/mean_DiD_CI.csv", row.names = FALSE)

# Quantile DiD (atrazine only)
q_results_wi <- run_quantile_did(atrazine_data)
q_ci_wi      <- add_ci(q_results_wi, "Quantile")
write.csv(q_ci_wi, "results/quantile_DiD_CI.csv", row.names = FALSE)

# =============================================================================
# 4. Dane County — All Compounds
# =============================================================================

dane_data <- atrazine_data |>
  filter(PA_ID_2 %in% c(951301L, 91101L, 962301L, 935704L))

# Mean DiD
did_results_dane <- run_did_by_compound(dane_data)
did_ci_dane      <- add_ci(did_results_dane, "Chemical")
write.csv(did_ci_dane, "results/mean_DiD_CI_dane.csv", row.names = FALSE)

# Quantile DiD (atrazine only)
q_results_dane <- run_quantile_did(dane_data)
q_ci_dane      <- add_ci(q_results_dane, "Quantile")
write.csv(q_ci_dane, "results/quantile_DiD_CI_dane.csv", row.names = FALSE)
