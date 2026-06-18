# =============================================================================
# DiD Estimation Functions
# Core utilities for Difference-in-Differences estimation (mean and quantile)
# =============================================================================

# =============================================================================
# 1. Aggregation and Variance Helpers
# =============================================================================

# Returns the mean (q = NULL) or q-th quantile of x; NA if x is empty
agg_func <- function(x, q = NULL) {
  if (length(x) == 0) return(NA_real_)
  if (is.null(q)) mean(x, na.rm = TRUE) else quantile(x, probs = q, na.rm = TRUE)
}

# Sparsity: (Q(tau+h) - Q(tau-h)) / (2h) ≈ 1 / f(Q(tau)), used for quantile SE
estimate_sparsity <- function(y, tau) {
  y <- y[!is.na(y)]
  n <- length(y)
  if (n < 5) return(NA_real_)
  h       <- bandwidth.rq(tau, n, hs = TRUE)
  q_upper <- quantile(y, probs = min(tau + h, 1), type = 7, na.rm = TRUE)
  q_lower <- quantile(y, probs = max(tau - h, 0), type = 7, na.rm = TRUE)
  as.numeric((q_upper - q_lower) / (2 * h))
}

# Variance of the mean (q = NULL) or quantile estimator (Maritz-Jarrett)
est_var <- function(x, q = NULL) {
  n <- sum(!is.na(x))
  if (is.null(q)) {
    if (n > 1) var(x, na.rm = TRUE) / n else NA_real_
  } else {
    if (n < 10) return(NA_real_)
    s <- estimate_sparsity(x, q)
    (q * (1 - q) * s^2) / n
  }
}

# =============================================================================
# 2. Core DiD Estimator
# =============================================================================

# Computes per-year DiD estimates and SE for a given Storet code.
# q = NULL  → mean DiD;  q ∈ (0, 1) → quantile DiD at level q.
#
# Treatment definition:
#   Treated at time t:  within 1 km of a PA AND after PA establishment
#                       (year >= 1993 for pre-1993 PAs; year > Year.add otherwise)
#   Control at time t:  outside 1 km
#   Pre-treatment baseline: all years strictly before t under the same PA rule
#
# DiD is computed only when year >= 1994 and all four subgroups have >= 10 obs.
# Missing DiD values are then linearly interpolated (na.approx, no extrapolation).
#
# Returns a list with two data frames:
#   $original:     one row per year, raw (uninterpolated) estimates
#   $interpolated: same, with gaps filled and an Interpolated flag column
calc_did <- function(df, storet = "39033", q = NULL) {
  dfa        <- df |> filter(Storet.Parameter.Code == as.character(storet))
  year_range <- 1985:2026
  amt        <- "Sample.Analytical.Result.Amount"   # shorthand for the long column name

  did_df <- data.frame(
    Year            = year_range,
    Y_treated_t     = NA_real_,    # treated group estimate at time t
    Y_control_t     = NA_real_,    # control group estimate at time t
    Y_treated_pre   = NA_real_,    # treated group pre-treatment baseline
    Y_control_pre   = NA_real_,    # control group pre-treatment baseline
    Did             = NA_real_,    # DiD point estimate
    Var_treated_t   = NA_real_,
    Var_control_t   = NA_real_,
    Var_treated_pre = NA_real_,
    Var_control_pre = NA_real_,
    SE              = NA_real_,    # standard error of DiD
    n_treated_t     = NA_integer_,
    n_treated_pre   = NA_integer_,
    n_control_t     = NA_integer_,
    n_control_pre   = NA_integer_
  )

  for (i in seq_along(year_range)) {
    yr <- year_range[i]

    # Subset the four subgroups for this year
    if (yr <= 1993) {
      treated_t   <- dfa |> filter(Year == yr, distance < 1, Year.add == 1993)
      treated_pre <- dfa |> filter(Year < yr,  distance < 1, Year.add == 1993)
    } else {
      treated_t   <- dfa |> filter(Year == yr, distance < 1, Year > Year.add)
      treated_pre <- dfa |> filter(Year < yr,  distance < 1, Year < Year.add)
    }
    control_t   <- dfa |> filter(Year == yr, distance > 1)
    control_pre <- dfa |> filter(Year < yr,  distance > 1)

    # Sample sizes
    n_tt <- sum(!is.na(treated_t[[amt]]))
    n_ct <- sum(!is.na(control_t[[amt]]))
    n_tp <- sum(!is.na(treated_pre[[amt]]))
    n_cp <- sum(!is.na(control_pre[[amt]]))

    did_df$n_treated_t[i]   <- n_tt
    did_df$n_control_t[i]   <- n_ct
    did_df$n_treated_pre[i] <- n_tp
    did_df$n_control_pre[i] <- n_cp

    # Point estimates
    did_df$Y_treated_t[i]   <- agg_func(treated_t[[amt]],   q)
    did_df$Y_control_t[i]   <- agg_func(control_t[[amt]],   q)
    did_df$Y_treated_pre[i] <- agg_func(treated_pre[[amt]],  q)
    did_df$Y_control_pre[i] <- agg_func(control_pre[[amt]],  q)

    # Variances
    did_df$Var_treated_t[i]   <- est_var(treated_t[[amt]],   q)
    did_df$Var_control_t[i]   <- est_var(control_t[[amt]],   q)
    did_df$Var_treated_pre[i] <- est_var(treated_pre[[amt]],  q)
    did_df$Var_control_pre[i] <- est_var(control_pre[[amt]],  q)

    # DiD only for post-treatment years with sufficient observations in all groups
    if (yr >= 1994 && n_tt >= 10 && n_ct >= 10 && n_tp >= 10 && n_cp >= 10) {
      did_df$Did[i] <- (did_df$Y_treated_t[i] - did_df$Y_treated_pre[i]) -
                       (did_df$Y_control_t[i]  - did_df$Y_control_pre[i])
      did_df$SE[i]  <- sqrt(did_df$Var_treated_t[i]   + did_df$Var_treated_pre[i] +
                            did_df$Var_control_t[i]   + did_df$Var_control_pre[i])
    }
  }

  # Linearly interpolate across sparse years (no extrapolation past observed edges)
  cols_to_interp <- c("Y_treated_t", "Y_control_t", "Y_treated_pre", "Y_control_pre", "Did", "SE")
  did_interp <- did_df
  did_interp[cols_to_interp] <- lapply(did_df[cols_to_interp], function(x) {
    if (sum(!is.na(x)) > 1) na.approx(x, na.rm = FALSE) else x
  })

  # Flag years where Did was originally NA and got filled by interpolation
  did_interp$Interpolated <- is.na(did_df$Did) & !is.na(did_interp$Did)

  # Drop edge years na.approx could not fill (would mis-classify as observed in plots)
  did_interp <- did_interp[!is.na(did_interp$Did), ]

  list(original = did_df, interpolated = did_interp)
}

# =============================================================================
# 3. Public API Wrappers
# =============================================================================

did_mean <- function(df, storet = "39033") {
  calc_did(df, storet, q = NULL)
}

did_quantile <- function(df, storet = "39033", q = 0.9) {
  calc_did(df, storet, q)
}

# =============================================================================
# 4. Plotting Utility
# =============================================================================

# Assigns a unique solid_seg ID to each consecutive run of observed (non-interpolated) years.
# Pass group_vars (e.g. "Chemical") for faceted data.
# Use aes(group = solid_seg) in geom_line to prevent lines bridging interpolated gaps.
make_solid_segments <- function(df, group_vars = character(0)) {
  df |>
    group_by(across(all_of(group_vars))) |>
    arrange(Year, .by_group = TRUE) |>
    mutate(
      solid_seg = {
        is_obs   <- !Interpolated
        boundary <- c(TRUE, diff(Year) > 1L | (is_obs[-length(is_obs)] != is_obs[-1]))
        cumsum(boundary)
      }
    ) |>
    ungroup()
}
