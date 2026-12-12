# ==============================================================================
# g9_19_riclpm_power.R
# How many participants / waves would a random-intercept CLPM need?
# ==============================================================================
#
# Monte Carlo power analysis with powRICLPM (Mulder 2023, Struct Equ Modeling
# 30:645-658; doi:10.1080/10705511.2022.2122467). Not a re-analysis of the data:
# it asks, for designs like NESDO, how many participants a bivariate RI-CLPM would
# need for 80% power to detect a within-person cross-lagged effect.
#
# Population values, informed by the exploratory RI-CLPM runs (g9_12):
#   ICC (share of variance that is stable between persons): 0.5 and 0.7
#     (apathy ~0.7-0.8, capacity for pleasure ~0.35, depressed mood ~0.5)
#   correlation between random intercepts: 0.6 (observed 0.53-0.75)
#   within-person autoregressive effects: 0.3
#   within-person cross-lagged effect: 0.10 (small) or 0.15 (modest), both directions
#   within-person residual correlation: 0.2; indicator reliability 1 or 0.7 (a single
#     item such as capacity for pleasure is far from perfectly reliable)
#   lagged effects constrained equal over time ("lagged"), the most powerful option
#   time points 3-6; N 250-5,000 in steps of 250; 1,000 replications per condition
#
# Output: outputs/g9_19_01_riclpm_power.csv (power for the cross-lagged
#         effect of variable 1 on variable 2) and _02_required_n.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(powRICLPM)
  library(future)
  library(dplyr)
  library(readr)
})

OUT <- "outputs"
plan(multisession, workers = max(1, parallel::detectCores() - 2))

run_condition <- function(cross, icc, rel) {
  Phi <- matrix(c(0.3, cross,
                  cross, 0.3), ncol = 2, byrow = TRUE)
  res <- powRICLPM(
    target_power = 0.8, search_lower = 250, search_upper = 5000, search_step = 250,
    time_points = c(3, 4, 5, 6), ICC = icc, RI_cor = 0.6, Phi = Phi, within_cor = 0.2,
    reliability = rel, reps = 1000, seed = 42, constraints = "lagged"
  )
  summary(res, parameter = "wB2~wA1") %>%
    as_tibble(.name_repair = "universal") %>%
    transmute(sample_size = Sample.size, time_points = Time.points, ICC = ICC, reliability = Reliability,
              cross_lagged = cross, power = Power, not_converged = Not.converged, inadmissible = Inadmissible)
}

conditions <- expand.grid(cross = c(0.10, 0.15), icc = c(0.5, 0.7), rel = c(1, 0.7))
power_tbl <- bind_rows(Map(run_condition, conditions$cross, conditions$icc, conditions$rel))
write_csv(power_tbl, file.path(OUT, "g9_19_01_riclpm_power.csv"))
print(power_tbl, n = Inf)

required <- power_tbl %>%
  filter(power >= 0.8) %>%
  group_by(cross_lagged, ICC, reliability, time_points) %>%
  summarise(min_N_for_80pct_power = min(sample_size), .groups = "drop")
write_csv(required, file.path(OUT, "g9_19_02_required_n.csv"))
print(required, n = Inf)
plan(sequential)
