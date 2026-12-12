# ==============================================================================
# g9_09_sas_psychometrics.R
# Starkstein Apathy Scale: reliability and factor structure
# ==============================================================================
#
# In NESDO baseline and NESDA Wave E:
#   01 Cronbach's alpha and McDonald's omega-total (psych::omega, 3 group
#      factors) for the 14 SAS items
#   02 SAS-only CFAs (robust ML, FIML, std.lv = TRUE):
#      - 3-factor model of the EFA apathy factors
#        F6 = AS09-AS14, F8 = AS01, AS02, AS06, F9 = AS04, AS05, AS07
#        (AS03 had no loading >= 0.30 and AS08 loaded on the fatigue factor)
#      - 1-factor model of all 14 items, for comparison
#
# Outputs: outputs/g9_09_<NN>_<description>.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lavaan)
  library(psych)
})

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_09_%02d_%s.csv", n, name))

clean <- function(x) ifelse(!is.na(x) & x < 0, NA_real_, x)

read_sas <- function(path, prefix) {
  if (!file.exists(path)) stop("data file not found: ", path)
  df <- read_csv(path, show_col_types = FALSE, guess_max = 5000)
  cols <- sprintf("%s%02d", prefix, 1:14)
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0) stop("missing SAS items: ", paste(missing_cols, collapse = ", "))
  out <- df[, cols]
  names(out) <- sprintf("AS%02d", 1:14)
  out <- mutate(out, across(everything(), ~ clean(as.numeric(.x))))
  out[rowSums(!is.na(out)) > 0, ]
}

samples <- list(
  NESDO_baseline = read_sas("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", "AAss"),
  NESDA_waveE    = read_sas("../data_cleaned/nesda/b1_05_wave_E_6year.csv", "eass")
)

MODELS <- list(
  three_factor = "F6 =~ AS09 + AS10 + AS11 + AS12 + AS13 + AS14
                  F8 =~ AS01 + AS02 + AS06
                  F9 =~ AS04 + AS05 + AS07",
  one_factor   = paste("Apathy =~", paste(sprintf("AS%02d", 1:14), collapse = " + "))
)
FIT_MLR <- c("chisq.scaled", "df.scaled", "cfi.robust", "tli.robust", "rmsea.robust",
             "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr")

reliability <- list(); cfa_fit <- list()
for (s in names(samples)) {
  d <- samples[[s]]
  complete <- d[complete.cases(d), ]
  a <- psych::alpha(complete, check.keys = FALSE, warnings = FALSE)
  om <- psych::omega(complete, nfactors = 3, plot = FALSE)
  reliability[[s]] <- tibble(sample = s, n_complete = nrow(complete),
                             alpha = a$total$raw_alpha, omega_total = om$omega.tot,
                             omega_hierarchical = om$omega_h)

  for (m in names(MODELS)) {
    fit <- cfa(MODELS[[m]], data = d, missing = "fiml", std.lv = TRUE, estimator = "MLR")
    fm <- fitMeasures(fit, FIT_MLR)
    names(fm) <- c("chisq", "df", "cfi", "tli", "rmsea", "rmsea_ci_lo", "rmsea_ci_hi", "srmr")
    cfa_fit[[paste(s, m)]] <- as_tibble(as.list(fm)) %>%
      mutate(sample = s, model = m, nobs = lavInspect(fit, "nobs"), .before = 1)
  }
}

reliability_table <- bind_rows(reliability)
fit_table <- bind_rows(cfa_fit)
write_csv(reliability_table, out_file(1, "reliability"))
write_csv(fit_table, out_file(2, "sas_cfa_fit"))

print(reliability_table %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
print(fit_table %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
