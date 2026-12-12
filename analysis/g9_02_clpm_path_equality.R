# ==============================================================================
# g9_02_clpm_path_equality.R
# Are the opposing cross-lagged paths different?
# ==============================================================================
#
# Refits the three bivariate CLPMs exactly as in g4_clpm_main_fig5_stab3_stab4.R
# (N = 292 completers, within-wave z-scores, ML with FIML), then tests, for each
# model and interval, whether apathy -> X equals X -> apathy:
#   - chi-square difference test (unconstrained vs equality-constrained model)
#   - Wald test of the equality constraint
# Also reports every path with SE and 95% CI, the autoregressive (stability)
# paths, and model fit.
#
# Outputs: outputs/g9_02_<NN>_<description>.csv
# ==============================================================================

source("g9_00_data.R")
suppressPackageStartupMessages(library(lavaan))

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_02_%02d_%s.csv", n, name))

sem_data <- build_nesdo_wide() %>%
  filter(completer) %>%
  scale_clpm("within_wave")
stopifnot(nrow(sem_data) == 292)

# Same parameter labels as g4: a = apathy stability, b = X stability,
# c = X -> apathy, d = apathy -> X; 1 = baseline -> 2 y, 2 = 2 y -> 6 y
clpm_syntax <- function(x, constraint = NULL) {
  paste(
    sprintf("apathy_t2 ~ a1*apathy_t1 + c1*%s_t1", x),
    sprintf("%s_t2 ~ b1*%s_t1 + d1*apathy_t1", x, x),
    sprintf("apathy_t3 ~ a2*apathy_t2 + c2*%s_t2", x),
    sprintf("%s_t3 ~ b2*%s_t2 + d2*apathy_t2", x, x),
    sprintf("apathy_t1 ~~ %s_t1", x),
    sprintf("apathy_t2 ~~ %s_t2", x),
    sprintf("apathy_t3 ~~ %s_t3", x),
    if (!is.null(constraint)) constraint,
    sep = "\n"
  )
}

fit_clpm <- function(x, constraint = NULL) {
  sem(clpm_syntax(x, constraint), data = sem_data, missing = "fiml", estimator = "ML")
}

PATH_LABELS <- c(a1 = "apathy stability", b1 = "X stability", c1 = "X -> apathy", d1 = "apathy -> X",
                 a2 = "apathy stability", b2 = "X stability", c2 = "X -> apathy", d2 = "apathy -> X")

outcomes <- c(anhedonia = "anhedonia", depressed_mood = "sadness", anxiety = "anxiety")

paths <- list(); tests <- list(); fits <- list()
for (nm in names(outcomes)) {
  x <- outcomes[[nm]]
  fit <- fit_clpm(x)

  paths[[nm]] <- parameterEstimates(fit, standardized = TRUE, ci = TRUE) %>%
    filter(label %in% names(PATH_LABELS)) %>%
    transmute(model = nm, label,
              path = PATH_LABELS[label],
              interval = if_else(grepl("1$", label), "baseline to 2 years", "2 to 6 years"),
              beta = std.all, est, se, ci_lo = ci.lower, ci_hi = ci.upper, p = pvalue)

  fits[[nm]] <- as_tibble(as.list(fitMeasures(fit, c("npar", "chisq", "df", "pvalue", "cfi", "tli", "rmsea", "srmr")))) %>%
    mutate(model = nm, nobs = lavInspect(fit, "nobs"), .before = 1)

  for (k in 1:2) {
    constraint <- sprintf("c%d == d%d", k, k)
    fit_eq <- fit_clpm(x, constraint)
    lrt <- lavTestLRT(fit, fit_eq)
    wald <- lavTestWald(fit, constraints = constraint)
    tests[[paste(nm, k)]] <- tibble(
      model = nm,
      interval = if (k == 1) "baseline to 2 years" else "2 to 6 years",
      apathy_to_x = coef(fit)[[sprintf("d%d", k)]],
      x_to_apathy = coef(fit)[[sprintf("c%d", k)]],
      delta_chisq = lrt$`Chisq diff`[2], delta_df = lrt$`Df diff`[2], p_lrt = lrt$`Pr(>Chisq)`[2],
      wald_stat = wald$stat, p_wald = wald$p.value
    )
  }
}

path_table <- bind_rows(paths)
test_table <- bind_rows(tests)
fit_table <- bind_rows(fits)

write_csv(path_table, out_file(1, "paths_with_ci"))
write_csv(test_table, out_file(2, "equality_tests"))
write_csv(fit_table, out_file(3, "model_fit"))

cat("\nEquality tests (apathy -> X vs X -> apathy)\n")
print(test_table %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
cat("\nStability (autoregressive) paths\n")
print(path_table %>% filter(grepl("stability", path)) %>%
        select(model, path, interval, beta, ci_lo, ci_hi) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("\nModel fit\n")
print(fit_table %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
