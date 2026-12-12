# ==============================================================================
# g9_16_clpm_auxiliary.R
# Bivariate CLPMs on all 510 NESDO participants with auxiliary variables
# ==============================================================================
#
# Same models, data and scaling as g9_03_clpm_all510.R (within-wave
# z-scores, ML, FIML, N = 510), plus the variables that predicted non-completion
# (g9_01: age, MMSE, baseline IDS-SR and BAI totals) as AUXILIARY
# variables using the saturated-correlates approach (Graham, 2003):
#   - each auxiliary variable correlates with every exogenous variable (T1),
#     with the residual of every endogenous variable (T2, T3) and with the other
#     auxiliaries;
#   - auxiliaries have no structural paths, so the substantive model and its
#     degrees of freedom are unchanged; they only inform the handling of the
#     missing waves under FIML (missing at random given these variables).
#
# Outputs: outputs/g9_16_<NN>_<description>.csv
# ==============================================================================

source("g9_00_data.R")
suppressPackageStartupMessages(library(lavaan))

OUT <- "outputs"
out_file <- function(n, name) file.path(OUT, sprintf("g9_16_%02d_%s.csv", n, name))

AUX <- c("aux_age", "aux_mmse", "aux_ids", "aux_bai")

data_aux <- scale_clpm(build_nesdo_wide(), "within_wave") %>%
  mutate(aux_age  = as.numeric(scale(age)),
         aux_mmse = as.numeric(scale(mmse)),
         aux_ids  = as.numeric(scale(ids_total)),
         aux_bai  = as.numeric(scale(bai_total)))
stopifnot(nrow(data_aux) == 510)

clpm_core <- function(x) {
  c(sprintf("apathy_t2 ~ a1*apathy_t1 + c1*%s_t1", x),
    sprintf("%s_t2 ~ b1*%s_t1 + d1*apathy_t1", x, x),
    sprintf("apathy_t3 ~ a2*apathy_t2 + c2*%s_t2", x),
    sprintf("%s_t3 ~ b2*%s_t2 + d2*apathy_t2", x, x),
    sprintf("apathy_t1 ~~ %s_t1", x),
    sprintf("apathy_t2 ~~ %s_t2", x),
    sprintf("apathy_t3 ~~ %s_t3", x))
}

saturated_correlates <- function(x) {
  model_vars <- c("apathy_t1", "apathy_t2", "apathy_t3", paste0(x, c("_t1", "_t2", "_t3")))
  c(sprintf("%s ~~ %s", rep(AUX, each = length(model_vars)), rep(model_vars, times = length(AUX))),
    combn(AUX, 2, function(p) sprintf("%s ~~ %s", p[1], p[2])),
    sprintf("%s ~~ %s", AUX, AUX))
}

fit_clpm <- function(x, auxiliary) {
  syntax <- paste(c(clpm_core(x), if (auxiliary) saturated_correlates(x)), collapse = "\n")
  sem(syntax, data = data_aux, missing = "fiml", estimator = "ML", fixed.x = FALSE)
}

PATH_LABELS <- c(a = "apathy stability", b = "X stability", c = "X -> apathy", d = "apathy -> X")
outcomes <- c(anhedonia = "anhedonia", depressed_mood = "sadness", anxiety = "anxiety")

paths <- list(); fits <- list(); tests <- list()
for (nm in names(outcomes)) {
  for (aux in c(FALSE, TRUE)) {
    spec <- if (aux) "with auxiliary variables" else "without auxiliary variables"
    fit <- fit_clpm(outcomes[[nm]], aux)
    if (!lavInspect(fit, "converged")) stop("model did not converge: ", nm, " ", spec)

    labelled <- parameterEstimates(fit) %>% filter(label != "") %>% select(lhs, op, rhs, label)
    paths[[paste(nm, spec)]] <- standardizedSolution(fit, type = "std.all", ci = TRUE) %>%
      select(-any_of("label")) %>%
      inner_join(labelled, by = c("lhs", "op", "rhs")) %>%
      transmute(model = nm, spec, label, path = PATH_LABELS[substr(label, 1, 1)],
                interval = if_else(grepl("1$", label), "baseline to 2 years", "2 to 6 years"),
                beta = est.std, ci_lo = ci.lower, ci_hi = ci.upper, p = pvalue)

    fits[[paste(nm, spec)]] <- as_tibble(as.list(fitMeasures(fit, c("chisq", "df", "cfi", "tli", "rmsea", "srmr")))) %>%
      mutate(model = nm, spec = spec, nobs = lavInspect(fit, "nobs"), .before = 1)

    for (k in 1:2) {
      w <- lavTestWald(fit, constraints = sprintf("c%d == d%d", k, k))
      tests[[paste(nm, spec, k)]] <- tibble(model = nm, spec = spec,
                                            interval = if (k == 1) "baseline to 2 years" else "2 to 6 years",
                                            wald_stat = w$stat, p_equal = w$p.value)
    }
  }
}

path_table <- bind_rows(paths)
cross <- path_table %>%
  filter(path %in% c("X -> apathy", "apathy -> X")) %>%
  group_by(spec) %>%
  mutate(p_fdr = p.adjust(p, "BH"), bonferroni_sig = p < 0.05 / 12) %>%
  ungroup()

comparison <- cross %>%
  select(model, path, interval, spec, beta, ci_lo, ci_hi, p, bonferroni_sig) %>%
  pivot_wider(names_from = spec, values_from = c(beta, ci_lo, ci_hi, p, bonferroni_sig)) %>%
  mutate(beta_change = `beta_with auxiliary variables` - `beta_without auxiliary variables`)

write_csv(path_table, out_file(1, "all_paths"))
write_csv(cross, out_file(2, "cross_lagged"))
write_csv(comparison, out_file(3, "comparison_with_without_auxiliary"))
write_csv(bind_rows(fits), out_file(4, "model_fit"))
write_csv(bind_rows(tests), out_file(5, "equality_tests"))

cat("\nCross-lagged paths without vs with auxiliary variables (N = 510)\n")
print(comparison %>% select(model, path, interval, starts_with("beta"), starts_with("bonferroni")) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf, n = Inf)
cat("\nLargest absolute change in beta:", round(max(abs(comparison$beta_change)), 3), "\n")
cat("\nEquality tests\n")
print(bind_rows(tests) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
