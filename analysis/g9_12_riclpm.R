# ==============================================================================
# g9_12_riclpm.R
# Random-intercept cross-lagged panel models (model fit)
# ==============================================================================
#
# Hamaker, Kuiper & Grasman (2015). Each observed score is split into a stable
# between-person part (random intercept, loadings fixed to 1) and a
# within-person part; autoregressive and cross-lagged paths are estimated
# between the within-person parts, so they describe how a person's deviation
# from their own usual level predicts their later deviations.
#
# Bivariate models: apathy (SAS total) with anhedonia, depressed mood, anxiety.
# N = 510 (all NESDO baseline participants), FIML, robust ML (MLR).
# Scaling: every wave z-scored on the BASELINE mean/SD (scale_clpm "baseline"),
# so wave means stay free; observed intercepts are estimated per wave.
# Lagged paths are unconstrained per interval (baseline->2 y, 2->6 y).
#
# The conventional CLPM is the same model with the random-intercept
# (co)variances fixed to zero; it is fitted on the same data for a fit
# comparison (scaled chi-square difference; the null value is on the boundary
# of the parameter space, so the test is conservative).
#
# If an unconstrained RI-CLPM is improper (negative variances) or does not
# converge, a version with lagged paths constrained equal across intervals is
# fitted as a sensitivity analysis (caveat: the intervals are 2 and 4 years).
#
# Outputs: outputs/g9_12_<NN>_<description>.csv
# ==============================================================================

source("g9_00_data.R")
suppressPackageStartupMessages(library(lavaan))

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_12_%02d_%s.csv", n, name))

data_ri <- scale_clpm(build_nesdo_wide(), "baseline")
stopifnot(nrow(data_ri) == 510)

#' @param x outcome stem (anhedonia, sadness, anxiety); apathy is the other variable
#' @param random_intercepts FALSE gives the conventional CLPM on the same data
#' @param equal_lags constrain lagged paths equal across the two intervals
riclpm_syntax <- function(x, random_intercepts = TRUE, equal_lags = FALSE) {
  lab <- function(p, k) if (equal_lags) p else paste0(p, k)
  ri_var <- if (random_intercepts) "" else "0*"
  paste(
    # between-person: random intercepts
    sprintf("RI_ap =~ 1*apathy_t1 + 1*apathy_t2 + 1*apathy_t3"),
    sprintf("RI_x  =~ 1*%s_t1 + 1*%s_t2 + 1*%s_t3", x, x, x),
    sprintf("RI_ap ~~ %sRI_ap", ri_var),
    sprintf("RI_x ~~ %sRI_x", ri_var),
    sprintf("RI_ap ~~ %sRI_x", ri_var),
    # within-person components
    "w_ap1 =~ 1*apathy_t1", "w_ap2 =~ 1*apathy_t2", "w_ap3 =~ 1*apathy_t3",
    sprintf("w_x1 =~ 1*%s_t1", x), sprintf("w_x2 =~ 1*%s_t2", x), sprintf("w_x3 =~ 1*%s_t3", x),
    # observed residual variances fixed to zero; intercepts free per wave
    "apathy_t1 ~~ 0*apathy_t1", "apathy_t2 ~~ 0*apathy_t2", "apathy_t3 ~~ 0*apathy_t3",
    sprintf("%s_t1 ~~ 0*%s_t1", x, x), sprintf("%s_t2 ~~ 0*%s_t2", x, x), sprintf("%s_t3 ~~ 0*%s_t3", x, x),
    "apathy_t1 ~ 1", "apathy_t2 ~ 1", "apathy_t3 ~ 1",
    sprintf("%s_t1 ~ 1", x), sprintf("%s_t2 ~ 1", x), sprintf("%s_t3 ~ 1", x),
    # lagged paths: a = apathy stability, b = X stability, c = X -> apathy, d = apathy -> X
    sprintf("w_ap2 ~ %s*w_ap1 + %s*w_x1", lab("a", 1), lab("c", 1)),
    sprintf("w_x2 ~ %s*w_x1 + %s*w_ap1", lab("b", 1), lab("d", 1)),
    sprintf("w_ap3 ~ %s*w_ap2 + %s*w_x2", lab("a", 2), lab("c", 2)),
    sprintf("w_x3 ~ %s*w_x2 + %s*w_ap2", lab("b", 2), lab("d", 2)),
    # within-person (residual) variances and covariances
    "w_ap1 ~~ w_ap1", "w_x1 ~~ w_x1", "w_ap1 ~~ w_x1",
    "w_ap2 ~~ w_ap2", "w_x2 ~~ w_x2", "w_ap2 ~~ w_x2",
    "w_ap3 ~~ w_ap3", "w_x3 ~~ w_x3", "w_ap3 ~~ w_x3",
    # random intercepts uncorrelated with the first within-person components
    "RI_ap ~~ 0*w_ap1", "RI_ap ~~ 0*w_x1", "RI_x ~~ 0*w_ap1", "RI_x ~~ 0*w_x1",
    sep = "\n"
  )
}

fit_model <- function(x, random_intercepts = TRUE, equal_lags = FALSE) {
  lavaan(riclpm_syntax(x, random_intercepts, equal_lags), data = data_ri,
         estimator = "MLR", missing = "fiml", meanstructure = TRUE)
}

proper <- function(fit) {
  ok <- lavInspect(fit, "converged")
  if (!ok) return(FALSE)
  isTRUE(suppressWarnings(lavInspect(fit, "post.check")))
}

FIT_IDX <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.robust", "tli.robust", "rmsea.robust", "srmr")
fit_row <- function(fit, model, spec) {
  fm <- fitMeasures(fit, FIT_IDX)
  tibble(model = model, spec = spec, nobs = lavInspect(fit, "nobs"),
         converged = lavInspect(fit, "converged"), admissible = proper(fit),
         chisq = fm[["chisq.scaled"]], df = fm[["df.scaled"]], p = fm[["pvalue.scaled"]],
         cfi = fm[["cfi.robust"]], tli = fm[["tli.robust"]], rmsea = fm[["rmsea.robust"]], srmr = fm[["srmr"]])
}

PATH_NAMES <- c(a = "apathy stability", b = "X stability", c = "X -> apathy", d = "apathy -> X")

paths_of <- function(fit, model, spec) {
  labelled <- parameterEstimates(fit) %>% filter(label %in% c(outer(names(PATH_NAMES), c("", "1", "2"), paste0))) %>%
    select(lhs, op, rhs, label, est_unstd = est, p_unstd = pvalue)
  standardizedSolution(fit, type = "std.all", ci = TRUE) %>%
    select(-any_of("label")) %>%
    inner_join(labelled, by = c("lhs", "op", "rhs")) %>%
    transmute(model = model, spec = spec, label,
              path = PATH_NAMES[substr(label, 1, 1)],
              interval = case_when(grepl("_t2$|w_ap2|w_x2", lhs) ~ "baseline to 2 years", TRUE ~ "2 to 6 years"),
              est_unstd, p_unstd, beta = est.std, se, ci_lo = ci.lower, ci_hi = ci.upper, p = pvalue) %>%
    as_tibble()
}

ri_correlation <- function(fit, model, spec) {
  standardizedSolution(fit, ci = TRUE) %>%
    filter(lhs == "RI_ap", op == "~~", rhs == "RI_x") %>%
    transmute(model = model, spec = spec, ri_correlation = est.std, ci_lo = ci.lower, ci_hi = ci.upper, p = pvalue) %>%
    as_tibble()
}

variance_check <- function(fit, model, spec) {
  parameterEstimates(fit) %>%
    filter(op == "~~", lhs == rhs, !grepl("_t[123]$", lhs)) %>%
    transmute(model = model, spec = spec, parameter = lhs, variance = est, se, p = pvalue) %>%
    as_tibble()
}

outcomes <- c(anhedonia = "anhedonia", depressed_mood = "sadness", anxiety = "anxiety")
fits <- list(); paths <- list(); ri <- list(); tests <- list(); comps <- list(); vars <- list()

for (nm in names(outcomes)) {
  x <- outcomes[[nm]]
  cat("\n==", nm, "==\n")
  ri_fit <- fit_model(x, random_intercepts = TRUE)
  clpm_fit <- fit_model(x, random_intercepts = FALSE)
  spec <- "RI-CLPM, lags free per interval"
  if (!proper(ri_fit)) {
    cat("  unconstrained RI-CLPM not admissible; fitting equal-lag version\n")
  }
  fits[[paste(nm, "ri")]] <- fit_row(ri_fit, nm, spec)
  fits[[paste(nm, "clpm")]] <- fit_row(clpm_fit, nm, "CLPM (RI fixed to 0), same data")
  paths[[paste(nm, "ri")]] <- paths_of(ri_fit, nm, spec)
  ri[[nm]] <- ri_correlation(ri_fit, nm, spec)
  vars[[nm]] <- variance_check(ri_fit, nm, spec)

  for (k in 1:2) {
    w <- lavTestWald(ri_fit, constraints = sprintf("c%d == d%d", k, k))
    tests[[paste(nm, k)]] <- tibble(model = nm, spec = spec,
                                    interval = if (k == 1) "baseline to 2 years" else "2 to 6 years",
                                    wald_stat = w$stat, df = w$df, p_equal = w$p.value)
  }

  lrt <- lavTestLRT(ri_fit, clpm_fit)
  comps[[nm]] <- tibble(model = nm, comparison = "CLPM vs RI-CLPM",
                        delta_chisq_scaled = lrt$`Chisq diff`[2], delta_df = lrt$`Df diff`[2],
                        p = lrt$`Pr(>Chisq)`[2])

  # sensitivity: equal lagged paths across intervals
  eq_fit <- fit_model(x, random_intercepts = TRUE, equal_lags = TRUE)
  eq_spec <- "RI-CLPM, lags equal across intervals"
  fits[[paste(nm, "ri_eq")]] <- fit_row(eq_fit, nm, eq_spec)
  paths[[paste(nm, "ri_eq")]] <- paths_of(eq_fit, nm, eq_spec) %>% mutate(interval = "both (constrained equal)")
  w <- lavTestWald(eq_fit, constraints = "c == d")
  tests[[paste(nm, "eq")]] <- tibble(model = nm, spec = eq_spec, interval = "both (constrained equal)",
                                     wald_stat = w$stat, df = w$df, p_equal = w$p.value)
}

path_table <- bind_rows(paths)
cross <- path_table %>% filter(path %in% c("X -> apathy", "apathy -> X"))
# FDR over distinct parameters, using the test of the (unstandardised)
# parameter itself: in the equal-lag model each constrained path appears once
# per interval, with different standardised values but one parameter test.
cross <- distinct(cross)
fdr <- cross %>%
  distinct(spec, model, label, .keep_all = TRUE) %>%
  select(spec, model, label, p_unstd) %>%
  group_by(spec) %>%
  mutate(p_fdr = p.adjust(p_unstd, "BH"), n_tests = n()) %>%
  ungroup() %>%
  select(spec, model, label, p_fdr, n_tests)
cross <- cross %>% left_join(fdr, by = c("spec", "model", "label"))

write_csv(bind_rows(fits), out_file(1, "fit"))
write_csv(path_table, out_file(2, "within_person_paths"))
write_csv(cross, out_file(3, "cross_lagged_fdr"))
write_csv(bind_rows(ri), out_file(4, "random_intercept_correlations"))
write_csv(bind_rows(tests), out_file(5, "equality_tests"))
write_csv(bind_rows(comps), out_file(6, "clpm_vs_riclpm"))
write_csv(bind_rows(vars), out_file(7, "variances"))

round3 <- function(d) mutate(d, across(where(is.numeric), ~ round(.x, 3)))
cat("\nFit\n");                        print(round3(bind_rows(fits)), n = Inf, width = Inf)
cat("\nWithin-person paths\n");        print(round3(path_table %>% select(-est_unstd, -se)), n = Inf, width = Inf)
cat("\nCross-lagged with FDR\n");      print(round3(cross %>% select(model, spec, path, interval, beta, p, p_fdr)), n = Inf, width = Inf)
cat("\nRandom-intercept correlations\n"); print(round3(bind_rows(ri)), width = Inf)
cat("\nEquality tests\n");             print(round3(bind_rows(tests)), n = Inf, width = Inf)
cat("\nCLPM vs RI-CLPM\n");            print(round3(bind_rows(comps)), width = Inf)
cat("\nVariances (check for negative values)\n"); print(round3(bind_rows(vars)), n = Inf, width = Inf)
