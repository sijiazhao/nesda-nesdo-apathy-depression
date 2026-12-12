# ==============================================================================
# g9_03_clpm_all510.R
# Bivariate CLPMs on all 510 NESDO participants with FIML
# ==============================================================================
#
# The original CLPMs (g4_clpm_main_fig5_stab3_stab4.R) used FIML but only on
# the 292 participants present at all three waves (inner_join). Here everyone
# with baseline data is kept (N = 510), so the 109 who missed the 2-year wave
# and the 7 who missed the 6-year wave contribute the data they have.
#
# Same model and scaling as the original (within-wave z-scores, ML), so the
# only change is the sample. Scaling moments are computed on all available
# cases at each wave.
#
# Outputs: outputs/g9_03_<NN>_<description>.csv
# ==============================================================================

source("g9_00_data.R")
suppressPackageStartupMessages(library(lavaan))

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_03_%02d_%s.csv", n, name))

wide <- build_nesdo_wide()
samples <- list(
  completers_292 = scale_clpm(filter(wide, completer), "within_wave"),
  all_510        = scale_clpm(wide, "within_wave")
)
stopifnot(nrow(samples$completers_292) == 292, nrow(samples$all_510) == 510)

clpm_syntax <- function(x) {
  paste(
    sprintf("apathy_t2 ~ a1*apathy_t1 + c1*%s_t1", x),
    sprintf("%s_t2 ~ b1*%s_t1 + d1*apathy_t1", x, x),
    sprintf("apathy_t3 ~ a2*apathy_t2 + c2*%s_t2", x),
    sprintf("%s_t3 ~ b2*%s_t2 + d2*apathy_t2", x, x),
    sprintf("apathy_t1 ~~ %s_t1", x),
    sprintf("apathy_t2 ~~ %s_t2", x),
    sprintf("apathy_t3 ~~ %s_t3", x),
    sep = "\n"
  )
}

PATH_LABELS <- c(a = "apathy stability", b = "X stability", c = "X -> apathy", d = "apathy -> X")
outcomes <- c(anhedonia = "anhedonia", depressed_mood = "sadness", anxiety = "anxiety")

paths <- list(); fits <- list(); tests <- list()
for (s in names(samples)) {
  for (nm in names(outcomes)) {
    x <- outcomes[[nm]]
    fit <- sem(clpm_syntax(x), data = samples[[s]], missing = "fiml", estimator = "ML")

    # CIs on the standardised (std.all) scale
    labelled <- parameterEstimates(fit) %>% filter(label != "") %>% select(lhs, op, rhs, label)
    paths[[paste(s, nm)]] <- standardizedSolution(fit, type = "std.all", ci = TRUE) %>%
      select(-any_of("label")) %>%
      inner_join(labelled, by = c("lhs", "op", "rhs")) %>%
      transmute(sample = s, model = nm, label,
                path = PATH_LABELS[substr(label, 1, 1)],
                interval = if_else(grepl("1$", label), "baseline to 2 years", "2 to 6 years"),
                beta = est.std, se, ci_lo = ci.lower, ci_hi = ci.upper, p = pvalue)

    fits[[paste(s, nm)]] <- as_tibble(as.list(fitMeasures(fit, c("chisq", "df", "cfi", "tli", "rmsea", "srmr")))) %>%
      mutate(sample = s, model = nm, nobs = lavInspect(fit, "nobs"), .before = 1)

    for (k in 1:2) {
      w <- lavTestWald(fit, constraints = sprintf("c%d == d%d", k, k))
      tests[[paste(s, nm, k)]] <- tibble(
        sample = s, model = nm,
        interval = if (k == 1) "baseline to 2 years" else "2 to 6 years",
        wald_stat = w$stat, p_equal = w$p.value
      )
    }
  }
}

path_table <- bind_rows(paths)
cross_lagged <- path_table %>% filter(path %in% c("X -> apathy", "apathy -> X"))
n_paths <- nrow(cross_lagged) / length(samples)          # 12 per sample, as in the original Bonferroni family
cross_lagged <- cross_lagged %>%
  group_by(sample) %>%
  mutate(p_fdr = p.adjust(p, "BH"), bonferroni_sig = p < 0.05 / n_paths) %>%
  ungroup()

write_csv(path_table, out_file(1, "all_paths"))
write_csv(cross_lagged, out_file(2, "cross_lagged_comparison"))
write_csv(bind_rows(fits), out_file(3, "model_fit"))
write_csv(bind_rows(tests), out_file(4, "equality_tests"))

cat("\nCross-lagged paths: 292 completers vs all 510\n")
cross_lagged %>%
  select(sample, model, path, interval, beta, ci_lo, ci_hi, p, p_fdr, bonferroni_sig) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  pivot_wider(id_cols = c(model, path, interval), names_from = sample,
              values_from = c(beta, ci_lo, ci_hi, p_fdr, bonferroni_sig)) %>%
  print(width = Inf, n = Inf)
cat("\nEquality tests\n")
print(bind_rows(tests) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
cat("\nFit\n")
print(bind_rows(fits) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
