# ==============================================================================
# g9_17_clpm_sas12.R
# Sensitivity: CLPMs with a 12-item SAS score
# ==============================================================================
#
# The 14-item SAS total includes item 8 (energy; loads on the fatigue factor F4)
# and item 3 (no loading >= 0.30; negative loading on a single factor). The
# apathy -> depressed mood path could therefore partly carry fatigue variance.
# Here apathy is the mean of the 12 items forming the three SAS apathy factors
# (F6: items 9-14; F8: 1, 2, 6; F9: 4, 5, 7), excluding items 3 and 8.
#
# Same models as g9_16 (all 510 NESDO participants, within-wave
# z-scores, ML, FIML, auxiliary variables age, MMSE, IDS-SR and BAI totals).
#
# Outputs: outputs/g9_17_<NN>_<description>.csv
#   04_stability_paths: autoregressive (stability) paths, for Supplementary Table S11 Part D
# ==============================================================================

source("g9_00_data.R")
suppressPackageStartupMessages(library(lavaan))

OUT <- "outputs"
out_file <- function(n, name) file.path(OUT, sprintf("g9_17_%02d_%s.csv", n, name))

SAS12 <- sprintf("AAss%02d", c(1, 2, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14))
WAVE_FILES <- c(t1 = "b1_01_wave_A_baseline.csv", t2 = "b1_02_wave_M_2year.csv", t3 = "b1_03_wave_E_6year.csv")
WAVE_PREFIX <- c(t1 = "a", t2 = "m", t3 = "e")
MIN_VALID <- 9  # at least 9 of the 12 items answered

sas12_scores <- function() {
  scores <- imap(WAVE_FILES, function(file, t) {
    df <- read_wave(file)
    cols <- if (t == "t1") SAS12 else tolower(sub("^A", WAVE_PREFIX[[t]], SAS12))
    missing_cols <- setdiff(cols, names(df))
    if (length(missing_cols)) stop("missing SAS columns at ", t, ": ", paste(missing_cols, collapse = ", "))
    items <- df %>% select(all_of(cols)) %>% mutate(across(everything(), clean_var))
    n_valid <- rowSums(!is.na(items))
    tibble(pident = df$pident, !!paste0("sas12_", t) := ifelse(n_valid >= MIN_VALID, rowMeans(items, na.rm = TRUE), NA_real_))
  })
  reduce(scores, left_join, by = "pident", .init = read_wave(WAVE_FILES[["t1"]]) %>% select(pident))
}

wide <- build_nesdo_wide() %>% left_join(sas12_scores(), by = "pident")
stopifnot(nrow(wide) == 510)

agreement <- tibble(
  wave = c("t1", "t2", "t3"),
  n = map_int(wave, ~ sum(complete.cases(wide[[paste0("sas12_", .x)]], wide[[paste0("apathy_", .x)]]))),
  r_sas12_sas14 = map_dbl(wave, ~ cor(wide[[paste0("sas12_", .x)]], wide[[paste0("apathy_", .x)]], use = "complete.obs"))
)

# within-wave z-scores for all CLPM variables, including the 12-item score
data_z <- scale_clpm(wide, "within_wave") %>%
  mutate(across(starts_with("sas12_"), ~ as.numeric(scale(.x))),
         aux_age = as.numeric(scale(age)), aux_mmse = as.numeric(scale(mmse)),
         aux_ids = as.numeric(scale(ids_total)), aux_bai = as.numeric(scale(bai_total)))
AUX <- c("aux_age", "aux_mmse", "aux_ids", "aux_bai")

clpm_syntax <- function(ap, x) {
  model_vars <- c(paste0(ap, c("_t1", "_t2", "_t3")), paste0(x, c("_t1", "_t2", "_t3")))
  paste(c(
    sprintf("%s_t2 ~ a1*%s_t1 + c1*%s_t1", ap, ap, x),
    sprintf("%s_t2 ~ b1*%s_t1 + d1*%s_t1", x, x, ap),
    sprintf("%s_t3 ~ a2*%s_t2 + c2*%s_t2", ap, ap, x),
    sprintf("%s_t3 ~ b2*%s_t2 + d2*%s_t2", x, x, ap),
    sprintf("%s_t%d ~~ %s_t%d", ap, 1:3, x, 1:3),
    sprintf("%s ~~ %s", rep(AUX, each = 6), rep(model_vars, times = length(AUX))),
    combn(AUX, 2, function(p) sprintf("%s ~~ %s", p[1], p[2])),
    sprintf("%s ~~ %s", AUX, AUX)
  ), collapse = "\n")
}

PATH_LABELS <- c(c = "X -> apathy", d = "apathy -> X")
STAB_LABELS <- c(a = "apathy stability", b = "X stability")
outcomes <- c(anhedonia = "anhedonia", depressed_mood = "sadness", anxiety = "anxiety")
apathy_measures <- c("SAS 14-item total" = "apathy", "SAS 12-item (apathy factors)" = "sas12")

paths <- list(); tests <- list(); stab <- list()
for (am in names(apathy_measures)) {
  for (nm in names(outcomes)) {
    fit <- sem(clpm_syntax(apathy_measures[[am]], outcomes[[nm]]), data = data_z,
               missing = "fiml", estimator = "ML", fixed.x = FALSE)
    if (!lavInspect(fit, "converged")) stop("model did not converge: ", am, " ", nm)
    labelled <- parameterEstimates(fit) %>% filter(label %in% c("c1", "c2", "d1", "d2")) %>% select(lhs, op, rhs, label)
    paths[[paste(am, nm)]] <- standardizedSolution(fit, type = "std.all", ci = TRUE) %>%
      select(-any_of("label")) %>%
      inner_join(labelled, by = c("lhs", "op", "rhs")) %>%
      transmute(apathy_measure = am, model = nm, path = PATH_LABELS[substr(label, 1, 1)],
                interval = if_else(grepl("1$", label), "baseline to 2 years", "2 to 6 years"),
                beta = est.std, ci_lo = ci.lower, ci_hi = ci.upper, p = pvalue)
    stab_lab <- parameterEstimates(fit) %>% filter(label %in% c("a1", "a2", "b1", "b2")) %>% select(lhs, op, rhs, label)
    stab[[paste(am, nm)]] <- standardizedSolution(fit, type = "std.all", ci = TRUE) %>%
      select(-any_of("label")) %>%
      inner_join(stab_lab, by = c("lhs", "op", "rhs")) %>%
      transmute(apathy_measure = am, model = nm, path = STAB_LABELS[substr(label, 1, 1)],
                interval = if_else(grepl("1$", label), "baseline to 2 years", "2 to 6 years"),
                beta = est.std, ci_lo = ci.lower, ci_hi = ci.upper, p = pvalue)
    for (k in 1:2) {
      w <- lavTestWald(fit, constraints = sprintf("c%d == d%d", k, k))
      tests[[paste(am, nm, k)]] <- tibble(apathy_measure = am, model = nm,
                                          interval = if (k == 1) "baseline to 2 years" else "2 to 6 years",
                                          wald_stat = w$stat, p_equal = w$p.value)
    }
  }
}

cross <- bind_rows(paths) %>%
  group_by(apathy_measure) %>%
  mutate(p_fdr = p.adjust(p, "BH"), bonferroni_sig = p < 0.05 / 12) %>%
  ungroup()

write_csv(agreement, out_file(1, "sas12_sas14_agreement"))
write_csv(cross, out_file(2, "cross_lagged_sas12_vs_sas14"))
write_csv(bind_rows(tests), out_file(3, "equality_tests"))
write_csv(bind_rows(stab), out_file(4, "stability_paths"))

cat("\nAgreement between the 12-item score and the 14-item total\n"); print(agreement)
cat("\nCross-lagged paths (N = 510, auxiliary variables)\n")
print(cross %>% select(apathy_measure, model, path, interval, beta, ci_lo, ci_hi, bonferroni_sig) %>%
        pivot_wider(names_from = apathy_measure, values_from = c(beta, ci_lo, ci_hi, bonferroni_sig)) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf, n = Inf)
cat("\nEquality tests\n"); print(bind_rows(tests) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
