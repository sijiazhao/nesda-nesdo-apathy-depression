# ==============================================================================
# g9_01_attrition.R
# Baseline apathy and attrition in NESDO 
# ==============================================================================
#
# Question: do participants with more apathy at baseline drop out of NESDO?
#
# Sample: all 510 NESDO baseline participants.
# Outcome: non-completion = not present at both the 2-year and 6-year waves
#          (completers, n = 292, are the original CLPM sample).
#
# Analyses
#   01  completers vs non-completers on baseline characteristics
#       (mean, SD, Cohen's d with 95% CI, Welch t-test; % and chi-square)
#   02  logistic regression of non-completion on baseline SAS (per SD),
#       nested adjustment sets M1-M4
#   03  robustness: SAS >= 14; missing the 6-year wave; missing the 2-year
#       wave; apathy factors F6/F8/F9; patients only
#   04  dose-response: non-completion by SAS category, and a natural-spline
#       vs linear likelihood-ratio test
#
# Outputs: outputs/g9_01_<NN>_<description>.csv
# ==============================================================================

source("g9_00_data.R")
suppressPackageStartupMessages(library(splines))

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_01_%02d_%s.csv", n, name))

wide <- build_nesdo_wide() %>%
  mutate(
    sas_z        = as.numeric(scale(apathy_t1)),
    sas_clinical = as.integer(apathy_t1 >= 14),
    age_z        = as.numeric(scale(age)),
    ids_z        = as.numeric(scale(ids_total)),
    bai_z        = as.numeric(scale(bai_total)),
    mmse_z       = as.numeric(scale(mmse)),
    f6_z         = as.numeric(scale(sas_f6)),
    f8_z         = as.numeric(scale(sas_f8)),
    f9_z         = as.numeric(scale(sas_f9)),
    missed_t2    = as.integer(!in_t2),
    missed_t3    = as.integer(!in_t3)
  )

cat("\nNESDO baseline N =", nrow(wide),
    "| completers =", sum(wide$completer),
    "| non-completers =", sum(!wide$completer), "\n")
cat("Wave patterns:\n")
print(count(wide, in_t2, in_t3))

# ------------------------------------------------------------------------------
# 01 Completers vs non-completers
# ------------------------------------------------------------------------------

cohens_d_ci <- function(x, g) {
  a <- x[g & !is.na(x)]
  b <- x[!g & !is.na(x)]
  n1 <- length(a); n2 <- length(b)
  sp <- sqrt(((n1 - 1) * var(a) + (n2 - 1) * var(b)) / (n1 + n2 - 2))
  d <- (mean(b) - mean(a)) / sp                      # positive = higher in non-completers
  se <- sqrt((n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2)))
  c(d = d, lo = d - 1.96 * se, hi = d + 1.96 * se)
}

continuous_vars <- c(
  "Age" = "age", "SAS total" = "apathy_t1", "IDS-SR total" = "ids_total",
  "BAI total" = "bai_total", "MMSE" = "mmse", "Education (NESDO scale)" = "education"
)

compare_continuous <- function(label, var) {
  x <- wide[[var]]
  g <- wide$completer
  tt <- t.test(x[!g], x[g])
  dci <- cohens_d_ci(x, g)
  tibble(
    variable = label,
    completers_n = sum(!is.na(x[g])), completers_mean = mean(x[g], na.rm = TRUE),
    completers_sd = sd(x[g], na.rm = TRUE),
    noncompleters_n = sum(!is.na(x[!g])), noncompleters_mean = mean(x[!g], na.rm = TRUE),
    noncompleters_sd = sd(x[!g], na.rm = TRUE),
    d = dci[["d"]], d_ci_lo = dci[["lo"]], d_ci_hi = dci[["hi"]],
    p = tt$p.value
  )
}

compare_binary <- function(label, var) {
  x <- wide[[var]]
  g <- wide$completer
  tab <- table(g, x)
  test <- suppressWarnings(chisq.test(tab))
  tibble(
    variable = label,
    completers_n = sum(!is.na(x[g])), completers_mean = 100 * mean(x[g], na.rm = TRUE),
    completers_sd = NA_real_,
    noncompleters_n = sum(!is.na(x[!g])), noncompleters_mean = 100 * mean(x[!g], na.rm = TRUE),
    noncompleters_sd = NA_real_,
    d = NA_real_, d_ci_lo = NA_real_, d_ci_hi = NA_real_,
    p = test$p.value
  )
}

group_comparison <- bind_rows(
  imap_dfr(continuous_vars, ~ compare_continuous(.y, .x)),
  compare_binary("Clinical apathy, SAS >= 14 (%)", "sas_clinical"),
  compare_binary("Female (%)", "female"),
  compare_binary("Patient (vs comparison) (%)", "patient")
)
write_csv(group_comparison, out_file(1, "completers_vs_noncompleters"))
cat("\n01 Completers vs non-completers\n")
print(group_comparison %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)

# ------------------------------------------------------------------------------
# 02 Logistic regression: non-completion ~ baseline SAS (per SD)
# ------------------------------------------------------------------------------

fit_logit <- function(formula, data, model, outcome_label) {
  model_data <- data %>% select(all_of(all.vars(formula))) %>% drop_na()
  fit <- glm(formula, data = model_data, family = binomial)
  ci <- suppressMessages(confint.default(fit))
  broom::tidy(fit) %>%
    filter(term != "(Intercept)") %>%
    mutate(
      model = model, outcome = outcome_label, n = nobs(fit),
      n_events = sum(model_data[[all.vars(formula)[1]]]),
      or = exp(estimate), or_ci_lo = exp(ci[term, 1]), or_ci_hi = exp(ci[term, 2])
    ) %>%
    select(model, outcome, term, n, n_events, or, or_ci_lo, or_ci_hi, p = p.value)
}

adjustment_sets <- list(
  M1_unadjusted          = dropout ~ sas_z,
  M2_demographics        = dropout ~ sas_z + age_z + female + education_z,
  M3_plus_depr_anxiety   = dropout ~ sas_z + age_z + female + education_z + ids_z + bai_z,
  M4_plus_mmse           = dropout ~ sas_z + age_z + female + education_z + ids_z + bai_z + mmse_z
)
main_models <- imap_dfr(adjustment_sets, ~ fit_logit(.x, wide, .y, "non-completion"))
write_csv(main_models, out_file(2, "logistic_noncompletion"))
cat("\n02 Non-completion ~ baseline SAS (OR per SD)\n")
print(main_models %>% filter(term == "sas_z") %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

# ------------------------------------------------------------------------------
# 03 Robustness
# ------------------------------------------------------------------------------

covs <- "age_z + female + education_z + ids_z + bai_z"
robustness <- bind_rows(
  fit_logit(as.formula(paste("dropout ~ sas_clinical +", covs)), wide,
            "R1_sas_ge14", "non-completion"),
  fit_logit(as.formula(paste("missed_t3 ~ sas_z +", covs)), wide,
            "R2_missed_6y", "missed 6-year wave"),
  fit_logit(as.formula(paste("missed_t2 ~ sas_z +", covs)), wide,
            "R3_missed_2y", "missed 2-year wave"),
  fit_logit(as.formula(paste("dropout ~ f6_z +", covs)), wide,
            "R4_F6_indifference", "non-completion"),
  fit_logit(as.formula(paste("dropout ~ f8_z +", covs)), wide,
            "R5_F8_cognitive", "non-completion"),
  fit_logit(as.formula(paste("dropout ~ f9_z +", covs)), wide,
            "R6_F9_behavioural", "non-completion"),
  fit_logit(as.formula(paste("dropout ~ sas_z +", covs)), filter(wide, patient == 1),
            "R7_patients_only", "non-completion")
)
write_csv(robustness, out_file(3, "robustness"))
cat("\n03 Robustness (apathy term, adjusted for age, sex, education, IDS, BAI)\n")
print(robustness %>%
        filter(term %in% c("sas_z", "sas_clinical", "f6_z", "f8_z", "f9_z")) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))))

# ------------------------------------------------------------------------------
# 04 Dose-response
# ------------------------------------------------------------------------------

by_category <- wide %>%
  filter(!is.na(apathy_t1)) %>%
  mutate(sas_band = cut(apathy_t1, breaks = c(-Inf, 9, 13, 18, Inf),
                        labels = c("0-9", "10-13", "14-18", "19+"))) %>%
  group_by(sas_band) %>%
  summarise(n = n(), n_dropout = sum(dropout), pct_dropout = 100 * mean(dropout), .groups = "drop")

spline_data <- wide %>%
  select(dropout, apathy_t1, age_z, female, education_z, ids_z, bai_z) %>%
  drop_na()
m_linear <- glm(dropout ~ apathy_t1 + age_z + female + education_z + ids_z + bai_z,
                data = spline_data, family = binomial)
m_spline <- glm(dropout ~ ns(apathy_t1, df = 3) + age_z + female + education_z + ids_z + bai_z,
                data = spline_data, family = binomial)
lrt <- anova(m_linear, m_spline, test = "LRT")
nonlinearity <- tibble(
  comparison = "natural spline (df = 3) vs linear SAS, adjusted",
  n = nrow(spline_data), deviance_change = lrt$Deviance[2], df = lrt$Df[2],
  p = lrt$`Pr(>Chi)`[2]
)

write_csv(bind_rows(
  by_category %>% mutate(section = "dropout by SAS band"),
  nonlinearity %>% mutate(section = "nonlinearity test")
), out_file(4, "dose_response"))
cat("\n04 Dose-response\n")
print(by_category)
print(nonlinearity)

cat("\nDone: outputs/g9_01_*.csv\n")
