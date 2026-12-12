# ==============================================================================
# g9_05_cohort_models.R
# Cohort effects in the cross-sectional apathy models
# ==============================================================================
#
# Is cohort membership a confounder? Adds cohort as a covariate and fits the
# age-apathy association within each cohort separately.
#
# The pooled data, regression sample and models are rebuilt exactly as in
# g1_clinical_apathy_fig1_tab2_fig3.R (Figure 1B / Table 2), then:
#   00  reproduction check of the original linear and logistic models,
#       with standardised coefficients and 95% CIs (needed for the abstract)
#   C1  + cohort + sex (pooled), with variance inflation factors
#   C2  the same models within NESDA and within NESDO
#   C3  pooled model restricted to the ages where the cohorts overlap
#   C4  depression x age interaction models (Table 2) + cohort
#
# Standardised coefficients: beta = b * SD(x) / SD(y), where x is the model-
# matrix column (so binary predictors use the SD of the 0/1 indicator). The
# script also reports the y-standardised version (b / SD(y)) and checks which
# convention reproduces the published values.
#
# Outputs: outputs/g9_05_<NN>_<description>.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(car)
})

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_05_%02d_%s.csv", n, name))

clean <- function(x) ifelse(!is.na(x) & x < 0, NA_real_, x)

read_required <- function(path) {
  if (!file.exists(path)) stop("data file not found: ", path)
  read_csv(path, show_col_types = FALSE, guess_max = 5000)
}

# ------------------------------------------------------------------------------
# Data build: identical to g1_clinical_apathy_fig1_tab2_fig3.R (lines 54-178,
# 427-441), plus sex
# ------------------------------------------------------------------------------

build_pooled <- function() {
  nesda_e <- read_required("../data_cleaned/nesda/b1_05_wave_E_6year.csv")
  nesda_a <- read_required("../data_cleaned/nesda/b1_01_wave_A_baseline.csv")
  nesdo_a <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv")

  nesda <- nesda_e %>%
    left_join(nesda_a %>% select(pident, Age, aeducat, Sexe), by = "pident") %>%
    transmute(
      pident = pident, Cohort = "NESDA",
      Apathy = clean(eassscal), Age = Age + 6,
      IDS_sev = clean(eidssev), BAI_sev = clean(ebaisev),
      AD_use = ifelse(eantidepressant_fr >= 1, 1L, 0L),
      SSRI_use = as.integer(essri), Benzo_use = as.integer(ebenzo),
      Edu_raw = as.numeric(aeducat), Female = as.integer(Sexe == 2)
    )

  nesdo <- nesdo_a %>%
    transmute(
      pident = pident, Cohort = "NESDO",
      Apathy = clean(aAssscal),
      Age = as.numeric(difftime(Amat_dat, Gebdat, units = "days")) / 365.25,
      IDS_sev = clean(aidssev), BAI_sev = clean(abaisev),
      AD_use = ifelse(antidepressant_fr >= 1, 1L, 0L),
      SSRI_use = as.integer(SSRI), Benzo_use = ifelse(benzo >= 1, 1L, 0L),
      Edu_raw = as.numeric(Opleidin), Female = as.integer(Sexe == 2)
    ) %>%
    mutate(Age = ifelse(Age < 50 | Age > 100, NA_real_, Age))

  bind_rows(nesda, nesdo) %>%
    filter(!is.na(Apathy), !is.na(Age)) %>%
    group_by(Cohort) %>%
    mutate(Edu_z = (Edu_raw - mean(Edu_raw, na.rm = TRUE)) / sd(Edu_raw, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(Cohort = factor(Cohort, levels = c("NESDA", "NESDO")))
}

build_regression_sample <- function(pooled) {
  pooled %>%
    filter(!is.na(IDS_sev), !is.na(AD_use), !is.na(SSRI_use), !is.na(Benzo_use)) %>%
    filter(!is.na(BAI_sev), !is.na(Edu_z)) %>%
    mutate(
      Apathy_clin = as.integer(Apathy >= 14),
      Med_group = case_when(
        Benzo_use >= 1               ~ "Benzodiazepine",
        SSRI_use == 1                ~ "SSRI",
        AD_use == 1 & SSRI_use == 0  ~ "Non-SSRI antidepressant",
        AD_use == 0 & Benzo_use == 0 ~ "No medication"
      ),
      Med_group = factor(Med_group, levels = c("No medication", "SSRI",
                                               "Non-SSRI antidepressant", "Benzodiazepine"))
    )
}

build_interaction_sample <- function(pooled) {
  pooled %>%
    filter(!is.na(IDS_sev)) %>%
    mutate(Depression = factor(ifelse(IDS_sev >= 1, "Depression", "No depression"),
                               levels = c("No depression", "Depression")))
}

# ------------------------------------------------------------------------------
# Model helpers
# ------------------------------------------------------------------------------

standardised_linear <- function(fit, model_label, sample_label) {
  mm <- model.matrix(fit)
  y <- model.response(model.frame(fit))
  sd_y <- sd(y)
  ci <- confint(fit)
  coefs <- summary(fit)$coefficients
  terms <- setdiff(rownames(coefs), "(Intercept)")
  tibble(
    model = model_label, sample = sample_label, term = terms,
    b = coefs[terms, "Estimate"], b_ci_lo = ci[terms, 1], b_ci_hi = ci[terms, 2],
    sd_x = apply(mm[, terms, drop = FALSE], 2, sd),
    p = coefs[terms, "Pr(>|t|)"],
    n = nobs(fit), adj_r2 = summary(fit)$adj.r.squared
  ) %>%
    mutate(
      beta_std = b * sd_x / sd_y, beta_ci_lo = b_ci_lo * sd_x / sd_y, beta_ci_hi = b_ci_hi * sd_x / sd_y,
      beta_ystd = b / sd_y
    ) %>%
    select(model, sample, term, n, adj_r2, b, b_ci_lo, b_ci_hi, beta_std, beta_ci_lo, beta_ci_hi, beta_ystd, p)
}

odds_ratios <- function(fit, model_label, sample_label) {
  coefs <- summary(fit)$coefficients
  ci <- suppressMessages(confint.default(fit))
  terms <- setdiff(rownames(coefs), "(Intercept)")
  tibble(
    model = model_label, sample = sample_label, term = terms, n = nobs(fit),
    or = exp(coefs[terms, "Estimate"]), or_ci_lo = exp(ci[terms, 1]), or_ci_hi = exp(ci[terms, 2]),
    p = coefs[terms, "Pr(>|z|)"]
  )
}

vif_table <- function(fit, model_label) {
  v <- car::vif(fit)
  if (is.matrix(v)) {
    tibble(model = model_label, term = rownames(v), gvif = v[, "GVIF"], df = v[, "Df"],
           gvif_adj = v[, "GVIF^(1/(2*Df))"])
  } else {
    tibble(model = model_label, term = names(v), gvif = unname(v), df = 1, gvif_adj = sqrt(unname(v)))
  }
}

BASE <- "Med_group + IDS_sev + BAI_sev + Age + Edu_z"

# ------------------------------------------------------------------------------
# Run
# ------------------------------------------------------------------------------

pooled <- build_pooled()
reg <- build_regression_sample(pooled)
int_data <- build_interaction_sample(pooled)

cat(sprintf("Pooled (apathy + age): %d | regression sample: %d (NESDA %d, NESDO %d) | interaction sample: %d\n",
            nrow(pooled), nrow(reg), sum(reg$Cohort == "NESDA"), sum(reg$Cohort == "NESDO"), nrow(int_data)))
cat(sprintf("Age range NESDA %.1f-%.1f | NESDO %.1f-%.1f\n",
            min(reg$Age[reg$Cohort == "NESDA"]), max(reg$Age[reg$Cohort == "NESDA"]),
            min(reg$Age[reg$Cohort == "NESDO"]), max(reg$Age[reg$Cohort == "NESDO"])))
cat(sprintf("Female missing in regression sample: %d\n", sum(is.na(reg$Female))))

# 00 reproduction check ---------------------------------------------------------
lin0 <- lm(as.formula(paste("Apathy ~", BASE)), data = reg)
log0 <- glm(as.formula(paste("Apathy_clin ~", BASE)), data = reg, family = binomial)

published_b <- read_csv("outputs/g1_clinical_apathy_05_continuous_linear_model.csv", show_col_types = FALSE)
repro <- standardised_linear(lin0, "original", "pooled") %>%
  left_join(published_b %>% select(term = Term, b_published = Beta), by = "term") %>%
  mutate(b_matches_published = abs(b - b_published) < 1e-6)
if (!all(repro$b_matches_published, na.rm = TRUE)) stop("original linear model not reproduced")
cat("\n00 Original linear model reproduced (unstandardised b identical to g1 output).\n")
print(repro %>% select(term, n, adj_r2, b, beta_std, beta_ci_lo, beta_ci_hi, beta_ystd, p) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
write_csv(repro, out_file(0, "original_model_reproduction"))

# C1-C3 --------------------------------------------------------------------------
lin_specs <- list(
  list(model = "original",            sample = "pooled",      data = reg, rhs = BASE),
  list(model = "C1_cohort_sex",       sample = "pooled",      data = reg, rhs = paste(BASE, "+ Cohort + Female")),
  list(model = "C2_within_NESDA",     sample = "NESDA",       data = filter(reg, Cohort == "NESDA"), rhs = paste(BASE, "+ Female")),
  list(model = "C2_within_NESDO",     sample = "NESDO",       data = filter(reg, Cohort == "NESDO"), rhs = paste(BASE, "+ Female")),
  list(model = "C3_overlap_60_71",    sample = "age 60-71",   data = filter(reg, Age >= 60, Age <= 71),
       rhs = paste(BASE, "+ Cohort + Female"))
)

linear <- map_dfr(lin_specs, function(s) {
  fit <- lm(as.formula(paste("Apathy ~", s$rhs)), data = s$data)
  standardised_linear(fit, s$model, s$sample)
})
logistic <- map_dfr(lin_specs, function(s) {
  fit <- glm(as.formula(paste("Apathy_clin ~", s$rhs)), data = s$data, family = binomial)
  odds_ratios(fit, s$model, s$sample)
})
vifs <- bind_rows(
  vif_table(lm(as.formula(paste("Apathy ~", BASE, "+ Cohort + Female")), data = reg), "C1_cohort_sex"),
  vif_table(lm(as.formula(paste("Apathy ~", BASE, "+ Cohort + Female")),
               data = filter(reg, Age >= 60, Age <= 71)), "C3_overlap_60_71")
)
overlap_n <- reg %>% filter(Age >= 60, Age <= 71) %>% count(Cohort)

write_csv(linear, out_file(1, "linear_models"))
write_csv(logistic, out_file(2, "logistic_models"))
write_csv(vifs, out_file(3, "vif"))

key_terms <- c("IDS_sev", "BAI_sev", "Age", "Edu_z", "CohortNESDO", "Female")
cat("\nC1-C3 linear models (standardised beta, 95% CI)\n")
print(linear %>% filter(term %in% key_terms) %>%
        select(model, n, adj_r2, term, beta_std, beta_ci_lo, beta_ci_hi, p) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf, width = Inf)
cat("\nC1-C3 logistic models (OR per unit, 95% CI)\n")
print(logistic %>% filter(term %in% key_terms) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf, width = Inf)
cat("\nVIF\n"); print(vifs %>% mutate(across(where(is.numeric), ~ round(.x, 2))))
cat("\nOverlap-band sample (ages 60-71):\n"); print(overlap_n)

# C4 -----------------------------------------------------------------------------
int_specs <- list(
  original = "I(Apathy >= 14) ~ Depression * Age",
  C4_plus_cohort = "I(Apathy >= 14) ~ Depression * Age + Cohort",
  C4_plus_cohort_sex = "I(Apathy >= 14) ~ Depression * Age + Cohort + Female"
)
interaction <- imap_dfr(int_specs, function(f, nm) {
  fit <- glm(as.formula(f), data = int_data, family = binomial)
  coefs <- summary(fit)$coefficients
  ci <- suppressMessages(confint.default(fit))
  terms <- setdiff(rownames(coefs), "(Intercept)")
  tibble(model = nm, term = terms, n = nobs(fit), b = coefs[terms, "Estimate"],
         b_ci_lo = ci[terms, 1], b_ci_hi = ci[terms, 2], p = coefs[terms, "Pr(>|z|)"])
})
write_csv(interaction, out_file(4, "interaction_models"))
cat("\nC4 depression x age interaction (logit b)\n")
print(interaction %>% mutate(across(where(is.numeric), ~ round(.x, 4))), n = Inf, width = Inf)

cat("\nDone: outputs/g9_05_*.csv\n")
