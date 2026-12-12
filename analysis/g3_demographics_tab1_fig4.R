# ==============================================================================
# g3_demographics_tab1_fig4.R
# Demographic and Physiological Profiling (NESDO + NESDA)
# ==============================================================================
#
# Purpose: DAP 25-43 Hypothesis 3 (Demographic/Physiological Profiling)
# "Do inflammation markers map onto specific factors (especially apathy/anhedonia)
# rather than reflecting general distress?"
#
# Section A: Pooled NESDO + NESDA - Table 1, GLM factor predictors, biomarker heatmap
# Section B: NESDA - covariate correlations, scale-covariate heatmap
#
# Output files:
#   Section A (Pooled NESDO + NESDA):
#     - outputs/g3_demographics_01_table1_sample_characteristics.csv
#     - outputs/g3_demographics_02_glm_factor_predictors.csv
#     - outputs/g3_demographics_03_mmse_sensitivity.csv
#     - outputs/g3_demographics_fig1_biomarker_factor_heatmap.pdf
#   Section B (NESDA):
#     - outputs/g3_demographics_04_nesda_sample_data.csv
#     - outputs/g3_demographics_05_nesda_covariate_correlations.csv
#     - outputs/g3_demographics_fig2_nesda_scale_covariate_heatmap.pdf
#     - outputs/g3_demographics_fig3_nesda_scale_distributions.pdf
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "broom", "patchwork", "car", "haven")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

config <- list(
  figure_dpi = 300,
  apathy_cutoff = 14,
  mmse_cutoff = 24
)

# Colour palette
scale_colours <- list(
  Apathy = "#2e8b57",    # GREEN - Starkstein Apathy Scale
  BAI = "#DC143C",
  IDS = "#4169E1"
)

# ==============================================================================
# FACTOR DEFINITIONS (from c2 EFA - 10-factor oblimin solution)
# ==============================================================================

factor_items <- list(
  F1  = c("IDS05", "IDS06", "IDS07", "IDS08", "IDS10", "IDS13", "IDS14",
           "IDS15", "IDS16", "IDS17", "IDS19", "IDS21", "IDS22", "IDS25", "IDS27"),
  F2  = c("BAI04", "BAI05", "BAI09", "BAI10", "BAI14", "BAI16", "BAI17"),
  F3  = c("BAI01", "BAI03", "BAI08", "BAI12", "BAI13"),
  F4  = c("AS03", "AS08", "IDS04", "IDS18", "IDS28"),
  F5  = c("BAI02", "BAI07", "BAI18", "BAI20", "BAI21"),
  F6  = c("AS09", "AS10", "AS11", "AS12", "AS13", "AS14"),
  F7  = c("BAI06", "BAI11", "BAI15", "BAI19"),
  F8  = c("AS01", "AS02", "AS06"),
  F9  = c("AS04", "AS05", "AS07"),
  F10 = c("IDS01", "IDS02", "IDS03")
)

factor_labels <- c(
  "F1"  = "F1: IDS Low Mood & Anhedonia",
  "F2"  = "F2: BAI Fear",
  "F3"  = "F3: BAI Tremor",
  "F4"  = "F4: IDS+SAS Fatigue",
  "F5"  = "F5: BAI Autonomic",
  "F6"  = "F6: SAS Indifference & Inertia",
  "F7"  = "F7: BAI Dizziness",
  "F8"  = "F8: SAS Cognitive Apathy",
  "F9"  = "F9: SAS Behavioural Apathy",
  "F10" = "F10: IDS+BAI Somatic (Sleep)"
)

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

clean_var <- function(x) ifelse(x < 0, NA, x)

fmt_mean_sd <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("--")
  sprintf("%.1f (%.1f)", mean(x), sd(x))
}

fmt_median_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("--")
  sprintf("%.1f [%.1f-%.1f]", median(x), quantile(x, 0.25), quantile(x, 0.75))
}

fmt_n_pct <- function(x, condition) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("--")
  n <- sum(condition(x))
  sprintf("%d (%.1f%%)", n, 100 * n / length(x))
}

# Find a variable by trying multiple patterns
find_var <- function(df, patterns, label = "") {
  for (p in patterns) {
    matches <- grep(p, names(df), ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) {
      cat(sprintf("  Found %s: %s\n", label, matches[1]))
      return(matches[1])
    }
  }
  cat(sprintf("  NOT FOUND: %s (patterns: %s)\n", label, paste(patterns, collapse = ", ")))
  return(NULL)
}

# Prepare CFA-style data (rename items to standard names)
prepare_items <- function(df, apathy_prefix, bai_prefix, ids_prefix) {
  apathy_old <- paste0(apathy_prefix, sprintf("%02d", 1:14))
  bai_old <- paste0(bai_prefix, sprintf("%02d", 1:21))
  ids_old <- c(paste0(ids_prefix, sprintf("%02d", 1:8)), paste0(ids_prefix, 10:28))

  apathy_new <- paste0("AS", sprintf("%02d", 1:14))
  bai_new <- paste0("BAI", sprintf("%02d", 1:21))
  ids_new <- c(paste0("IDS", sprintf("%02d", 1:8)), paste0("IDS", 10:28))

  df_out <- df %>% select(any_of(c(apathy_old, bai_old, ids_old)))

  for (i in 1:14) {
    if (apathy_old[i] %in% names(df_out))
      names(df_out)[names(df_out) == apathy_old[i]] <- apathy_new[i]
  }
  for (i in 1:21) {
    if (bai_old[i] %in% names(df_out))
      names(df_out)[names(df_out) == bai_old[i]] <- bai_new[i]
  }
  for (i in seq_along(ids_old)) {
    if (ids_old[i] %in% names(df_out))
      names(df_out)[names(df_out) == ids_old[i]] <- ids_new[i]
  }

  df_out %>% mutate(across(everything(), ~ifelse(. < 0, NA, .)))
}

# Compute factor scores (mean of available items per factor)
compute_all_factors <- function(item_df) {
  scores <- tibble(.rows = nrow(item_df))
  for (f_name in names(factor_items)) {
    items <- factor_items[[f_name]]
    avail <- items[items %in% names(item_df)]
    if (length(avail) > 0) {
      scores[[f_name]] <- rowMeans(item_df[, avail, drop = FALSE], na.rm = TRUE)
    }
  }
  scores
}

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION A: NESDO SAMPLE DESCRIPTION & DEMOGRAPHIC/PHYSIOLOGICAL PROFILING\n")
cat(rep("=", 70), "\n", sep = "")

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
wave_m <- read_csv("../data_cleaned/nesdo/b1_02_wave_M_2year.csv", show_col_types = FALSE)
wave_e <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv", show_col_types = FALSE)

cat("\nSample sizes:\n")
cat("  Baseline (Wave A):", nrow(baseline), "\n")
cat("  2-year (Wave M):", nrow(wave_m), "\n")
cat("  6-year (Wave E):", nrow(wave_e), "\n")

# ==============================================================================
# IDENTIFY KEY VARIABLES
# ==============================================================================

cat("\n--- Identifying Variables ---\n")

# Demographics
# Age: compute from Gebdat (birth date) - no age variable in data
var_gebdat <- find_var(baseline, c("^Gebdat$"), "Birth date (Gebdat)")
var_edu <- find_var(baseline, c("^Opleidin$", "^Opleiding$", "^opleiding$", "^opleid"), "Education")
var_sex <- find_var(baseline, c("^Sexe$", "^sexe$"), "Sex")

# Compute age from Gebdat if available
if (!is.null(var_gebdat)) {
  baseline$age_computed <- as.numeric(
    difftime(Sys.Date(), as.Date(baseline[[var_gebdat]]), units = "days")
  ) / 365.25
  # Use baseline assessment date approximation (NESDO baseline ~2007-2010)
  # Better: compute age at baseline from Gebdat
  # For NESDO, baseline was ~2007-2010. We use a reference date of 2008-06-01
  baseline$age_computed <- as.numeric(
    difftime(as.Date("2008-06-01"), as.Date(baseline[[var_gebdat]]), units = "days")
  ) / 365.25
  cat("  Computed age from Gebdat (reference: 2008-06-01)\n")
}

# Clinical scales
var_apathy <- find_var(baseline, c("^aAssscal$", "^aassscal$", "^AAssscal$"), "Apathy total")
var_bai <- find_var(baseline, c("^abaiscal$", "^Abaiscal$"), "BAI total")
var_ids <- find_var(baseline, c("^aids_total$", "^aidsscal$", "^Aidsscal$", "^aidstot"), "IDS total")
var_mmse <- find_var(baseline, c("^ammsescal$", "^Ammsescal$"), "MMSE")
var_whodas <- find_var(baseline, c("^ast32$", "^Ast32$", "^whodas", "^WHODAS"), "WHODAS")

# Biomarkers
var_crp <- find_var(baseline, c("^AhsCRP$", "^ahscrp", "^acrp", "^Acrp", "^crp"), "CRP")
var_il6 <- find_var(baseline, c("^aIL6$", "^ail6", "^AIL6", "^il6"), "IL-6")
var_bmi <- find_var(baseline, c("^abmi$", "^Abmi$", "^bmi$"), "BMI")
var_glucose <- find_var(baseline, c("^agluc", "^Agluc", "^afgluc", "^glucose"), "Glucose")

# ApoE genotype (use same approach as d1)
var_apoe <- find_var(baseline, c("^Genotype$", "^genotype$", "^apoe", "^ApoE"), "ApoE")

# Medication use
var_ad_fr <- find_var(baseline, c("^antidepressant_fr$"), "Antidepressant use")
var_ssri <- find_var(baseline, c("^SSRI$"), "SSRI use")
var_other_ad <- find_var(baseline, c("^Other_AD$"), "Other AD use")
var_benzo <- find_var(baseline, c("^benzo$"), "Benzodiazepine use")

# Severity categories
var_ids_sev <- find_var(baseline, c("^aidssev$"), "IDS severity")
var_bai_sev <- find_var(baseline, c("^abaisev$"), "BAI severity")

# 2-year medication and severity
var_ssri_m <- find_var(wave_m, c("^mSSRI$"), "SSRI 2yr")
var_other_ad_m <- find_var(wave_m, c("^mOther_AD$"), "Other AD 2yr")
var_benzo_m <- find_var(wave_m, c("^mBenzo$"), "Benzodiazepine 2yr")
var_ids_sev_m <- find_var(wave_m, c("^midssev$"), "IDS severity 2yr")
var_bai_sev_m <- find_var(wave_m, c("^mbaisev$"), "BAI severity 2yr")

# 6-year medication and severity
var_ssri_e <- find_var(wave_e, c("^eSSRI$"), "SSRI 6yr")
var_other_ad_e <- find_var(wave_e, c("^eOther_AD$"), "Other AD 6yr")
var_benzo_e <- find_var(wave_e, c("^eBenzo$"), "Benzodiazepine 6yr")
var_ids_sev_e <- find_var(wave_e, c("^eidssev$"), "IDS severity 6yr")
var_bai_sev_e <- find_var(wave_e, c("^ebaisev$"), "BAI severity 6yr")

# Chronic diseases and pain
var_chronic <- find_var(baseline, c("^anumdisease$", "^anumdisease2$"), "Chronic disease count")
var_pain <- find_var(baseline, c("^apain_int$"), "Pain intensity")

# 2-year scale totals
var_apathy_m <- find_var(wave_m, c("^massscal$", "^Massscal$"), "Apathy 2yr")
var_bai_m <- find_var(wave_m, c("^mbaiscal$", "^Mbaiscal$"), "BAI 2yr")
var_ids_m <- find_var(wave_m, c("^mids_total$", "^midsscal$"), "IDS 2yr")

# 6-year scale totals
var_apathy_e <- find_var(wave_e, c("^eassscal$", "^Eassscal$"), "Apathy 6yr")
var_bai_e <- find_var(wave_e, c("^ebaiscal$", "^Ebaiscal$"), "BAI 6yr")
var_ids_e <- find_var(wave_e, c("^eids_total$", "^eidsscal$"), "IDS 6yr")

# ==============================================================================
# LOAD NESDA DATA (for Table 1 NESDA column)
# ==============================================================================

cat("\n--- Loading NESDA data for Table 1 ---\n")
nesda_a <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)
nesda_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",
                     show_col_types = FALSE)

# Merge NESDA baseline demographics with Wave E data
nesda_merged <- nesda_e %>%
  left_join(nesda_a %>% select(pident, Sexe, Age, aeducat), by = "pident")

cat(sprintf("  NESDA baseline: %d, Wave E: %d, merged: %d\n",
            nrow(nesda_a), nrow(nesda_e), nrow(nesda_merged)))

# NESDA Wave E age = baseline age + 6
nesda_merged$age_wave_e <- nesda_merged$Age + 6

# --- Load NESDA APOE genotype ---
cat("\n--- Loading NESDA APOE genotype ---\n")
apoe_spss_path <- "../data_nesda_dap2543/apoe_DAP25-43_20260218/apoe_DAP2543_20260218.sav"
if (file.exists(apoe_spss_path)) {
  apoe_raw <- haven::read_sav(apoe_spss_path)
  apoe_nesda <- apoe_raw %>%
    filter(x1 %in% c("C", "T") & x2 %in% c("C", "T") &
           x3 %in% c("C", "T") & x4 %in% c("C", "T")) %>%
    mutate(
      e4_count = (x1 == "C") + (x2 == "C"),
      e2_count = (x3 == "T") + (x4 == "T"),
      apoe_e4 = as.integer(e4_count >= 1)
    ) %>%
    select(pident, apoe_e4)
  nesda_merged <- nesda_merged %>%
    left_join(apoe_nesda, by = "pident")
  cat(sprintf("  NESDA APOE: %d valid genotypes, %d e4 carriers (%.1f%%)\n",
              nrow(apoe_nesda), sum(apoe_nesda$apoe_e4),
              100 * mean(apoe_nesda$apoe_e4)))
} else {
  cat("  APOE SPSS file not found - skipping NESDA APOE\n")
}

# --- Compute NESDA factor scores ---
cat("\n--- Computing NESDA factor scores ---\n")
nesda_items <- prepare_items(nesda_merged, "eass", "ebai", "eids")
nesda_factor_scores <- compute_all_factors(nesda_items)
cat(sprintf("  NESDA factor scores computed for %d participants\n", nrow(nesda_factor_scores)))

# --- Build NESDA predictor dataset ---
nesda_predictors <- tibble(pident = nesda_merged$pident)
nesda_predictors$age <- nesda_merged$age_wave_e
nesda_predictors$female <- ifelse(nesda_merged$Sexe == 2, 1L,
                                  ifelse(nesda_merged$Sexe == 1, 0L, NA_integer_))
nesda_predictors$education <- clean_var(nesda_merged$aeducat)
if ("eHSCRP" %in% names(nesda_merged)) {
  crp_raw <- clean_var(nesda_merged$eHSCRP)
  nesda_predictors$log_crp <- log(crp_raw + 0.01)
}
if ("eIL6" %in% names(nesda_merged)) {
  il6_raw <- clean_var(nesda_merged$eIL6)
  nesda_predictors$log_il6 <- log(il6_raw + 0.01)
}
if ("ebmi" %in% names(nesda_merged)) {
  nesda_predictors$bmi <- clean_var(nesda_merged$ebmi)
}
if ("egluc_med" %in% names(nesda_merged)) {
  nesda_predictors$glucose <- clean_var(nesda_merged$egluc_med)
}
if ("apoe_e4" %in% names(nesda_merged)) {
  nesda_predictors$apoe_e4 <- nesda_merged$apoe_e4
}
if ("enumdisease" %in% names(nesda_merged)) {
  nesda_predictors$n_chronic <- clean_var(nesda_merged$enumdisease)
}
if ("epain_int" %in% names(nesda_merged)) {
  nesda_predictors$pain <- clean_var(nesda_merged$epain_int)
}
# MMSE not available in NESDA

# Add factor scores
nesda_predictors <- bind_cols(nesda_predictors, nesda_factor_scores)
nesda_predictors$cohort <- "NESDA"

cat(sprintf("  NESDA predictor dataset: %d participants, %d variables\n",
            nrow(nesda_predictors), ncol(nesda_predictors)))

# ==============================================================================
# TABLE 1: SAMPLE CHARACTERISTICS (Publication Quality)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("TABLE 1: SAMPLE CHARACTERISTICS\n")
cat(rep("=", 70), "\n", sep = "")

# Build Table 1 row by row (4 columns: NESDO × 3 waves + NESDA Wave E)
table1 <- tibble(
  Characteristic = character(),
  `NESDO Baseline` = character(),
  `NESDO 2-Year` = character(),
  `NESDO 6-Year` = character(),
  `NESDA Wave E` = character()
)

# --- Sample size ---
table1 <- bind_rows(table1, tibble(
  Characteristic = "N",
  `NESDO Baseline` = as.character(nrow(baseline)),
  `NESDO 2-Year` = as.character(nrow(wave_m)),
  `NESDO 6-Year` = as.character(nrow(wave_e)),
  `NESDA Wave E` = as.character(nrow(nesda_merged))
))

# Retention
table1 <- bind_rows(table1, tibble(
  Characteristic = "Retention from baseline, %",
  `NESDO Baseline` = "100.0",
  `NESDO 2-Year` = sprintf("%.1f", 100 * nrow(wave_m) / nrow(baseline)),
  `NESDO 6-Year` = sprintf("%.1f", 100 * nrow(wave_e) / nrow(baseline)),
  `NESDA Wave E` = sprintf("%.1f", 100 * nrow(nesda_merged) / nrow(nesda_a))
))

# --- Demographics ---
table1 <- bind_rows(table1, tibble(
  Characteristic = "Demographics",
  `NESDO Baseline` = "", `NESDO 2-Year` = "", `NESDO 6-Year` = "", `NESDA Wave E` = ""
))

# Age
if ("age_computed" %in% names(baseline)) {
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Age, years, mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(baseline$age_computed),
    `NESDO 2-Year` = "--",
    `NESDO 6-Year` = "--",
    `NESDA Wave E` = fmt_mean_sd(nesda_merged$age_wave_e)
  ))
}

# Sex (1 = male, 2 = female in both cohorts)
if (!is.null(var_sex)) {
  sex_vals <- baseline[[var_sex]]
  n_female <- sum(sex_vals == 2, na.rm = TRUE)
  n_sex <- sum(!is.na(sex_vals))
  nesda_sex <- nesda_merged$Sexe
  nesda_n_female <- sum(nesda_sex == 2, na.rm = TRUE)
  nesda_n_sex <- sum(!is.na(nesda_sex))
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Female sex, n (%)",
    `NESDO Baseline` = sprintf("%d (%.1f%%)", n_female, 100 * n_female / n_sex),
    `NESDO 2-Year` = "--",
    `NESDO 6-Year` = "--",
    `NESDA Wave E` = sprintf("%d (%.1f%%)", nesda_n_female, 100 * nesda_n_female / nesda_n_sex)
  ))
}

# Education
if (!is.null(var_edu)) {
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Education level, mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(clean_var(baseline[[var_edu]])),
    `NESDO 2-Year` = "--",
    `NESDO 6-Year` = "--",
    `NESDA Wave E` = fmt_mean_sd(clean_var(nesda_merged$aeducat))
  ))
}

# --- Clinical Measures ---
table1 <- bind_rows(table1, tibble(
  Characteristic = "Clinical measures",
  `NESDO Baseline` = "", `NESDO 2-Year` = "", `NESDO 6-Year` = "", `NESDA Wave E` = ""
))

# Apathy
if (!is.null(var_apathy)) {
  apathy_bl <- clean_var(baseline[[var_apathy]])
  apathy_2y <- if (!is.null(var_apathy_m)) clean_var(wave_m[[var_apathy_m]]) else NULL
  apathy_6y <- if (!is.null(var_apathy_e)) clean_var(wave_e[[var_apathy_e]]) else NULL
  nesda_apathy <- clean_var(nesda_merged$eassscal)

  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Apathy (SAS total), mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(apathy_bl),
    `NESDO 2-Year` = if (!is.null(apathy_2y)) fmt_mean_sd(apathy_2y) else "--",
    `NESDO 6-Year` = if (!is.null(apathy_6y)) fmt_mean_sd(apathy_6y) else "--",
    `NESDA Wave E` = fmt_mean_sd(nesda_apathy)
  ))

  table1 <- bind_rows(table1, tibble(
    Characteristic = sprintf("  Clinical apathy (SAS >= %d), n (%%)", config$apathy_cutoff),
    `NESDO Baseline` = fmt_n_pct(apathy_bl, function(x) x >= config$apathy_cutoff),
    `NESDO 2-Year` = if (!is.null(apathy_2y))
      fmt_n_pct(apathy_2y, function(x) x >= config$apathy_cutoff) else "--",
    `NESDO 6-Year` = if (!is.null(apathy_6y))
      fmt_n_pct(apathy_6y, function(x) x >= config$apathy_cutoff) else "--",
    `NESDA Wave E` = fmt_n_pct(nesda_apathy, function(x) x >= config$apathy_cutoff)
  ))
}

# BAI
if (!is.null(var_bai)) {
  nesda_bai <- if ("ebaiscal" %in% names(nesda_merged)) clean_var(nesda_merged$ebaiscal) else NULL
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  BAI total, mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(clean_var(baseline[[var_bai]])),
    `NESDO 2-Year` = if (!is.null(var_bai_m)) fmt_mean_sd(clean_var(wave_m[[var_bai_m]])) else "--",
    `NESDO 6-Year` = if (!is.null(var_bai_e)) fmt_mean_sd(clean_var(wave_e[[var_bai_e]])) else "--",
    `NESDA Wave E` = if (!is.null(nesda_bai)) fmt_mean_sd(nesda_bai) else "--"
  ))
}

# IDS
if (!is.null(var_ids)) {
  nesda_ids <- if ("eids" %in% names(nesda_merged)) clean_var(nesda_merged$eids) else NULL
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  IDS-SR total, mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(clean_var(baseline[[var_ids]])),
    `NESDO 2-Year` = if (!is.null(var_ids_m)) fmt_mean_sd(clean_var(wave_m[[var_ids_m]])) else "--",
    `NESDO 6-Year` = if (!is.null(var_ids_e)) fmt_mean_sd(clean_var(wave_e[[var_ids_e]])) else "--",
    `NESDA Wave E` = if (!is.null(nesda_ids)) fmt_mean_sd(nesda_ids) else "--"
  ))
}

# MMSE (NESDO only)
if (!is.null(var_mmse)) {
  mmse_bl <- clean_var(baseline[[var_mmse]])

  table1 <- bind_rows(table1, tibble(
    Characteristic = "  MMSE, mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(mmse_bl),
    `NESDO 2-Year` = "--",
    `NESDO 6-Year` = "--",
    `NESDA Wave E` = "--"
  ))

  table1 <- bind_rows(table1, tibble(
    Characteristic = sprintf("  MMSE < %d, n (%%)", config$mmse_cutoff),
    `NESDO Baseline` = fmt_n_pct(mmse_bl, function(x) x < config$mmse_cutoff),
    `NESDO 2-Year` = "--",
    `NESDO 6-Year` = "--",
    `NESDA Wave E` = "--"
  ))
}

# WHODAS (NESDO only)
if (!is.null(var_whodas)) {
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  WHODAS (disability), mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(clean_var(baseline[[var_whodas]])),
    `NESDO 2-Year` = "--",
    `NESDO 6-Year` = "--",
    `NESDA Wave E` = "--"
  ))
}

# --- IDS Severity Distribution ---
# IDS severity: 0=None, 1=Mild, 2=Moderate, 3=Severe, 4=Very severe
fmt_sev_dist <- function(sev_vals, levels, labels) {
  sev_vals <- sev_vals[!is.na(sev_vals) & sev_vals >= 0]
  if (length(sev_vals) == 0) return("--")
  counts <- sapply(levels, function(lv) sum(sev_vals == lv))
  pcts <- sprintf("%.1f", 100 * counts / length(sev_vals))
  paste0(counts, " (", pcts, "%)")
}

ids_sev_labels <- c("None", "Mild", "Moderate", "Severe", "Very severe")
bai_sev_labels <- c("Normal", "Mild", "Moderate", "Severe")

table1 <- bind_rows(table1, tibble(
  Characteristic = "IDS-SR severity, n (%)",
  `NESDO Baseline` = "", `NESDO 2-Year` = "", `NESDO 6-Year` = "", `NESDA Wave E` = ""
))

for (i in 0:4) {
  lbl <- ids_sev_labels[i + 1]
  nesdo_bl <- if (!is.null(var_ids_sev)) {
    v <- clean_var(baseline[[var_ids_sev]]); v <- v[!is.na(v)]
    sprintf("%d (%.1f%%)", sum(v == i), 100 * sum(v == i) / length(v))
  } else "--"
  nesdo_2y <- if (!is.null(var_ids_sev_m)) {
    v <- clean_var(wave_m[[var_ids_sev_m]]); v <- v[!is.na(v)]
    sprintf("%d (%.1f%%)", sum(v == i), 100 * sum(v == i) / length(v))
  } else "--"
  nesdo_6y <- if (!is.null(var_ids_sev_e)) {
    v <- clean_var(wave_e[[var_ids_sev_e]]); v <- v[!is.na(v)]
    sprintf("%d (%.1f%%)", sum(v == i), 100 * sum(v == i) / length(v))
  } else "--"
  nesda_val <- if ("eidssev" %in% names(nesda_merged)) {
    v <- nesda_merged$eidssev; v <- v[!is.na(v) & v >= 0]
    sprintf("%d (%.1f%%)", sum(v == i), 100 * sum(v == i) / length(v))
  } else "--"
  table1 <- bind_rows(table1, tibble(
    Characteristic = paste0("  ", lbl),
    `NESDO Baseline` = nesdo_bl, `NESDO 2-Year` = nesdo_2y,
    `NESDO 6-Year` = nesdo_6y, `NESDA Wave E` = nesda_val
  ))
}

# --- BAI Severity Distribution ---
# BAI severity: 0=Normal, 1=Mild, 2=Moderate, 3=Severe
table1 <- bind_rows(table1, tibble(
  Characteristic = "BAI severity, n (%)",
  `NESDO Baseline` = "", `NESDO 2-Year` = "", `NESDO 6-Year` = "", `NESDA Wave E` = ""
))

for (i in 0:3) {
  lbl <- bai_sev_labels[i + 1]
  nesdo_bl <- if (!is.null(var_bai_sev)) {
    v <- clean_var(baseline[[var_bai_sev]]); v <- v[!is.na(v)]
    sprintf("%d (%.1f%%)", sum(v == i), 100 * sum(v == i) / length(v))
  } else "--"
  nesdo_2y <- if (!is.null(var_bai_sev_m)) {
    v <- clean_var(wave_m[[var_bai_sev_m]]); v <- v[!is.na(v)]
    sprintf("%d (%.1f%%)", sum(v == i), 100 * sum(v == i) / length(v))
  } else "--"
  nesdo_6y <- if (!is.null(var_bai_sev_e)) {
    v <- clean_var(wave_e[[var_bai_sev_e]]); v <- v[!is.na(v)]
    sprintf("%d (%.1f%%)", sum(v == i), 100 * sum(v == i) / length(v))
  } else "--"
  nesda_val <- if ("ebaisev" %in% names(nesda_merged)) {
    v <- nesda_merged$ebaisev; v <- v[!is.na(v) & v >= 0]
    sprintf("%d (%.1f%%)", sum(v == i), 100 * sum(v == i) / length(v))
  } else "--"
  table1 <- bind_rows(table1, tibble(
    Characteristic = paste0("  ", lbl),
    `NESDO Baseline` = nesdo_bl, `NESDO 2-Year` = nesdo_2y,
    `NESDO 6-Year` = nesdo_6y, `NESDA Wave E` = nesda_val
  ))
}

# --- Medication Use ---
table1 <- bind_rows(table1, tibble(
  Characteristic = "Medication use",
  `NESDO Baseline` = "", `NESDO 2-Year` = "", `NESDO 6-Year` = "", `NESDA Wave E` = ""
))

# Any antidepressant (antidepressant_fr >= 1 or SSRI == 1 or Other_AD == 1)
{
  nesdo_bl_ad <- if (!is.null(var_ad_fr)) {
    v <- baseline[[var_ad_fr]]; v <- v[!is.na(v) & v >= 0]
    n_ad <- sum(v >= 1); sprintf("%d (%.1f%%)", n_ad, 100 * n_ad / length(v))
  } else "--"
  nesdo_2y_ad <- if (!is.null(var_ssri_m) && !is.null(var_other_ad_m)) {
    ssri_v <- clean_var(wave_m[[var_ssri_m]]); oad_v <- clean_var(wave_m[[var_other_ad_m]])
    valid <- !is.na(ssri_v) & !is.na(oad_v)
    n_ad <- sum((ssri_v[valid] == 1) | (oad_v[valid] == 1))
    sprintf("%d (%.1f%%)", n_ad, 100 * n_ad / sum(valid))
  } else "--"
  nesdo_6y_ad <- if (!is.null(var_ssri_e) && !is.null(var_other_ad_e)) {
    ssri_v <- clean_var(wave_e[[var_ssri_e]]); oad_v <- clean_var(wave_e[[var_other_ad_e]])
    valid <- !is.na(ssri_v) & !is.na(oad_v)
    n_ad <- sum((ssri_v[valid] == 1) | (oad_v[valid] == 1))
    sprintf("%d (%.1f%%)", n_ad, 100 * n_ad / sum(valid))
  } else "--"
  nesda_ad <- if ("eantidepressant_fr" %in% names(nesda_merged)) {
    v <- nesda_merged$eantidepressant_fr; v <- v[!is.na(v)]
    n_ad <- sum(v >= 1); sprintf("%d (%.1f%%)", n_ad, 100 * n_ad / length(v))
  } else "--"
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Any antidepressant, n (%)",
    `NESDO Baseline` = nesdo_bl_ad, `NESDO 2-Year` = nesdo_2y_ad,
    `NESDO 6-Year` = nesdo_6y_ad, `NESDA Wave E` = nesda_ad
  ))
}

# SSRI
{
  nesdo_bl_ssri <- if (!is.null(var_ssri)) {
    v <- clean_var(baseline[[var_ssri]]); v <- v[!is.na(v)]
    n_s <- sum(v == 1); sprintf("%d (%.1f%%)", n_s, 100 * n_s / length(v))
  } else "--"
  nesdo_2y_ssri <- if (!is.null(var_ssri_m)) {
    v <- clean_var(wave_m[[var_ssri_m]]); v <- v[!is.na(v)]
    n_s <- sum(v == 1); sprintf("%d (%.1f%%)", n_s, 100 * n_s / length(v))
  } else "--"
  nesdo_6y_ssri <- if (!is.null(var_ssri_e)) {
    v <- clean_var(wave_e[[var_ssri_e]]); v <- v[!is.na(v)]
    n_s <- sum(v == 1); sprintf("%d (%.1f%%)", n_s, 100 * n_s / length(v))
  } else "--"
  nesda_ssri <- if ("essri" %in% names(nesda_merged)) {
    v <- nesda_merged$essri; v <- v[!is.na(v)]
    n_s <- sum(v == 1); sprintf("%d (%.1f%%)", n_s, 100 * n_s / length(v))
  } else "--"
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  SSRI, n (%)",
    `NESDO Baseline` = nesdo_bl_ssri, `NESDO 2-Year` = nesdo_2y_ssri,
    `NESDO 6-Year` = nesdo_6y_ssri, `NESDA Wave E` = nesda_ssri
  ))
}

# Other antidepressant
{
  nesdo_bl_oad <- if (!is.null(var_other_ad)) {
    v <- clean_var(baseline[[var_other_ad]]); v <- v[!is.na(v)]
    n_o <- sum(v == 1); sprintf("%d (%.1f%%)", n_o, 100 * n_o / length(v))
  } else "--"
  nesdo_2y_oad <- if (!is.null(var_other_ad_m)) {
    v <- clean_var(wave_m[[var_other_ad_m]]); v <- v[!is.na(v)]
    n_o <- sum(v == 1); sprintf("%d (%.1f%%)", n_o, 100 * n_o / length(v))
  } else "--"
  nesdo_6y_oad <- if (!is.null(var_other_ad_e)) {
    v <- clean_var(wave_e[[var_other_ad_e]]); v <- v[!is.na(v)]
    n_o <- sum(v == 1); sprintf("%d (%.1f%%)", n_o, 100 * n_o / length(v))
  } else "--"
  nesda_oad <- if ("eother_ad" %in% names(nesda_merged)) {
    v <- nesda_merged$eother_ad; v <- v[!is.na(v)]
    n_o <- sum(v == 1); sprintf("%d (%.1f%%)", n_o, 100 * n_o / length(v))
  } else "--"
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Other antidepressant, n (%)",
    `NESDO Baseline` = nesdo_bl_oad, `NESDO 2-Year` = nesdo_2y_oad,
    `NESDO 6-Year` = nesdo_6y_oad, `NESDA Wave E` = nesda_oad
  ))
}

# Benzodiazepine
{
  nesdo_bl_bz <- if (!is.null(var_benzo)) {
    v <- baseline[[var_benzo]]; v <- v[!is.na(v) & v >= 0]
    n_b <- sum(v >= 1); sprintf("%d (%.1f%%)", n_b, 100 * n_b / length(v))
  } else "--"
  nesdo_2y_bz <- if (!is.null(var_benzo_m)) {
    v <- clean_var(wave_m[[var_benzo_m]]); v <- v[!is.na(v)]
    n_b <- sum(v >= 1); sprintf("%d (%.1f%%)", n_b, 100 * n_b / length(v))
  } else "--"
  nesdo_6y_bz <- if (!is.null(var_benzo_e)) {
    v <- clean_var(wave_e[[var_benzo_e]]); v <- v[!is.na(v)]
    n_b <- sum(v >= 1); sprintf("%d (%.1f%%)", n_b, 100 * n_b / length(v))
  } else "--"
  nesda_bz <- if ("ebenzo" %in% names(nesda_merged)) {
    v <- nesda_merged$ebenzo; v <- v[!is.na(v)]
    n_b <- sum(v >= 1); sprintf("%d (%.1f%%)", n_b, 100 * n_b / length(v))
  } else "--"
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Benzodiazepine, n (%)",
    `NESDO Baseline` = nesdo_bl_bz, `NESDO 2-Year` = nesdo_2y_bz,
    `NESDO 6-Year` = nesdo_6y_bz, `NESDA Wave E` = nesda_bz
  ))
}

# --- Health and genotype ---
# CRP, IL-6, and pain intensity were removed from this paper's Table 1
# (separate paper on inflammation/pain correlates of apathy).
table1 <- bind_rows(table1, tibble(
  Characteristic = "Health",
  `NESDO Baseline` = "", `NESDO 2-Year` = "", `NESDO 6-Year` = "", `NESDA Wave E` = ""
))

# BMI
if (!is.null(var_bmi)) {
  nesda_bmi <- if ("ebmi" %in% names(nesda_merged)) clean_var(nesda_merged$ebmi) else NULL
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  BMI (kg/m2), mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(clean_var(baseline[[var_bmi]])),
    `NESDO 2-Year` = "--", `NESDO 6-Year` = "--",
    `NESDA Wave E` = if (!is.null(nesda_bmi)) fmt_mean_sd(nesda_bmi) else "--"
  ))
}

# Chronic diseases
nesda_chronic <- if ("enumdisease" %in% names(nesda_merged)) clean_var(nesda_merged$enumdisease) else NULL
if (!is.null(var_chronic) || !is.null(nesda_chronic)) {
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Chronic diseases, mean (SD)",
    `NESDO Baseline` = if (!is.null(var_chronic)) fmt_mean_sd(clean_var(baseline[[var_chronic]])) else "--",
    `NESDO 2-Year` = "--", `NESDO 6-Year` = "--",
    `NESDA Wave E` = if (!is.null(nesda_chronic)) fmt_mean_sd(nesda_chronic) else "--"
  ))
}

# Glucose
if (!is.null(var_glucose)) {
  nesda_glucose <- if ("egluc_med" %in% names(nesda_merged)) clean_var(nesda_merged$egluc_med) else NULL
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  Fasting glucose (mmol/L), mean (SD)",
    `NESDO Baseline` = fmt_mean_sd(clean_var(baseline[[var_glucose]])),
    `NESDO 2-Year` = "--", `NESDO 6-Year` = "--",
    `NESDA Wave E` = if (!is.null(nesda_glucose)) fmt_mean_sd(nesda_glucose) else "--"
  ))
}

# ApoE
if (!is.null(var_apoe)) {
  apoe_vals <- baseline[[var_apoe]]
  e4_carriers <- sum(apoe_vals %in% c("E2/E4", "E3/E4", "E4/E4"), na.rm = TRUE)
  e4_total <- sum(grepl("^E[234]/E[234]$", apoe_vals))   # valid genotypes only (one record holds "OVER")
  # NESDA APOE
  nesda_apoe_str <- "--"
  if ("apoe_e4" %in% names(nesda_merged)) {
    nesda_e4 <- nesda_merged$apoe_e4[!is.na(nesda_merged$apoe_e4)]
    if (length(nesda_e4) > 0) {
      nesda_apoe_str <- sprintf("%d (%.1f%%)", sum(nesda_e4), 100 * mean(nesda_e4))
    }
  }
  table1 <- bind_rows(table1, tibble(
    Characteristic = "  ApoE e4 carrier, n (%)",
    `NESDO Baseline` = sprintf("%d (%.1f%%)", e4_carriers, 100 * e4_carriers / e4_total),
    `NESDO 2-Year` = "--", `NESDO 6-Year` = "--",
    `NESDA Wave E` = nesda_apoe_str
  ))
}

# Print and save Table 1
cat("\n")
print(table1, n = 50)

write_csv(table1, file.path(output_dir, "g3_demographics_01_table1_sample_characteristics.csv"))
cat("\nSaved:", file.path(output_dir, "g3_demographics_01_table1_sample_characteristics.csv"), "\n")

# ==============================================================================
# COMPUTE FACTOR SCORES (BASELINE)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("COMPUTING FACTOR SCORES\n")
cat(rep("=", 70), "\n", sep = "")

# Prepare baseline items with standardized names
item_data <- prepare_items(baseline, "AAss", "ABai", "aids")
factor_scores <- compute_all_factors(item_data)

cat("\nFactor score summary (Baseline):\n")
for (f in names(factor_items)) {
  if (f %in% names(factor_scores)) {
    vals <- factor_scores[[f]]
    cat(sprintf("  %s (%s): mean = %.2f, SD = %.2f, n = %d\n",
                f, factor_labels[f],
                mean(vals, na.rm = TRUE), sd(vals, na.rm = TRUE),
                sum(!is.na(vals))))
  }
}

# ==============================================================================
# GLM ANALYSIS: FACTOR SCORES ~ DEMOGRAPHICS + GENOTYPE
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("GLM ANALYSIS: FACTOR SCORES ~ DEMOGRAPHICS + GENOTYPE\n")
cat(rep("=", 70), "\n", sep = "")

# Build NESDO predictor dataset
nesdo_predictors <- tibble(pident = baseline$pident)

# Add available predictors
if ("age_computed" %in% names(baseline)) nesdo_predictors$age <- baseline$age_computed
if (!is.null(var_sex)) {
  nesdo_predictors$female <- ifelse(baseline[[var_sex]] == 2, 1L,
                              ifelse(baseline[[var_sex]] == 1, 0L, NA_integer_))
}
if (!is.null(var_edu)) nesdo_predictors$education <- clean_var(baseline[[var_edu]])
if (!is.null(var_crp)) {
  crp_raw <- clean_var(baseline[[var_crp]])
  nesdo_predictors$log_crp <- log(crp_raw + 0.01)  # Log-transform (right-skewed)
}
if (!is.null(var_il6)) {
  il6_raw <- clean_var(baseline[[var_il6]])
  nesdo_predictors$log_il6 <- log(il6_raw + 0.01)  # Log-transform
}
if (!is.null(var_bmi)) nesdo_predictors$bmi <- clean_var(baseline[[var_bmi]])
if (!is.null(var_glucose)) nesdo_predictors$glucose <- clean_var(baseline[[var_glucose]])
if (!is.null(var_apoe)) {
  apoe_vals <- baseline[[var_apoe]]
  nesdo_predictors$apoe_e4 <- case_when(
    apoe_vals %in% c("E2/E4", "E3/E4", "E4/E4") ~ 1L,
    apoe_vals %in% c("E2/E2", "E2/E3", "E3/E3") ~ 0L,
    TRUE ~ NA_integer_
  )
}

# MMSE (NESDO only - kept for NESDO-only sensitivity analysis)
if (!is.null(var_mmse)) nesdo_predictors$mmse <- clean_var(baseline[[var_mmse]])

# WHO-DAS domain scores stored separately (not in main GLM - construct overlap)
whodas_domain_vars <- c(
  "whodas_d1" = "astdom1",  # Cognition
  "whodas_d2" = "astdom2",  # Mobility
  "whodas_d3" = "astdom3",  # Self-care
  "whodas_d4" = "astdom4",  # Getting along
  "whodas_d5" = "astdom5",  # Household activities
  "whodas_d6" = "astdom6"   # Participation
)
whodas_data <- tibble(pident = baseline$pident)
for (dom_name in names(whodas_domain_vars)) {
  col <- whodas_domain_vars[dom_name]
  if (col %in% names(baseline)) {
    whodas_data[[dom_name]] <- clean_var(baseline[[col]])
  }
}

# Number of chronic diseases
if (!is.null(var_chronic)) nesdo_predictors$n_chronic <- clean_var(baseline[[var_chronic]])

# Pain intensity
if (!is.null(var_pain)) nesdo_predictors$pain <- clean_var(baseline[[var_pain]])

# Note: Antidepressant use excluded from this model - medication effects
# examined separately in p05 to avoid conditioning on treatment (collider bias).

# Add factor scores
nesdo_predictors <- bind_cols(nesdo_predictors, factor_scores)
nesdo_predictors$cohort <- "NESDO"

# --- Pool NESDO + NESDA predictors ---
cat("\n--- Pooling NESDO + NESDA predictor datasets ---\n")

# Align columns: use only shared predictors (drop mmse - NESDA doesn't have it)
shared_cols <- intersect(names(nesdo_predictors), names(nesda_predictors))
cat(sprintf("  Shared columns: %s\n", paste(shared_cols, collapse = ", ")))

predictors <- bind_rows(
  nesdo_predictors %>% select(all_of(shared_cols)),
  nesda_predictors %>% select(all_of(shared_cols))
)
cat(sprintf("  Pooled dataset: N = %d (NESDO = %d, NESDA = %d)\n",
            nrow(predictors), nrow(nesdo_predictors), nrow(nesda_predictors)))

# Determine available predictors for the GLM formula
# mmse dropped (NESDA doesn't have it); cohort added as covariate
available_predictors <- c()
predictor_names <- c("age", "female", "education", "bmi", "glucose", "apoe_e4", "n_chronic")
for (p in predictor_names) {
  if (p %in% names(predictors) && sum(!is.na(predictors[[p]])) > 30) {
    available_predictors <- c(available_predictors, p)
  }
}
# Always include cohort as covariate if pooled
if ("cohort" %in% names(predictors)) {
  predictors$cohort <- factor(predictors$cohort, levels = c("NESDO", "NESDA"))
  available_predictors <- c(available_predictors, "cohort")
}

cat("\nAvailable predictors:", paste(available_predictors, collapse = ", "), "\n")

# Standardize continuous predictors
predictors_z <- predictors
for (p in available_predictors) {
  if (!p %in% c("apoe_e4", "female", "antidepressant", "cohort")) {
    predictors_z[[p]] <- scale(predictors_z[[p]])[, 1]
  }
}

# Run GLMs for each factor
all_glm_results <- tibble()

if (length(available_predictors) >= 2) {
  formula_rhs <- paste(available_predictors, collapse = " + ")

  for (f_name in names(factor_items)) {
    if (!f_name %in% names(predictors_z)) next

    formula_str <- sprintf("%s ~ %s", f_name, formula_rhs)
    cat(sprintf("\n--- %s: %s ---\n", f_name, factor_labels[f_name]))

    glm_data <- predictors_z %>%
      select(all_of(c(f_name, available_predictors))) %>%
      filter(complete.cases(.))

    cat(sprintf("  N = %d (complete cases)\n", nrow(glm_data)))

    if (nrow(glm_data) < 30) {
      cat("  Skipping: too few complete cases\n")
      next
    }

    model <- lm(as.formula(formula_str), data = glm_data)
    model_summary <- summary(model)

    cat(sprintf("  R-squared = %.3f, Adj. R-squared = %.3f\n",
                model_summary$r.squared, model_summary$adj.r.squared))

    results <- tidy(model, conf.int = TRUE) %>%
      filter(term != "(Intercept)") %>%
      mutate(
        Factor = f_name,
        Factor_Label = factor_labels[f_name],
        N = nrow(glm_data),
        R_squared = model_summary$r.squared,
        significant = p.value < 0.05
      )

    # Print significant predictors
    sig <- results %>% filter(significant)
    if (nrow(sig) > 0) {
      for (i in 1:nrow(sig)) {
        cat(sprintf("  * %s: beta = %.3f, p = %.4f\n",
                    sig$term[i], sig$estimate[i], sig$p.value[i]))
      }
    } else {
      cat("  No significant predictors\n")
    }

    all_glm_results <- bind_rows(all_glm_results, results)
  }

  # Apply FDR (Benjamini-Hochberg) correction across all GLM tests
  all_glm_results <- all_glm_results %>%
    mutate(p_fdr = p.adjust(p.value, method = "BH"),
           significant_fdr = p_fdr < 0.05)

  # VIF checks for each factor model
  cat("\n--- VIF Checks ---\n")
  for (f_name in names(factor_items)) {
    if (!f_name %in% names(predictors_z)) next
    formula_str <- sprintf("%s ~ %s", f_name, formula_rhs)
    glm_data <- predictors_z %>%
      select(all_of(c(f_name, available_predictors))) %>%
      filter(complete.cases(.))
    if (nrow(glm_data) < 30) next
    model_vif <- lm(as.formula(formula_str), data = glm_data)
    vif_vals <- tryCatch(car::vif(model_vif), error = function(e) NULL)
    if (!is.null(vif_vals) && any(vif_vals > 5)) {
      cat(sprintf("  %s: WARNING - VIF > 5 for: %s\n", f_name,
                  paste(names(vif_vals[vif_vals > 5]), collapse = ", ")))
    }
  }

  # Residual normality check (representative model: F1)
  cat("\n--- Residual Normality (F1 representative model) ---\n")
  if ("F1" %in% names(predictors_z)) {
    f1_data <- predictors_z %>%
      select(all_of(c("F1", available_predictors))) %>%
      filter(complete.cases(.))
    if (nrow(f1_data) >= 30) {
      f1_model <- lm(as.formula(sprintf("F1 ~ %s", formula_rhs)), data = f1_data)
      resids <- residuals(f1_model)
      if (length(resids) > 5000) { set.seed(42); resids <- sample(resids, 5000) }
      sw <- shapiro.test(resids)
      cat(sprintf("  F1: W = %.4f, p = %.4f\n", sw$statistic, sw$p.value))
    }
  }

  # Save GLM results (now including FDR-corrected p-values)
  glm_output <- all_glm_results %>%
    select(Factor, Factor_Label, Predictor = term, Beta = estimate,
           SE = std.error, CI_lower = conf.low, CI_upper = conf.high,
           p_value = p.value, p_fdr, significant, significant_fdr, N, R_squared) %>%
    mutate(across(where(is.numeric), ~round(., 4)))

  write_csv(glm_output, file.path(output_dir, "g3_demographics_02_glm_factor_predictors.csv"))
  cat("\nSaved:", file.path(output_dir, "g3_demographics_02_glm_factor_predictors.csv"), "\n")
} else {
  cat("\nInsufficient predictors for GLM analysis.\n")
  cat("Available variables:", paste(names(predictors), collapse = ", "), "\n")
}

# ==============================================================================
# BIOMARKER x FACTOR HEATMAP
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("GENERATING BIOMARKER x FACTOR HEATMAP\n")
cat(rep("=", 70), "\n", sep = "")

if (nrow(all_glm_results) > 0) {
  # Filter to demographic / health predictors only (exclude cohort covariate)
  biomarker_preds <- c("age", "female", "education", "bmi", "glucose",
                       "apoe_e4", "n_chronic")
  predictor_labels <- c(
    "age" = "Age",
    "female" = "Female sex",
    "education" = "Education",
    "bmi" = "BMI",
    "glucose" = "Glucose",
    "apoe_e4" = "ApoE e4",
    "n_chronic" = "Chronic diseases"
  )

  heatmap_data <- all_glm_results %>%
    filter(term %in% biomarker_preds) %>%
    mutate(
      Predictor_Label = factor(predictor_labels[term],
                               levels = rev(c("Age", "Female sex", "Education",
                                              "BMI", "Chronic diseases",
                                              "Glucose", "ApoE e4"))),
      # Group factors by domain: SAS apathy, IDS depression, BAI anxiety, Mixed
      Factor_Label_short = factor(factor_labels[Factor],
        levels = c(factor_labels["F6"], factor_labels["F8"], factor_labels["F9"],
                   factor_labels["F1"],
                   factor_labels["F2"], factor_labels["F3"],
                   factor_labels["F5"], factor_labels["F7"],
                   factor_labels["F10"], factor_labels["F4"])),
      Sig = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01 ~ "**",
        p.value < 0.05 ~ "*",
        TRUE ~ ""
      )
    )

  if (nrow(heatmap_data) > 0) {
    # Factor domain grouping for x-axis colour coding
    factor_domain <- c(
      "F1" = "Depression", "F10" = "Depression",
      "F2" = "Anxiety", "F3" = "Anxiety", "F5" = "Anxiety", "F7" = "Anxiety",
      "F4" = "Mixed",
      "F6" = "Apathy", "F8" = "Apathy", "F9" = "Apathy"
    )
    domain_colours <- c(
      "Depression" = "#d73027",
      "Anxiety" = "#4575b4",
      "Mixed" = "#984ea3",
      "Apathy" = "#2ca02c"
    )

    # Build x-axis labels with factor number and short name
    factor_name_map <- c(
      "F1"  = "F1\nLow mood &\nanhedonia",
      "F10" = "F10\nSomatic\n(sleep)",
      "F2"  = "F2\nFear",
      "F3"  = "F3\nTremor",
      "F4"  = "F4\nFatigue",
      "F5"  = "F5\nAutonomic",
      "F7"  = "F7\nDizziness",
      "F6"  = "F6\nIndifference\n& inertia",
      "F8"  = "F8\nCognitive\napathy",
      "F9"  = "F9\nBehavioural\napathy"
    )
    factor_short <- setNames(
      paste0(names(factor_labels)),
      factor_labels
    )

    # p_fdr already exists in all_glm_results (and thus heatmap_data)
    heatmap_data <- heatmap_data %>%
      mutate(
        cell_label = sprintf("%.2f%s", estimate, Sig),
        is_sig = p.value < 0.05,
        is_fdr = p_fdr < 0.05
      )

    # Assign x-axis label colours based on domain
    x_levels <- levels(heatmap_data$Factor_Label_short)
    x_factor_ids <- factor_short[x_levels]
    x_colours <- domain_colours[factor_domain[x_factor_ids]]

    fig_heatmap <- heatmap_data %>%
      ggplot(aes(x = Factor_Label_short, y = Predictor_Label, fill = estimate)) +
      geom_tile(color = "white", linewidth = 0.7) +
      # Show text only for FDR-significant cells
      geom_text(data = . %>% filter(is_fdr),
                aes(label = cell_label),
                size = 3.3, fontface = "bold", color = "black") +
      scale_fill_gradient2(
        name = "Std. \u03b2",
        low = "#4575b4", mid = "white", high = "#d73027",
        midpoint = 0, limits = c(-0.3, 0.3), oob = scales::squish
      ) +
      scale_x_discrete(position = "top",
                       labels = function(x) factor_name_map[factor_short[x]]) +
      labs(
        title = "Demographic and health associations with factor scores (pooled NESDO + NESDA)",
        subtitle = expression(paste("Standardised ", beta,
          " from simultaneous GLMs, cohort as covariate | only FDR-significant shown ",
          "(*p<.05, **p<.01, ***p<.001)")),
        x = NULL, y = NULL
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 7.5, color = "gray30"),
        axis.text.x.top = element_text(size = 9, face = "bold",
                                        color = x_colours, lineheight = 1.1),
        axis.text.y = element_text(size = 10),
        panel.grid = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 9),
        legend.key.height = unit(1.5, "cm"),
        plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(15, 10, 10, 10)
      )

    ggsave(file.path(output_dir, "g3_demographics_fig1_biomarker_factor_heatmap.pdf"),
           plot = fig_heatmap, width = 10, height = 5,
           units = "in", dpi = config$figure_dpi)
    cat("Saved:", file.path(output_dir, "g3_demographics_fig1_biomarker_factor_heatmap.png"), "\n")
  }
}

# ==============================================================================
# WHO-DAS DOMAIN x FACTOR CORRELATION MATRIX (separate from main GLM)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("WHO-DAS DOMAIN x FACTOR CORRELATION MATRIX\n")
cat(rep("=", 70), "\n", sep = "")

whodas_domain_labels <- c(
  "whodas_d1" = "D1: Cognition",
  "whodas_d2" = "D2: Mobility",
  "whodas_d3" = "D3: Self-care",
  "whodas_d4" = "D4: Getting along",
  "whodas_d5" = "D5: Household",
  "whodas_d6" = "D6: Participation"
)

# Compute partial correlations (controlling for age, sex, education)
# WHO-DAS is NESDO-only, so use nesdo_predictors for covariates
whodas_factor_data <- bind_cols(
  whodas_data %>% select(-pident),
  factor_scores,
  nesdo_predictors %>% select(any_of(c("age", "female", "education")))
) %>%
  filter(complete.cases(.))

cat(sprintf("N = %d complete cases for WHO-DAS domain analysis\n", nrow(whodas_factor_data)))

whodas_cor_results <- tibble()
whodas_domains <- names(whodas_domain_labels)[names(whodas_domain_labels) %in% names(whodas_factor_data)]

for (dom in whodas_domains) {
  for (f_name in names(factor_items)) {
    if (!f_name %in% names(whodas_factor_data)) next

    # Partial correlation: regress both on covariates, correlate residuals
    covars <- "age + female + education"
    res_dom <- residuals(lm(as.formula(paste(dom, "~", covars)), data = whodas_factor_data))
    res_fac <- residuals(lm(as.formula(paste(f_name, "~", covars)), data = whodas_factor_data))
    ct <- cor.test(res_dom, res_fac)

    whodas_cor_results <- bind_rows(whodas_cor_results, tibble(
      Domain = dom,
      Domain_Label = whodas_domain_labels[dom],
      Factor = f_name,
      Factor_Label = factor_labels[f_name],
      r = ct$estimate,
      p_value = ct$p.value
    ))
  }
}

# FDR correction
whodas_cor_results <- whodas_cor_results %>%
  mutate(p_fdr = p.adjust(p_value, method = "BH"),
         Sig = case_when(
           p_fdr < 0.001 ~ "***",
           p_fdr < 0.01 ~ "**",
           p_fdr < 0.05 ~ "*",
           TRUE ~ ""
         ))

# Save CSV
write_csv(whodas_cor_results,
          file.path(output_dir, "g3_demographics_07_whodas_domain_factor_correlations.csv"))
cat("Saved:", file.path(output_dir, "g3_demographics_07_whodas_domain_factor_correlations.csv"), "\n")

# Plot heatmap
if (nrow(whodas_cor_results) > 0) {
  # Same factor ordering as main heatmap: IDS, BAI, Mixed, SAS
  whodas_cor_results <- whodas_cor_results %>%
    mutate(Factor_Label = factor(Factor_Label,
      levels = c(factor_labels["F1"], factor_labels["F10"],
                 factor_labels["F2"], factor_labels["F3"],
                 factor_labels["F4"],
                 factor_labels["F5"], factor_labels["F7"],
                 factor_labels["F6"], factor_labels["F8"], factor_labels["F9"])))

  fig_whodas <- whodas_cor_results %>%
    ggplot(aes(x = Factor_Label, y = Domain_Label, fill = r)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f%s", r, Sig),
                  fontface = ifelse(Sig != "", "bold", "plain")),
              size = 3.5, color = "black") +
    scale_fill_gradient2(
      name = "Partial r",
      low = "#4575b4", mid = "white", high = "#d73027",
      midpoint = 0
    ) +
    labs(
      title = "WHO-DAS domain associations with factor scores",
      subtitle = "Partial correlations controlling for age, sex, education | FDR-corrected *p<.05, **p<.01, ***p<.001",
      x = NULL, y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "gray40"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 10),
      panel.grid = element_blank(),
      legend.position = "right",
      plot.background = element_rect(fill = "white", color = NA)
    )

  ggsave(file.path(output_dir, "g3_demographics_fig4_whodas_domain_factor_matrix.pdf"),
         plot = fig_whodas, width = 10, height = 4.5,
         units = "in", dpi = config$figure_dpi)
  cat("Saved:", file.path(output_dir, "g3_demographics_fig4_whodas_domain_factor_matrix.png"), "\n")
}

# ==============================================================================
# MMSE SENSITIVITY ANALYSIS
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("MMSE SENSITIVITY ANALYSIS\n")
cat(rep("=", 70), "\n", sep = "")

if (!is.null(var_mmse)) {
  mmse_vals <- clean_var(baseline[[var_mmse]])
  n_total <- sum(!is.na(mmse_vals))
  n_below <- sum(mmse_vals < config$mmse_cutoff, na.rm = TRUE)
  n_above <- sum(mmse_vals >= config$mmse_cutoff, na.rm = TRUE)

  cat(sprintf("\nMMSE Distribution:\n"))
  cat(sprintf("  Total with MMSE data: %d\n", n_total))
  cat(sprintf("  MMSE >= %d: %d (%.1f%%)\n", config$mmse_cutoff, n_above,
              100 * n_above / n_total))
  cat(sprintf("  MMSE < %d: %d (%.1f%%)\n", config$mmse_cutoff, n_below,
              100 * n_below / n_total))

  if (n_below > 0) {
    cat(sprintf("\nMMSE scores in < %d group:\n", config$mmse_cutoff))
    below_scores <- mmse_vals[mmse_vals < config$mmse_cutoff & !is.na(mmse_vals)]
    cat(sprintf("  Range: %d - %d\n", min(below_scores), max(below_scores)))
    cat(sprintf("  Mean: %.1f\n", mean(below_scores)))
    print(table(below_scores))

    # Compare factor scores: MMSE < 24 vs >= 24
    cat(sprintf("\n--- Factor Score Comparison: MMSE < %d vs >= %d ---\n",
                config$mmse_cutoff, config$mmse_cutoff))

    mmse_group <- ifelse(mmse_vals < config$mmse_cutoff, "Below", "Normal")
    comparison_data <- bind_cols(
      tibble(mmse_group = mmse_group),
      factor_scores
    ) %>%
      filter(!is.na(mmse_group))

    sensitivity_results <- tibble()
    for (f_name in names(factor_items)) {
      if (!f_name %in% names(comparison_data)) next

      below <- comparison_data %>% filter(mmse_group == "Below") %>% pull(!!sym(f_name))
      normal <- comparison_data %>% filter(mmse_group == "Normal") %>% pull(!!sym(f_name))

      below <- below[!is.na(below)]
      normal <- normal[!is.na(normal)]

      if (length(below) >= 3 && length(normal) >= 3) {
        test <- wilcox.test(below, normal)
        sensitivity_results <- bind_rows(sensitivity_results, tibble(
          Factor = f_name,
          Factor_Label = factor_labels[f_name],
          N_below = length(below),
          Mean_below = mean(below),
          SD_below = sd(below),
          N_normal = length(normal),
          Mean_normal = mean(normal),
          SD_normal = sd(normal),
          Wilcoxon_p = test$p.value
        ))
        cat(sprintf("  %s: Below = %.2f (%.2f), Normal = %.2f (%.2f), p = %.4f\n",
                    f_name, mean(below), sd(below), mean(normal), sd(normal), test$p.value))
      }
    }

    if (nrow(sensitivity_results) > 0) {
      sensitivity_results <- sensitivity_results %>%
        mutate(across(where(is.numeric), ~round(., 4)))
      write_csv(sensitivity_results, file.path(output_dir, "g3_demographics_03_mmse_sensitivity.csv"))
      cat("\nSaved:", file.path(output_dir, "g3_demographics_03_mmse_sensitivity.csv"), "\n")
    }

    cat(sprintf("\n%d participants (%.1f%%) have MMSE < %d.\n",
                n_below, 100 * n_below / n_total, config$mmse_cutoff))
  } else {
    cat(sprintf("\nNo participants with MMSE < %d. No sensitivity analysis needed.\n",
                config$mmse_cutoff))
  }
} else {
  cat("\nMMSE variable not found. Cannot perform sensitivity analysis.\n")
}

# ==============================================================================
# SECTION B: NESDA DESCRIPTIVE PROFILING (WAVE E)
# ==============================================================================
#
# DATA LIMITATION:
#   NESDA DAP 2543 provides only derived scale scores, NOT individual item
#   responses. Factor scores cannot be computed from CFA.
#   Scale-level covariate correlations are used instead.
#
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION B: NESDA DESCRIPTIVE PROFILING (WAVE E)\n")
cat(rep("=", 70), "\n", sep = "")

# Load NESDA data
cat("\n--- Loading NESDA Data ---\n")

nesda_wave_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv", show_col_types = FALSE)
cat("NESDA Wave E:", nrow(nesda_wave_e), "participants,", ncol(nesda_wave_e), "variables\n")

nesda_baseline <- NULL
if (file.exists("../data_cleaned/nesda/b1_01_wave_A_baseline.csv")) {
  nesda_baseline <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
  cat("NESDA Baseline:", nrow(nesda_baseline), "participants\n")
}

# Build scale scores
cat("\n--- Building NESDA scale score dataset ---\n")

nesda_all_names <- names(nesda_wave_e)
nesda_scale_data <- tibble(pident = nesda_wave_e$pident)

if ("eassscal" %in% nesda_all_names) {
  nesda_scale_data$SAS_Total <- clean_var(nesda_wave_e$eassscal)
  cat("  Added: SAS_Total (eassscal)\n")
}
if ("easscut" %in% nesda_all_names) {
  nesda_scale_data$SAS_Clinical <- clean_var(nesda_wave_e$easscut)
  cat("  Added: SAS_Clinical (easscut)\n")
}
if ("ebaiscal" %in% nesda_all_names) {
  nesda_scale_data$BAI_Total <- clean_var(nesda_wave_e$ebaiscal)
  cat("  Added: BAI_Total (ebaiscal)\n")
}
if ("ebaisom" %in% nesda_all_names) {
  nesda_scale_data$BAI_Somatic <- clean_var(nesda_wave_e$ebaisom)
  cat("  Added: BAI_Somatic (ebaisom)\n")
}
if ("ebaisub" %in% nesda_all_names) {
  nesda_scale_data$BAI_Subjective <- clean_var(nesda_wave_e$ebaisub)
  cat("  Added: BAI_Subjective (ebaisub)\n")
}
if ("eids" %in% nesda_all_names) {
  nesda_scale_data$IDS_Total <- clean_var(nesda_wave_e$eids)
  cat("  Added: IDS_Total (eids)\n")
}
if ("eqids" %in% nesda_all_names) {
  nesda_scale_data$QIDS_Total <- clean_var(nesda_wave_e$eqids)
  cat("  Added: QIDS_Total (eqids)\n")
}
if ("eidsatyp" %in% nesda_all_names) {
  nesda_scale_data$IDS_Atypical <- clean_var(nesda_wave_e$eidsatyp)
  cat("  Added: IDS_Atypical (eidsatyp)\n")
}
if ("eidsmel" %in% nesda_all_names) {
  nesda_scale_data$IDS_Melancholic <- clean_var(nesda_wave_e$eidsmel)
  cat("  Added: IDS_Melancholic (eidsmel)\n")
}

nesda_scale_vars <- setdiff(names(nesda_scale_data), "pident")
cat("\nTotal NESDA scale variables:", length(nesda_scale_vars), "\n")

# Search for covariates
cat("\n--- Searching for NESDA covariates ---\n")

nesda_covariate_patterns <- list(
  age = c("^eleeftijd$", "^eage$", "^leeftijd$", "^Age$"),
  sex = c("^egeslacht$", "^esex$", "^geslacht$", "^Sexe$"),
  education = c("^eopleiding$", "^eeducation$", "^opleiding$"),
  bmi = c("^ebmi$"),
  crp = c("^eHSCRP$", "^ecrp$"),
  il6 = c("^eIL6$", "^eil6$"),
  glucose = c("^eglucose$"),
  smoking = c("^erook$"),
  alcohol = c("^ealcohol$")
)

nesda_found_covariates <- list()
for (cov_name in names(nesda_covariate_patterns)) {
  for (p in nesda_covariate_patterns[[cov_name]]) {
    matches <- grep(p, nesda_all_names, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) {
      nesda_found_covariates[[cov_name]] <- matches[1]
      cat(sprintf("  %s: found '%s'\n", cov_name, matches[1]))
      break
    }
  }
  if (is.null(nesda_found_covariates[[cov_name]])) {
    cat(sprintf("  %s: NOT FOUND\n", cov_name))
  }
}

# Check baseline for stable covariates
if (!is.null(nesda_baseline)) {
  nesda_baseline_cov_patterns <- list(
    age_bl = c("leeftijd", "age"),
    sex_bl = c("geslacht", "sex"),
    education_bl = c("opleiding", "education")
  )

  cat("\n  Baseline covariates:\n")
  for (cov_name in names(nesda_baseline_cov_patterns)) {
    for (p in nesda_baseline_cov_patterns[[cov_name]]) {
      matches <- grep(p, names(nesda_baseline), ignore.case = TRUE, value = TRUE)
      if (length(matches) > 0) {
        nesda_found_covariates[[cov_name]] <- matches[1]
        cat(sprintf("    %s: found '%s'\n", cov_name, matches[1]))
        break
      }
    }
  }
}

# Build covariate dataset
cat("\n--- Building NESDA covariate dataset ---\n")

nesda_cov_data <- nesda_scale_data

for (cov_name in names(nesda_found_covariates)) {
  var_name <- nesda_found_covariates[[cov_name]]

  if (var_name %in% names(nesda_wave_e)) {
    vals <- nesda_wave_e[[var_name]]
  } else if (!is.null(nesda_baseline) && var_name %in% names(nesda_baseline)) {
    bl_vals <- nesda_baseline %>% select(pident, !!sym(var_name))
    nesda_cov_data <- left_join(nesda_cov_data, bl_vals, by = "pident")
    vals <- nesda_cov_data[[var_name]]
  } else {
    next
  }

  if (is.numeric(vals)) {
    nesda_cov_data[[cov_name]] <- clean_var(vals)
    cat(sprintf("  Added covariate: %s (from %s)\n", cov_name, var_name))
  }
}

nesda_covariate_vars <- intersect(names(nesda_found_covariates), names(nesda_cov_data))
cat("Available NESDA covariates:", paste(nesda_covariate_vars, collapse = ", "), "\n")

# Sample demographics
cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("NESDA SAMPLE DEMOGRAPHICS (Wave E)\n")
cat(rep("=", 70), "\n", sep = "")

cat("  N:", nrow(nesda_cov_data), "\n")

if ("sex" %in% names(nesda_cov_data) || "sex_bl" %in% names(nesda_cov_data)) {
  nesda_sex_var <- if ("sex" %in% names(nesda_cov_data)) "sex" else "sex_bl"
  nesda_sex_tab <- table(nesda_cov_data[[nesda_sex_var]], useNA = "ifany")
  cat("  Sex:", paste(names(nesda_sex_tab), "=", nesda_sex_tab, collapse = ", "), "\n")
}

if ("age" %in% names(nesda_cov_data) || "age_bl" %in% names(nesda_cov_data)) {
  nesda_age_var <- if ("age" %in% names(nesda_cov_data)) "age" else "age_bl"
  nesda_age_vals <- nesda_cov_data[[nesda_age_var]]
  nesda_age_clean <- nesda_age_vals[!is.na(nesda_age_vals) & nesda_age_vals > 0]
  if (length(nesda_age_clean) > 0) {
    cat(sprintf("  Age: Mean=%.1f (SD=%.1f), Range=%.0f-%.0f\n",
                mean(nesda_age_clean), sd(nesda_age_clean),
                min(nesda_age_clean), max(nesda_age_clean)))
  }
}

if ("SAS_Total" %in% names(nesda_cov_data)) {
  nesda_sas <- nesda_cov_data$SAS_Total[!is.na(nesda_cov_data$SAS_Total)]
  cat(sprintf("  SAS Total: Mean=%.1f (SD=%.1f), N=%d\n",
              mean(nesda_sas), sd(nesda_sas), length(nesda_sas)))
  nesda_n_clinical <- sum(nesda_sas >= config$apathy_cutoff)
  cat(sprintf("  Clinical Apathy (>=%d): %d / %d (%.1f%%)\n",
              config$apathy_cutoff, nesda_n_clinical, length(nesda_sas),
              100 * nesda_n_clinical / length(nesda_sas)))
}

if ("BAI_Total" %in% names(nesda_cov_data)) {
  nesda_bai <- nesda_cov_data$BAI_Total[!is.na(nesda_cov_data$BAI_Total)]
  cat(sprintf("  BAI Total: Mean=%.1f (SD=%.1f), N=%d\n",
              mean(nesda_bai), sd(nesda_bai), length(nesda_bai)))
}

if ("IDS_Total" %in% names(nesda_cov_data)) {
  nesda_ids <- nesda_cov_data$IDS_Total[!is.na(nesda_cov_data$IDS_Total)]
  cat(sprintf("  IDS Total: Mean=%.1f (SD=%.1f), N=%d\n",
              mean(nesda_ids), sd(nesda_ids), length(nesda_ids)))
}

write_csv(nesda_cov_data, file.path(output_dir, "g3_demographics_04_nesda_sample_data.csv"))
cat("\nSaved:", file.path(output_dir, "g3_demographics_04_nesda_sample_data.csv"), "\n")

# Scale-Covariate Correlations
cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("NESDA SCALE-COVARIATE CORRELATIONS\n")
cat(rep("=", 70), "\n", sep = "")

if (length(nesda_covariate_vars) > 0 && length(nesda_scale_vars) > 0) {
  nesda_cor_data <- nesda_cov_data %>%
    select(all_of(c(nesda_scale_vars, nesda_covariate_vars))) %>%
    select(where(is.numeric))

  if (ncol(nesda_cor_data) > 1) {
    nesda_full_cor <- cor(nesda_cor_data, use = "pairwise.complete.obs")

    nesda_available_scales <- intersect(nesda_scale_vars, colnames(nesda_full_cor))
    nesda_available_covs <- intersect(nesda_covariate_vars, colnames(nesda_full_cor))

    if (length(nesda_available_scales) > 0 && length(nesda_available_covs) > 0) {
      nesda_scale_cov_cor <- nesda_full_cor[nesda_available_scales, nesda_available_covs,
                                             drop = FALSE]

      cat("\nScale-Covariate Correlations:\n")
      print(round(nesda_scale_cov_cor, 3))

      nesda_n_obs <- nrow(nesda_cor_data)
      nesda_cor_long <- as.data.frame(nesda_scale_cov_cor) %>%
        mutate(Scale = rownames(.)) %>%
        pivot_longer(cols = -Scale, names_to = "Covariate", values_to = "r") %>%
        mutate(
          t_stat = r * sqrt((nesda_n_obs - 2) / (1 - r^2)),
          p_value = 2 * pt(abs(t_stat), df = nesda_n_obs - 2, lower.tail = FALSE),
          sig = case_when(
            p_value < 0.001 ~ "***",
            p_value < 0.01 ~ "**",
            p_value < 0.05 ~ "*",
            TRUE ~ ""
          )
        )

      write_csv(nesda_cor_long, file.path(output_dir, "g3_demographics_05_nesda_covariate_correlations.csv"))
      cat("\nSaved:", file.path(output_dir, "g3_demographics_05_nesda_covariate_correlations.csv"), "\n")

      # FIGURE 2: NESDA Scale-Covariate Correlation Heatmap
      cat("\n=== Generating NESDA Figures ===\n")

      get_scale_category <- function(name) {
        if (grepl("SAS|Apathy", name)) return("Apathy")
        if (grepl("BAI", name)) return("BAI")
        if (grepl("IDS|QIDS", name)) return("IDS")
        return("Other")
      }

      nesda_heatmap_data <- nesda_cor_long %>%
        mutate(
          Scale = factor(Scale, levels = rev(nesda_available_scales)),
          label = sprintf("%.2f%s", r, sig)
        )

      nesda_heatmap_plot <- nesda_heatmap_data %>%
        ggplot(aes(x = Covariate, y = Scale, fill = r)) +
        geom_tile(color = "white", linewidth = 0.8) +
        geom_text(aes(label = label), size = 3.5, color = "black") +
        scale_fill_gradient2(
          name = "r",
          low = "#4575b4", mid = "white", high = "#d73027",
          midpoint = 0, limits = c(-0.5, 0.5)
        ) +
        labs(
          title = "Scale\u2013covariate correlations at NESDA Wave E",
          subtitle = sprintf("N = %d | * p<.05, ** p<.01, *** p<.001", nesda_n_obs),
          x = "Covariate", y = NULL
        ) +
        theme_minimal(base_size = 11) +
        theme(
          plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 9, color = "gray40"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          axis.text.y = element_text(size = 9),
          panel.grid = element_blank(),
          legend.position = "right",
          plot.background = element_rect(fill = "white", color = NA)
        )

      ggsave(file.path(output_dir, "g3_demographics_fig2_nesda_scale_covariate_heatmap.pdf"),
             plot = nesda_heatmap_plot, width = 10, height = 6,
             units = "in", dpi = config$figure_dpi)
      cat("Saved:", file.path(output_dir, "g3_demographics_fig2_nesda_scale_covariate_heatmap.png"), "\n")
    }
  }
} else {
  cat("Insufficient NESDA covariates for correlation analysis.\n")
}

# FIGURE 3: Scale Score Distributions - NESDA Wave E + NESDO Baseline
{
  # NESDA Wave E totals
  nesda_totals <- nesda_cov_data %>%
    select(any_of(c("SAS_Total", "IDS_Total", "BAI_Total"))) %>%
    pivot_longer(everything(), names_to = "Scale", values_to = "Score") %>%
    filter(!is.na(Score)) %>%
    mutate(Cohort = "NESDA Wave E")

  # NESDO baseline totals
  nesdo_totals_df <- tibble(
    SAS_Total = if (!is.null(var_apathy)) clean_var(baseline[[var_apathy]]) else NA_real_,
    IDS_Total = if (!is.null(var_ids)) clean_var(baseline[[var_ids]]) else NA_real_,
    BAI_Total = if (!is.null(var_bai)) clean_var(baseline[[var_bai]]) else NA_real_
  ) %>%
    pivot_longer(everything(), names_to = "Scale", values_to = "Score") %>%
    filter(!is.na(Score)) %>%
    mutate(Cohort = "NESDO baseline")

  combined_totals <- bind_rows(nesda_totals, nesdo_totals_df) %>%
    mutate(
      Scale = factor(Scale, levels = c("SAS_Total", "IDS_Total", "BAI_Total"),
                     labels = c("SAS total", "IDS total", "BAI total")),
      Cohort = factor(Cohort, levels = c("NESDO baseline", "NESDA Wave E")),
      Category = case_when(
        grepl("SAS", Scale) ~ "Apathy",
        grepl("IDS", Scale) ~ "IDS",
        grepl("BAI", Scale) ~ "BAI"
      )
    )

  n_nesda <- nesda_totals %>% filter(Scale == "SAS_Total") %>% nrow()
  n_nesdo <- nesdo_totals_df %>% filter(Scale == "SAS_Total") %>% nrow()

  nesda_dist_plot <- combined_totals %>%
    ggplot(aes(x = Score, y = after_stat(density), fill = Cohort)) +
    geom_histogram(bins = 30, alpha = 0.45, color = "white", linewidth = 0.2,
                   position = "identity") +
    geom_density(aes(y = after_stat(density), color = Cohort),
                 fill = NA, linewidth = 0.7) +
    facet_wrap(~ Scale, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = c("NESDO baseline" = "#E84855",
                                  "NESDA Wave E" = "#2E86AB")) +
    scale_color_manual(values = c("NESDO baseline" = "#E84855",
                                   "NESDA Wave E" = "#2E86AB")) +
    labs(
      title = "Scale score distributions \u2014 NESDO baseline & NESDA Wave E",
      subtitle = sprintf("NESDO baseline N = %d | NESDA Wave E N = %d",
                         n_nesdo, n_nesda),
      x = "Score", y = "Density", fill = "Cohort", color = "Cohort"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "gray40"),
      strip.text = element_text(face = "bold", size = 11),
      legend.position = "top",
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )

  ggsave(file.path(output_dir, "g3_demographics_fig3_nesda_scale_distributions.pdf"),
         plot = nesda_dist_plot, width = 10, height = 4,
         units = "in", dpi = config$figure_dpi)
  cat("Saved:", file.path(output_dir, "g3_demographics_fig3_nesda_scale_distributions.png"), "\n")
}
