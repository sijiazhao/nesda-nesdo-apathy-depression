# ==============================================================================
# extra_apoe_full_analysis.R
# APOE Genotype and Apathy: Combined NESDA + NESDO Analysis
# ==============================================================================
#
# Research questions:
#   A. Is APOE ε4 carrier status associated with apathy (total + SAS factors)?
#      Cross-sectional (both cohorts) and longitudinal (NESDA Wave A -> E)
#   B. Is there a ε4 allele dose effect (0, 1, 2 alleles)?
#   C. Is APOE ε2 carrier status associated with apathy (protective effect)?
#   D. Are APOE effects specific to SAS apathy factors (F6/F8/F9)?
#
# APOE genotyping:
#   NESDA: from SNP allele data in data_nesda_dap2543/apoe_DAP25-43_20260218/
#     - x1, x2 = rs429358 alleles (C = ε4 allele; T = ε2 or ε3 allele)
#     - x3, x4 = rs7412 alleles   (T = ε2 allele; C = ε3 or ε4 allele)
#     - Empty strings (n=530) = no DNA sample
#   NESDO: Genotype column in b1_01 (format "E3/E3", "E3/E4", etc.)
#          Mixed column also contains non-APOE SNP values; filter to APOE only
#
# SAS factor assignments from the EFA:
#   F6: Indifference & Inertia - items 09-14
#   F8: Cognitive Apathy        - items 01, 02, 06
#   F9: Behavioural Apathy - items 04, 05, 07
#
# Depends on:
#   ../data_nesda_dap2543/apoe_DAP25-43_20260218/apoe_DAP2543_20260218.sav
#   ../data_cleaned/nesdo/b1_01_wave_A_baseline.csv
#   ../data_cleaned/nesda/b1_01_wave_A_baseline.csv
#   ../data_cleaned/nesda/b1_05_wave_E_6year.csv
#
# Outputs:
#   outputs/extra/extra_apoe_01_apoe_genotypes.csv
#   outputs/extra/extra_apoe_02_e4_regression_results.csv
#   outputs/extra/extra_apoe_03_e4_dose_results.csv
#   outputs/extra/extra_apoe_04_e2_regression_results.csv
#   outputs/extra/extra_apoe_05_factor_results.csv
#   outputs/extra/extra_apoe_fig1_e4_forest.png
#   outputs/extra/extra_apoe_fig2_sas_by_genotype.png
#   outputs/extra/extra_apoe_fig3_factor_heatmap.png
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "broom", "haven", "patchwork")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs/extra"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

config <- list(figure_dpi = 300)

shared_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(color = "grey40", size = 9),
    panel.grid.minor = element_blank(),
    plot.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA)
  )

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

clean_var <- function(x) ifelse(is.numeric(x) & x < 0, NA_real_, as.numeric(x))

# Compute SAS factor scores from item columns
sas_factors <- function(df, prefix = "") {
  if (prefix == "") {
    items <- paste0("AAss", sprintf("%02d", 1:14))
  } else {
    items <- paste0(prefix, "ass", sprintf("%02d", 1:14))
  }
  get_item <- function(nm) {
    if (nm %in% names(df)) clean_var(df[[nm]]) else rep(NA_real_, nrow(df))
  }
  it <- lapply(items, get_item)   # unnamed list, index 1-14

  mat_f6 <- do.call(cbind, it[9:14])
  f6 <- rowMeans(mat_f6, na.rm = FALSE)
  f6 <- ifelse(rowSums(!is.na(mat_f6)) >= 4, f6, NA_real_)

  mat_f8 <- do.call(cbind, it[c(1, 2, 6)])
  f8 <- rowMeans(mat_f8, na.rm = FALSE)
  f8 <- ifelse(rowSums(!is.na(mat_f8)) >= 2, f8, NA_real_)

  mat_f9 <- do.call(cbind, it[c(4, 5, 7)])
  f9 <- rowMeans(mat_f9, na.rm = FALSE)
  f9 <- ifelse(rowSums(!is.na(mat_f9)) >= 2, f9, NA_real_)

  sas_col <- if (prefix == "") "aAssscal" else paste0(prefix, "assscal")
  tibble(
    pident         = df$pident,
    sas_total      = if (sas_col %in% names(df)) clean_var(df[[sas_col]]) else NA_real_,
    f6_emotional   = f6,
    f8_cognitive   = f8,
    f9_behavioural = f9
  )
}

# Standardised regression helper
run_model <- function(data, outcome, predictor, covars, label) {
  vars <- c(outcome, predictor, covars)
  df <- data %>%
    select(all_of(vars)) %>%
    drop_na() %>%
    mutate(across(all_of(vars), ~ scale(.)[, 1], .names = "{.col}_z"))
  fmla_z <- as.formula(paste0(outcome, "_z ~ ",
    paste(paste0(c(predictor, covars), "_z"), collapse = " + ")))
  m <- lm(fmla_z, data = df)
  tidy(m, conf.int = TRUE) %>%
    filter(term == paste0(predictor, "_z")) %>%
    mutate(model = label, n = nrow(df))
}

# Linear model for binary predictor (0/1 coded, not scaled)
run_model_binary <- function(data, outcome, predictor, covars, label) {
  vars <- c(outcome, predictor, covars)
  df <- data %>%
    select(all_of(vars)) %>%
    drop_na() %>%
    mutate(across(all_of(c(outcome, covars)), ~ scale(.)[, 1], .names = "{.col}_z"))
  fmla_z <- as.formula(paste0(outcome, "_z ~ ",
    predictor, " + ",
    paste(paste0(covars, "_z"), collapse = " + ")))
  m <- lm(fmla_z, data = df)
  tidy(m, conf.int = TRUE) %>%
    filter(term == predictor) %>%
    mutate(model = label, n = nrow(df))
}

# ==============================================================================
# LOAD AND DERIVE APOE GENOTYPES - NESDA
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("DERIVING APOE GENOTYPES - NESDA\n")
cat(rep("=", 70), "\n", sep = "")

apoe_raw <- read_sav(
  "../data_nesda_dap2543/apoe_DAP25-43_20260218/apoe_DAP2543_20260218.sav"
)
cat(sprintf("NESDA APOE file: %d rows loaded\n", nrow(apoe_raw)))

# Filter to valid allele data (non-empty strings)
apoe_nesda <- apoe_raw %>%
  filter(x1 %in% c("C", "T") & x2 %in% c("C", "T") &
         x3 %in% c("C", "T") & x4 %in% c("C", "T")) %>%
  mutate(
    # ε4 allele = C at rs429358 (x1/x2); ε2 allele = T at rs7412 (x3/x4)
    e4_count = (x1 == "C") + (x2 == "C"),
    e2_count = (x3 == "T") + (x4 == "T"),
    e3_count = 2L - e4_count - e2_count,
    # Genotype label
    genotype = case_when(
      e4_count == 2                   ~ "e4/e4",
      e4_count == 1 & e2_count == 1   ~ "e2/e4",
      e4_count == 1 & e2_count == 0   ~ "e3/e4",
      e4_count == 0 & e2_count == 0   ~ "e3/e3",
      e4_count == 0 & e2_count == 1   ~ "e2/e3",
      e4_count == 0 & e2_count == 2   ~ "e2/e2",
      TRUE ~ NA_character_
    ),
    e4_carrier = as.integer(e4_count >= 1),
    e2_carrier = as.integer(e2_count >= 1),
    cohort = "NESDA"
  ) %>%
  select(pident, cohort, genotype, e4_count, e4_carrier, e2_count, e2_carrier)

cat(sprintf("NESDA valid genotypes: %d / %d\n", nrow(apoe_nesda), nrow(apoe_raw)))
cat("Genotype distribution (NESDA):\n")
print(table(apoe_nesda$genotype))
cat(sprintf("E4 carriers: %d (%.1f%%)\n",
            sum(apoe_nesda$e4_carrier), 100 * mean(apoe_nesda$e4_carrier)))
cat(sprintf("E2 carriers: %d (%.1f%%)\n",
            sum(apoe_nesda$e2_carrier), 100 * mean(apoe_nesda$e2_carrier)))

# ==============================================================================
# LOAD AND PARSE APOE GENOTYPES - NESDO
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("PARSING APOE GENOTYPES - NESDO\n")
cat(rep("=", 70), "\n", sep = "")

nesdo_bl <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)
cat(sprintf("NESDO baseline loaded: %d rows\n", nrow(nesdo_bl)))

# Genotype column contains APOE genotypes plus other SNP data
# Valid APOE patterns: E2/E2, E2/E3, E2/E4, E3/E3, E3/E4, E4/E4
apoe_pattern <- "^E[234]/E[234]$"

# Find Genotype column (may vary in case/name)
geno_col <- grep("genotype", names(nesdo_bl), value = TRUE, ignore.case = TRUE)[1]
cat(sprintf("Using genotype column: '%s'\n", geno_col))

apoe_nesdo <- nesdo_bl %>%
  transmute(
    pident,
    raw_geno = .data[[geno_col]]
  ) %>%
  mutate(
    genotype = case_when(
      grepl(apoe_pattern, raw_geno, ignore.case = TRUE) ~
        tolower(gsub("E", "e", raw_geno)),   # normalise to "e3/e4" etc.
      TRUE ~ NA_character_
    ),
    # Sort alleles so minor first (e.g., "e4/e3" -> "e3/e4") for consistency
    genotype = sapply(genotype, function(g) {
      if (is.na(g)) return(NA_character_)
      parts <- sort(strsplit(g, "/")[[1]])
      paste(parts, collapse = "/")
    }),
    e4_count  = (grepl("e4", genotype) + grepl("e4/e4", genotype)) %>%
      as.integer(),
    e4_carrier = as.integer(grepl("e4", genotype) & !is.na(genotype)),
    e2_count  = (grepl("e2", genotype) + grepl("e2/e2", genotype)) %>%
      as.integer(),
    e2_carrier = as.integer(grepl("e2", genotype) & !is.na(genotype)),
    cohort = "NESDO"
  ) %>%
  filter(!is.na(genotype)) %>%
  select(pident, cohort, genotype, e4_count, e4_carrier, e2_count, e2_carrier)

cat(sprintf("NESDO valid APOE genotypes: %d / %d\n", nrow(apoe_nesdo), nrow(nesdo_bl)))
cat("Genotype distribution (NESDO):\n")
print(table(apoe_nesdo$genotype))
cat(sprintf("E4 carriers: %d (%.1f%%)\n",
            sum(apoe_nesdo$e4_carrier), 100 * mean(apoe_nesdo$e4_carrier)))

# Save genotype summary
apoe_combined_geno <- bind_rows(apoe_nesda, apoe_nesdo)
write_csv(apoe_combined_geno, file.path(output_dir, "extra_apoe_01_apoe_genotypes.csv"))
cat("\nSaved: outputs/extra/extra_apoe_01_apoe_genotypes.csv\n")

# ==============================================================================
# BUILD ANALYSIS DATASETS
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("BUILDING ANALYSIS DATASETS\n")
cat(rep("=", 70), "\n", sep = "")

# --- NESDO: cross-sectional ---
nesdo_sas  <- sas_factors(nesdo_bl, prefix = "")
nesdo_data <- nesdo_bl %>%
  transmute(
    pident,
    age     = as.numeric(difftime(as.Date(Amat_dat), as.Date(Gebdat),
                                  units = "days")) / 365.25,
    ids_sev = clean_var(aidssev),
    sas_total = clean_var(aAssscal)
  ) %>%
  left_join(nesdo_sas %>% select(pident, f6_emotional, f8_cognitive, f9_behavioural),
            by = "pident") %>%
  inner_join(apoe_nesdo, by = "pident")   # inner join keeps only genotyped

cat(sprintf("NESDO analysis dataset: %d with valid genotype\n", nrow(nesdo_data)))
cat(sprintf("  Complete (genotype + SAS + IDS): %d\n",
            sum(complete.cases(nesdo_data %>% select(e4_carrier, sas_total, ids_sev)))))

# --- NESDA: load waves ---
nesda_a <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv",
                    show_col_types = FALSE)
nesda_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",
                    show_col_types = FALSE)

nesda_e_sas <- sas_factors(nesda_e, prefix = "e")

# NESDA longitudinal: Wave A covariates + APOE -> Wave E SAS
nesda_long <- nesda_a %>%
  transmute(
    pident,
    age_a   = clean_var(Age),
    sex     = clean_var(Sexe),    # 1=Male, 2=Female
    ids_sev_a = clean_var(aidssev)
  ) %>%
  left_join(apoe_nesda, by = "pident") %>%
  left_join(
    nesda_e %>%
      transmute(pident, sas_e = clean_var(eassscal), ids_sev_e = clean_var(eidssev)),
    by = "pident"
  ) %>%
  left_join(nesda_e_sas %>%
              rename(f6_e = f6_emotional, f8_e = f8_cognitive, f9_e = f9_behavioural) %>%
              select(pident, f6_e, f8_e, f9_e),
            by = "pident") %>%
  filter(!is.na(genotype))

cat(sprintf("\nNESDA longitudinal: %d genotyped at Wave A, %d also have SAS at Wave E\n",
            nrow(nesda_long), sum(!is.na(nesda_long$sas_e))))

# NESDA cross-sectional Wave E: Wave E SAS + APOE
nesda_cs <- nesda_a %>%
  transmute(pident, age_a = clean_var(Age), sex = clean_var(Sexe)) %>%
  left_join(apoe_nesda, by = "pident") %>%
  left_join(
    nesda_e %>%
      transmute(pident, sas_e = clean_var(eassscal), ids_sev_e = clean_var(eidssev)),
    by = "pident"
  ) %>%
  left_join(nesda_e_sas %>%
              rename(f6_e = f6_emotional, f8_e = f8_cognitive, f9_e = f9_behavioural) %>%
              select(pident, f6_e, f8_e, f9_e),
            by = "pident") %>%
  filter(!is.na(genotype))

cat(sprintf("NESDA cross-sectional (Wave E): %d genotyped, %d with SAS\n",
            nrow(nesda_cs), sum(!is.na(nesda_cs$sas_e))))

# ==============================================================================
# SECTION A: APOE ε4 CARRIER -> APATHY (CROSS-SECTIONAL + LONGITUDINAL)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION A: APOE ε4 CARRIER -> APATHY\n")
cat(rep("=", 70), "\n", sep = "")

# Run binary (E4 carrier = 0/1) models with standardised outcome + covars
run_e4 <- function(data, outcome, covars, label) {
  run_model_binary(data, outcome, "e4_carrier", covars, label)
}

cat("\n--- NESDO: E4 carrier -> SAS (cross-sectional, adj. age + IDS) ---\n")
res_nesdo_cs <- run_e4(nesdo_data, "sas_total", c("age", "ids_sev"),
                       "NESDO baseline (cross-sectional)")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            res_nesdo_cs$estimate, res_nesdo_cs$conf.low,
            res_nesdo_cs$conf.high, res_nesdo_cs$p.value, res_nesdo_cs$n))

cat("\n--- NESDA longitudinal: E4 carrier (Wave A) -> SAS (Wave E, 6 yr) ---\n")
res_nesda_long <- run_e4(nesda_long, "sas_e", c("age_a", "sex", "ids_sev_a"),
                          "NESDA Wave A → Wave E (6 yr)")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            res_nesda_long$estimate, res_nesda_long$conf.low,
            res_nesda_long$conf.high, res_nesda_long$p.value, res_nesda_long$n))

cat("\n--- NESDA cross-sectional: E4 carrier -> Wave E SAS ---\n")
res_nesda_cs <- run_e4(nesda_cs, "sas_e", c("age_a", "sex", "ids_sev_e"),
                        "NESDA Wave E (cross-sectional)")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            res_nesda_cs$estimate, res_nesda_cs$conf.low,
            res_nesda_cs$conf.high, res_nesda_cs$p.value, res_nesda_cs$n))

# Combine and FDR-correct
e4_results <- bind_rows(res_nesdo_cs, res_nesda_long, res_nesda_cs) %>%
  mutate(
    cohort    = c("NESDO", "NESDA", "NESDA"),
    design    = c("Cross-sectional", "Longitudinal 6yr", "Cross-sectional"),
    predictor = "E4 carrier",
    p_fdr     = p.adjust(p.value, method = "BH")
  ) %>%
  select(model, cohort, design, predictor, estimate, std.error,
         conf.low, conf.high, p.value, p_fdr, n)

write_csv(e4_results, file.path(output_dir, "extra_apoe_02_e4_regression_results.csv"))
cat("\nSaved: outputs/extra/extra_apoe_02_e4_regression_results.csv\n")

# ==============================================================================
# SECTION B: ε4 ALLELE DOSE EFFECT (0, 1, 2 ALLELES)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION B: ε4 ALLELE DOSE EFFECT\n")
cat(rep("=", 70), "\n", sep = "")

run_dose <- function(data, outcome, covars, label) {
  run_model_binary(data, outcome, "e4_count", covars, label)
}

cat("\n--- NESDO: ε4 count (0,1,2) -> SAS ---\n")
dose_nesdo <- run_dose(nesdo_data, "sas_total", c("age", "ids_sev"), "NESDO")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            dose_nesdo$estimate, dose_nesdo$conf.low,
            dose_nesdo$conf.high, dose_nesdo$p.value, dose_nesdo$n))

cat("\n--- NESDA longitudinal: ε4 count -> Wave E SAS ---\n")
dose_nesda_long <- run_dose(nesda_long, "sas_e", c("age_a", "sex", "ids_sev_a"),
                             "NESDA Wave A → E")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            dose_nesda_long$estimate, dose_nesda_long$conf.low,
            dose_nesda_long$conf.high, dose_nesda_long$p.value, dose_nesda_long$n))

cat("\n--- NESDA cross-sectional: ε4 count -> Wave E SAS ---\n")
dose_nesda_cs <- run_dose(nesda_cs, "sas_e", c("age_a", "sex", "ids_sev_e"),
                           "NESDA Wave E")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            dose_nesda_cs$estimate, dose_nesda_cs$conf.low,
            dose_nesda_cs$conf.high, dose_nesda_cs$p.value, dose_nesda_cs$n))

# Print genotype means as dose check
cat("\n--- SAS by ε4 allele count (NESDA Wave E) ---\n")
nesda_cs %>%
  filter(!is.na(sas_e)) %>%
  group_by(e4_count) %>%
  summarise(n = n(), mean_sas = round(mean(sas_e, na.rm = TRUE), 2),
            sd_sas = round(sd(sas_e, na.rm = TRUE), 2)) %>%
  print()

dose_results <- bind_rows(dose_nesdo, dose_nesda_long, dose_nesda_cs) %>%
  mutate(
    cohort = c("NESDO", "NESDA", "NESDA"),
    predictor = "e4 allele count",
    p_fdr = p.adjust(p.value, method = "BH")
  )

write_csv(dose_results, file.path(output_dir, "extra_apoe_03_e4_dose_results.csv"))
cat("\nSaved: outputs/extra/extra_apoe_03_e4_dose_results.csv\n")

# ==============================================================================
# SECTION C: APOE ε2 CARRIER -> APATHY (PROTECTIVE EFFECT?)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION C: APOE ε2 CARRIER -> APATHY\n")
cat(rep("=", 70), "\n", sep = "")

run_e2 <- function(data, outcome, covars, label) {
  run_model_binary(data, outcome, "e2_carrier", covars, label)
}

cat("\n--- NESDO: E2 carrier -> SAS ---\n")
res_e2_nesdo <- run_e2(nesdo_data, "sas_total", c("age", "ids_sev"), "NESDO baseline")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            res_e2_nesdo$estimate, res_e2_nesdo$conf.low,
            res_e2_nesdo$conf.high, res_e2_nesdo$p.value, res_e2_nesdo$n))

cat("\n--- NESDA longitudinal: E2 carrier -> Wave E SAS ---\n")
res_e2_nesda_long <- run_e2(nesda_long, "sas_e", c("age_a", "sex", "ids_sev_a"),
                              "NESDA Wave A → E")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            res_e2_nesda_long$estimate, res_e2_nesda_long$conf.low,
            res_e2_nesda_long$conf.high, res_e2_nesda_long$p.value, res_e2_nesda_long$n))

cat("\n--- NESDA cross-sectional: E2 carrier -> Wave E SAS ---\n")
res_e2_nesda_cs <- run_e2(nesda_cs, "sas_e", c("age_a", "sex", "ids_sev_e"),
                            "NESDA Wave E")
cat(sprintf("  β=%.3f [%.3f, %.3f], p=%.4f, n=%d\n",
            res_e2_nesda_cs$estimate, res_e2_nesda_cs$conf.low,
            res_e2_nesda_cs$conf.high, res_e2_nesda_cs$p.value, res_e2_nesda_cs$n))

e2_results <- bind_rows(res_e2_nesdo, res_e2_nesda_long, res_e2_nesda_cs) %>%
  mutate(
    cohort = c("NESDO", "NESDA", "NESDA"),
    predictor = "E2 carrier",
    p_fdr = p.adjust(p.value, method = "BH")
  )

write_csv(e2_results, file.path(output_dir, "extra_apoe_04_e2_regression_results.csv"))
cat("\nSaved: outputs/extra/extra_apoe_04_e2_regression_results.csv\n")

# ==============================================================================
# SECTION D: APOE ε4 × SAS FACTOR ANALYSIS
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION D: APOE ε4 CARRIER × SAS FACTOR ANALYSIS\n")
cat(rep("=", 70), "\n", sep = "")

factors      <- c(sas_total = "SAS total", f6_emotional = "F6: Indifference & inertia",
                  f8_cognitive = "F8: Cognitive apathy",
                  f9_behavioural = "F9: Behavioural apathy")
factors_e    <- c(sas_e = "SAS total", f6_e = "F6: Indifference & inertia",
                  f8_e = "F8: Cognitive apathy", f9_e = "F9: Behavioural apathy")

run_factor_models <- function(data, outcome_map, covar_cols, model_label, cohort_label) {
  map_dfr(names(outcome_map), function(out_col) {
    if (!out_col %in% names(data)) return(NULL)
    res <- run_model_binary(data, out_col, "e4_carrier", covar_cols, model_label)
    res %>% mutate(factor_col = out_col,
                   factor_label = outcome_map[out_col],
                   cohort = cohort_label)
  })
}

cat("\n--- NESDO: E4 carrier -> each SAS factor ---\n")
fac_nesdo <- run_factor_models(nesdo_data, factors,
                                c("age", "ids_sev"), "NESDO baseline", "NESDO")
print(fac_nesdo %>%
        select(factor_label, estimate, conf.low, conf.high, p.value) %>%
        mutate(across(where(is.numeric), ~ round(., 3))) %>%
        as.data.frame())

cat("\n--- NESDA longitudinal: E4 carrier -> each SAS factor (Wave E) ---\n")
fac_nesda_long <- run_factor_models(nesda_long, factors_e,
                                     c("age_a", "sex", "ids_sev_a"),
                                     "NESDA Wave A → E", "NESDA")
print(fac_nesda_long %>%
        select(factor_label, estimate, conf.low, conf.high, p.value) %>%
        mutate(across(where(is.numeric), ~ round(., 3))) %>%
        as.data.frame())

cat("\n--- NESDA cross-sectional: E4 carrier -> each SAS factor (Wave E) ---\n")
fac_nesda_cs <- run_factor_models(nesda_cs, factors_e,
                                   c("age_a", "sex", "ids_sev_e"),
                                   "NESDA Wave E", "NESDA")
print(fac_nesda_cs %>%
        select(factor_label, estimate, conf.low, conf.high, p.value) %>%
        mutate(across(where(is.numeric), ~ round(., 3))) %>%
        as.data.frame())

factor_results <- bind_rows(fac_nesdo, fac_nesda_long, fac_nesda_cs) %>%
  group_by(model) %>%
  mutate(p_fdr = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  select(model, cohort, factor_col, factor_label, estimate, std.error,
         conf.low, conf.high, p.value, p_fdr, n)

write_csv(factor_results, file.path(output_dir, "extra_apoe_05_factor_results.csv"))
cat("\nSaved: outputs/extra/extra_apoe_05_factor_results.csv\n")

# ==============================================================================
# FIGURE 1: FOREST PLOT - E4 CARRIER × APATHY ACROSS MODELS
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("GENERATING FIGURES\n")
cat(rep("=", 70), "\n", sep = "")

# Combine E4 total-SAS and factor results for a single forest plot
# Use total SAS only for the main E4 forest
fig1_data <- e4_results %>%
  mutate(
    model_short = factor(model, levels = rev(c(
      "NESDO baseline (cross-sectional)",
      "NESDA Wave A → Wave E (6 yr)",
      "NESDA Wave E (cross-sectional)"
    ))),
    sig_label = case_when(
      p_fdr < 0.001 ~ "***",
      p_fdr < 0.01  ~ "**",
      p_fdr < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

fig1 <- ggplot(fig1_data,
               aes(x = estimate, y = model_short,
                   xmin = conf.low, xmax = conf.high,
                   color = cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high),
                height = 0.2, linewidth = 0.8, orientation = "y") +
  geom_point(size = 3.5) +
  geom_text(aes(x = conf.high + 0.01, label = sig_label),
            hjust = 0, size = 4, color = "black") +
  scale_color_manual(values = c("NESDO" = "#2E86AB", "NESDA" = "#E84855"),
                     name = NULL) +
  labs(
    title = "APOE ε4 carrier status and apathy: no consistent association",
    subtitle = "β (95% CI) for E4 carrier vs non-carrier, outcome = SAS total (std.) | FDR corrected",
    x = "β (SD units, apathy outcome standardised)",
    y = NULL
  ) +
  shared_theme +
  theme(legend.position = "right")

ggsave(file.path(output_dir, "extra_apoe_fig1_e4_forest.png"),
       fig1, width = 9, height = 4, dpi = config$figure_dpi)
cat("Saved: outputs/extra/extra_apoe_fig1_e4_forest.png\n")

# ==============================================================================
# FIGURE 2: SAS BY APOE GENOTYPE GROUP (NESDA WAVE E)
# ==============================================================================

# Compute SAS by genotype group in NESDA and NESDO
genotype_order <- c("e2/e2", "e2/e3", "e3/e3", "e2/e4", "e3/e4", "e4/e4")
genotype_labels <- c("e2/e2", "e2/e3", "e3/e3\n(reference)",
                     "e2/e4", "e3/e4", "e4/e4")

fig2_data <- bind_rows(
  nesda_cs %>%
    filter(!is.na(sas_e) & !is.na(genotype)) %>%
    transmute(pident, cohort = "NESDA Wave E", sas = sas_e, genotype),
  nesdo_data %>%
    filter(!is.na(sas_total) & !is.na(genotype)) %>%
    transmute(pident, cohort = "NESDO baseline", sas = sas_total, genotype)
) %>%
  mutate(
    genotype = factor(genotype, levels = genotype_order),
    e4_group = case_when(
      genotype %in% c("e4/e4", "e3/e4", "e2/e4") ~ "E4 carrier",
      TRUE ~ "Non-E4"
    )
  ) %>%
  filter(!is.na(genotype))

# Summary stats for annotation
geno_summary <- fig2_data %>%
  group_by(cohort, genotype) %>%
  summarise(n = n(), mean_sas = mean(sas, na.rm = TRUE), .groups = "drop")

fig2 <- ggplot(fig2_data, aes(x = genotype, y = sas, fill = e4_group)) +
  geom_violin(alpha = 0.5, width = 0.8, trim = FALSE) +
  geom_boxplot(width = 0.2, outlier.size = 0.5, color = "grey30", alpha = 0.8) +
  geom_text(data = geno_summary,
            aes(x = genotype, y = -1.5, label = paste0("n=", n)),
            size = 2.5, color = "grey40", inherit.aes = FALSE) +
  scale_fill_manual(values = c("E4 carrier" = "#E84855", "Non-E4" = "#2E86AB"),
                    name = NULL) +
  facet_wrap(~ cohort, scales = "free_y", ncol = 1) +
  labs(
    title = "Starkstein apathy score by APOE genotype",
    subtitle = "Violin + box plot | n per group below axis",
    x = "APOE genotype", y = "SAS total score"
  ) +
  shared_theme +
  theme(
    axis.text.x = element_text(size = 9),
    legend.position = "top",
    panel.grid.major.x = element_blank()
  )

ggsave(file.path(output_dir, "extra_apoe_fig2_sas_by_genotype.png"),
       fig2, width = 9, height = 7, dpi = config$figure_dpi)
cat("Saved: outputs/extra/extra_apoe_fig2_sas_by_genotype.png\n")

# ==============================================================================
# FIGURE 3: E4 CARRIER × SAS FACTOR HEATMAP
# ==============================================================================

fig3_data <- factor_results %>%
  mutate(
    factor_label = factor(factor_label,
                          levels = c("SAS total", "F6: Indifference & inertia",
                                     "F8: Cognitive apathy",
                                     "F9: Behavioural apathy")),
    model_short = case_when(
      grepl("NESDO", model)     ~ "NESDO\nbaseline",
      grepl("Wave A", model)    ~ "NESDA\nWave A → E",
      grepl("Wave E", model)    ~ "NESDA\nWave E",
      TRUE ~ model
    ),
    model_short = factor(model_short,
                         levels = c("NESDO\nbaseline",
                                    "NESDA\nWave A → E",
                                    "NESDA\nWave E")),
    sig_label = case_when(
      p_fdr < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

fig3 <- ggplot(fig3_data,
               aes(x = model_short, y = fct_rev(factor_label), fill = estimate)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f%s", estimate, sig_label)),
            size = 3.5, color = "black") +
  scale_fill_gradient2(low = "#2E86AB", mid = "white", high = "#E84855",
                       midpoint = 0, limits = c(-0.2, 0.2),
                       name = "β") +
  labs(
    title = "APOE ε4 carrier and SAS apathy factors",
    subtitle = "Standardised β (outcome), E4 vs non-E4 | * FDR < 0.05",
    x = NULL, y = NULL
  ) +
  shared_theme +
  theme(
    axis.text.x = element_text(size = 9),
    panel.grid  = element_blank()
  )

ggsave(file.path(output_dir, "extra_apoe_fig3_factor_heatmap.png"),
       fig3, width = 7, height = 4, dpi = config$figure_dpi)
cat("Saved: outputs/extra/extra_apoe_fig3_factor_heatmap.png\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SUMMARY\n")
cat(rep("=", 70), "\n", sep = "")

cat("\nSection A - APOE ε4 carrier status -> SAS total (FDR-corrected):\n")
print(e4_results %>%
        select(model, cohort, design, estimate, conf.low, conf.high, p.value, p_fdr, n) %>%
        mutate(across(where(is.numeric), ~ round(., 3))) %>%
        as.data.frame())

cat("\nSection B - ε4 allele dose (0/1/2) -> SAS total (FDR-corrected):\n")
print(dose_results %>%
        select(model, cohort, estimate, conf.low, conf.high, p.value, p_fdr, n) %>%
        mutate(across(where(is.numeric), ~ round(., 3))) %>%
        as.data.frame())

cat("\nSection C - APOE ε2 carrier status -> SAS total:\n")
print(e2_results %>%
        select(model, cohort, estimate, conf.low, conf.high, p.value, p_fdr, n) %>%
        mutate(across(where(is.numeric), ~ round(., 3))) %>%
        as.data.frame())

cat("\nSection D - E4 carrier × SAS factor (NESDA Wave E cross-sectional):\n")
print(factor_results %>%
        filter(model == "NESDA Wave E") %>%
        select(factor_label, estimate, conf.low, conf.high, p.value, p_fdr, n) %>%
        mutate(across(where(is.numeric), ~ round(., 3))) %>%
        as.data.frame())
