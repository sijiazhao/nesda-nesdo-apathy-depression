# ==============================================================================
# g4_clpm_age_adjusted.R
# Sensitivity analysis: age-adjusted CLPMs for apathy <-> anhedonia / sadness / anxiety
# ==============================================================================
# Adds age as a time-invariant covariate predicting each of the six observed
# variables in the three bivariate CLPMs from g4_clpm_main_fig5_stab3_stab4.R. Age is z-scored once at
# baseline and entered as a between-person covariate.
# ==============================================================================

required_packages <- c("tidyverse", "lavaan")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
wave_m   <- read_csv("../data_cleaned/nesdo/b1_02_wave_M_2year.csv",   show_col_types = FALSE)
wave_e   <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv",   show_col_types = FALSE)

clean_var <- function(x) ifelse(x < 0, NA, x)

bai_fear_items <- c("ABai04","ABai05","ABai09","ABai10","ABai11",
                    "ABai14","ABai15","ABai16","ABai17")
ids_anhedonia_items <- c("aids19")                    # narrow: IDS21 capacity for pleasure (single-item, primary)
ids_sadness_items   <- c("aids05","aids10","aids16")

compute_scale <- function(df, items, min_valid_prop = 0.5) {
  item_data <- df %>% select(any_of(items)) %>% mutate(across(everything(), clean_var))
  n_items <- ncol(item_data)
  if (n_items == 0) return(rep(NA, nrow(df)))
  min_valid <- ceiling(n_items * min_valid_prop)
  apply(item_data, 1, function(row) {
    if (sum(!is.na(row)) >= min_valid) mean(row, na.rm = TRUE) else NA
  })
}

sem_data <- baseline %>%
  transmute(
    pident,
    age_bl       = clean_var(age),
    apathy_t1    = clean_var(aAssscal),
    anxiety_t1   = compute_scale(baseline, bai_fear_items),
    anhedonia_t1 = compute_scale(baseline, ids_anhedonia_items),
    sadness_t1   = compute_scale(baseline, ids_sadness_items)
  ) %>%
  inner_join(
    wave_m %>% transmute(
      pident,
      apathy_t2    = clean_var(massscal),
      anxiety_t2   = compute_scale(wave_m, tolower(gsub("^A","m",bai_fear_items))),
      anhedonia_t2 = compute_scale(wave_m, gsub("^a","m",ids_anhedonia_items)),
      sadness_t2   = compute_scale(wave_m, gsub("^a","m",ids_sadness_items))
    ), by = "pident"
  ) %>%
  inner_join(
    wave_e %>% transmute(
      pident,
      apathy_t3    = clean_var(eassscal),
      anxiety_t3   = compute_scale(wave_e, tolower(gsub("^A","e",bai_fear_items))),
      anhedonia_t3 = compute_scale(wave_e, gsub("^a","e",ids_anhedonia_items)),
      sadness_t3   = compute_scale(wave_e, gsub("^a","e",ids_sadness_items))
    ), by = "pident"
  )

# z-standardise everything (including age) so coefficients are comparable
sem_data_z <- sem_data %>% mutate(across(-pident, ~scale(.)[,1]))

cat("\n==========================================================\n")
cat("Sample sizes\n")
cat("==========================================================\n")
cat(sprintf("  Three-wave joined sample (any data missing per row): %d\n", nrow(sem_data)))
cat(sprintf("  Complete cases on (apathy, anhedonia) at all 3 waves: %d\n",
            sum(complete.cases(sem_data %>% select(starts_with("apathy_"), starts_with("anhedonia_"), age_bl)))))
cat(sprintf("  Complete cases on (apathy, sadness) at all 3 waves:   %d\n",
            sum(complete.cases(sem_data %>% select(starts_with("apathy_"), starts_with("sadness_"), age_bl)))))
cat(sprintf("  Complete cases on (apathy, anxiety) at all 3 waves:   %d\n",
            sum(complete.cases(sem_data %>% select(starts_with("apathy_"), starts_with("anxiety_"), age_bl)))))
cat(sprintf("  age_bl available: %d / %d\n",
            sum(!is.na(sem_data$age_bl)), nrow(sem_data)))

# ------------------------------------------------------------------
# Build CLPM lavaan models with age covariate on every observed var
# ------------------------------------------------------------------
build_clpm_age <- function(sym) {
  paste0(
    "apathy_t2 ~ a1*apathy_t1 + c1*", sym, "_t1 + age_bl\n",
    "apathy_t3 ~ a2*apathy_t2 + c2*", sym, "_t2 + age_bl\n",
    sym, "_t2 ~ b1*", sym, "_t1 + d1*apathy_t1 + age_bl\n",
    sym, "_t3 ~ b2*", sym, "_t2 + d2*apathy_t2 + age_bl\n",
    "apathy_t1 ~ age_bl\n",
    sym, "_t1 ~ age_bl\n",
    "apathy_t1 ~~ ", sym, "_t1\n",
    "apathy_t2 ~~ ", sym, "_t2\n",
    "apathy_t3 ~~ ", sym, "_t3\n"
  )
}

run_clpm <- function(sym, label) {
  m <- build_clpm_age(sym)
  fit <- sem(m, data = sem_data_z, missing = "fiml")
  est <- parameterEstimates(fit, standardized = TRUE) %>%
    filter(op == "~") %>%
    mutate(model = label)
  est
}

cat("\n==========================================================\n")
cat("Running age-adjusted CLPMs\n")
cat("==========================================================\n")

res_anhed <- run_clpm("anhedonia", "Apathy <-> Anhedonia")
res_sad   <- run_clpm("sadness",   "Apathy <-> Sadness")
res_anx   <- run_clpm("anxiety",   "Apathy <-> Anxiety")

results <- bind_rows(res_anhed, res_sad, res_anx) %>%
  mutate(across(where(is.numeric), ~round(., 4)))

write_csv(results, file.path(output_dir, "g4_clpm_age_adjusted_01_clpm_age_adjusted.csv"))
cat("\nSaved: outputs/g4_clpm_age_adjusted_01_clpm_age_adjusted.csv\n")

# ------------------------------------------------------------------
# Print headline cross-lagged paths only
# ------------------------------------------------------------------
cat("\n==========================================================\n")
cat("HEADLINE CROSS-LAGGED PATHS (age-adjusted, std est)\n")
cat("==========================================================\n")

print_paths <- function(res, label, sym) {
  cat(sprintf("\n--- %s ---\n", label))
  rows <- res %>%
    filter(
      (lhs == "apathy_t2"     & rhs == paste0(sym, "_t1")) |
      (lhs == "apathy_t3"     & rhs == paste0(sym, "_t2")) |
      (lhs == paste0(sym, "_t2") & rhs == "apathy_t1") |
      (lhs == paste0(sym, "_t3") & rhs == "apathy_t2")
    ) %>%
    select(lhs, rhs, est, std.all, se, pvalue)
  print(rows)
}

print_paths(res_anhed, "Apathy <-> Anhedonia", "anhedonia")
print_paths(res_sad,   "Apathy <-> Sadness",   "sadness")
print_paths(res_anx,   "Apathy <-> Anxiety",   "anxiety")

cat("\nDone.\n")
