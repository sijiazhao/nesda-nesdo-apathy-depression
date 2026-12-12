# ==============================================================================
# g9_08_cfa_fit.R
# 10-factor CFA: full specification, fit and loadings
# ==============================================================================
#
# Confirmatory factor analysis of the 10-factor EFA solution.
#
# Model: outputs/g2_efa_cfa_model_syntax.txt (54 items, 10 factors). Each item
#   loads only on the factor with its highest EFA loading (>= 0.30); the four
#   EFA cross-loaders keep their primary loading only; the 8 items without any
#   loading >= 0.30 are not in the model.
# Samples: NESDA Wave E (independent cohort), NESDO 2-year and 6-year (same
#   participants as the NESDO baseline EFA sample).
# Estimation: ML with FIML, and robust ML (MLR) with FIML; std.lv = TRUE.
# Sign indeterminacy: with std.lv = TRUE the direction of a factor is
#   arbitrary; as in the archive script, a factor whose loadings are mostly
#   negative is reflected (loadings and its factor correlations multiplied by
#   -1). This does not change fit.
#
# Outputs: outputs/g9_08_<NN>_<description>.csv
#   01 fit indices; 02 standardised loadings; 03 item-to-factor table
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lavaan)
})

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_08_%02d_%s.csv", n, name))

SYNTAX_FILE <- "outputs/g2_efa_cfa_model_syntax.txt"
LOADINGS_FILE <- "outputs/g2_efa_02_efa_loadings.csv"
ASSIGN_FILE <- "outputs/g2_efa_factor_assignments.csv"
for (f in c(SYNTAX_FILE, LOADINGS_FILE, ASSIGN_FILE)) {
  if (!file.exists(f)) stop("run g2_efa_fig2_sfig2_sfig3_stab1.R first: ", f, " not found")
}
cfa_model <- paste(readLines(SYNTAX_FILE), collapse = "\n")

clean <- function(x) ifelse(!is.na(x) & x < 0, NA_real_, x)

IDS_DATA_NUMBERS <- c(1:8, 10:28)   # item 9 (direction of diurnal variation) is not a severity item

# Rename cohort item columns to the standard AS01 / BAI01 / IDS01 names
prep_items <- function(df, sas_prefix, bai_prefix, ids_prefix) {
  old <- c(sprintf("%s%02d", sas_prefix, 1:14), sprintf("%s%02d", bai_prefix, 1:21),
           sprintf("%s%02d", ids_prefix, IDS_DATA_NUMBERS))
  new <- c(sprintf("AS%02d", 1:14), sprintf("BAI%02d", 1:21), sprintf("IDS%02d", IDS_DATA_NUMBERS))
  missing_cols <- setdiff(old, names(df))
  if (length(missing_cols) > 0) stop("missing item columns: ", paste(missing_cols, collapse = ", "))
  out <- df[, old]
  names(out) <- new
  mutate(out, across(everything(), ~ clean(as.numeric(.x))))
}

read_data <- function(path) {
  if (!file.exists(path)) stop("data file not found: ", path)
  read_csv(path, show_col_types = FALSE, guess_max = 5000)
}

samples <- list(
  NESDA_waveE = prep_items(read_data("../data_cleaned/nesda/b1_05_wave_E_6year.csv"), "eass", "ebai", "eids"),
  NESDO_2year = prep_items(read_data("../data_cleaned/nesdo/b1_02_wave_M_2year.csv"), "mass", "mbai", "mids"),
  NESDO_6year = prep_items(read_data("../data_cleaned/nesdo/b1_03_wave_E_6year.csv"), "eass", "ebai", "eids")
)

FIT_ML <- c("npar", "chisq", "df", "pvalue", "cfi", "tli", "rmsea", "rmsea.ci.lower", "rmsea.ci.upper", "srmr")
FIT_MLR <- c("npar", "chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.robust", "tli.robust",
             "rmsea.robust", "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr")
FIT_NAMES <- c("npar", "chisq", "df", "p", "cfi", "tli", "rmsea", "rmsea_ci_lo", "rmsea_ci_hi", "srmr")

reflect_factors <- function(loadings) {
  flip <- loadings %>%
    group_by(factor) %>%
    summarise(flip = sum(loading < 0) > sum(loading > 0), .groups = "drop") %>%
    filter(flip) %>%
    pull(factor)
  list(loadings = loadings %>% mutate(loading = if_else(factor %in% flip, -loading, loading)),
       flipped = flip)
}

fits <- list(); loads <- list()
for (s in names(samples)) {
  for (est in c("ML", "MLR")) {
    cat(sprintf("Fitting %s, %s ...\n", s, est))
    fit <- cfa(cfa_model, data = samples[[s]], missing = "fiml", std.lv = TRUE, estimator = est)
    fm <- fitMeasures(fit, if (est == "ML") FIT_ML else FIT_MLR)
    names(fm) <- FIT_NAMES
    fits[[paste(s, est)]] <- as_tibble(as.list(fm)) %>%
      mutate(sample = s, estimator = est, nobs = lavInspect(fit, "nobs"),
             converged = lavInspect(fit, "converged"), .before = 1)

    if (est == "ML") {
      raw <- standardizedSolution(fit) %>%
        filter(op == "=~") %>%
        transmute(factor = lhs, item = rhs, loading = est.std, se, p = pvalue)
      refl <- reflect_factors(raw)
      if (length(refl$flipped) > 0) cat("  reflected (majority-negative loadings):", refl$flipped, "\n")
      loads[[s]] <- refl$loadings %>% mutate(sample = s, reflected = factor %in% refl$flipped, .before = 1)
    }
  }
}

fit_table <- bind_rows(fits)
loading_table <- bind_rows(loads)
write_csv(fit_table, out_file(1, "fit_indices"))
write_csv(loading_table, out_file(2, "standardised_loadings"))

# ------------------------------------------------------------------------------
# Item-to-factor table: all 62 EFA items, with retention status
# ------------------------------------------------------------------------------

efa <- read_csv(LOADINGS_FILE, show_col_types = FALSE)
assign <- read_csv(ASSIGN_FILE, show_col_types = FALSE)
ml_cols <- grep("^ML\\d+$", names(efa), value = TRUE)

# Map psych's ML1..ML10 columns to the manuscript factor numbers F1..F10
efa_long <- efa %>%
  select(item, all_of(ml_cols)) %>%
  pivot_longer(-item, names_to = "ml", values_to = "loading")
ml_to_f <- efa_long %>%
  group_by(item) %>% slice_max(abs(loading), n = 1, with_ties = FALSE) %>% ungroup() %>%
  inner_join(assign %>% select(item, dominant_factor), by = "item") %>%
  count(ml, dominant_factor) %>%
  group_by(ml) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(ml, factor = paste0("F", dominant_factor))
stopifnot(n_distinct(ml_to_f$factor) == length(ml_cols))

official_ids <- function(item) {
  k <- as.integer(sub("^aids", "", item))
  case_when(k <= 10 ~ as.character(k), k == 11 ~ "11/12", k == 12 ~ "13/14", TRUE ~ as.character(k + 2))
}

item_table <- efa_long %>%
  left_join(ml_to_f, by = "ml") %>%
  group_by(item) %>%
  summarise(
    primary_factor   = factor[which.max(abs(loading))],
    primary_loading  = loading[which.max(abs(loading))],
    n_loadings_ge_30 = sum(abs(loading) >= 0.30),
    secondary_factor = if (sum(abs(loading) >= 0.30) > 1)
      paste(factor[abs(loading) >= 0.30 & abs(loading) < max(abs(loading))], collapse = ", ") else NA_character_,
    .groups = "drop"
  ) %>%
  mutate(
    questionnaire = case_when(startsWith(item, "AAss") ~ "SAS",
                              startsWith(item, "ABai") ~ "BAI",
                              startsWith(item, "aids") ~ "IDS-SR"),
    item_number_official = case_when(
      questionnaire == "IDS-SR" ~ official_ids(item),
      TRUE ~ as.character(as.integer(sub("^\\D+", "", item)))
    ),
    in_cfa = item %in% assign$item,
    cfa_status = case_when(
      !in_cfa ~ "not included (no loading >= 0.30)",
      n_loadings_ge_30 > 1 ~ "included on primary factor only (EFA cross-loader)",
      TRUE ~ "included"
    )
  ) %>%
  left_join(assign %>% select(item, cfa_item), by = "item") %>%
  select(questionnaire, item_data = item, item_number_official, cfa_item, primary_factor,
         primary_loading, n_loadings_ge_30, secondary_factor, cfa_status) %>%
  arrange(questionnaire, primary_factor)
write_csv(item_table, out_file(3, "item_to_factor"))

cat("\nFit indices\n")
print(fit_table %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
cat("\nItems not in the CFA and EFA cross-loaders\n")
print(item_table %>% filter(cfa_status != "included") %>% mutate(primary_loading = round(primary_loading, 2)), width = Inf)
cat(sprintf("\nItems in CFA: %d of %d\n", sum(item_table$cfa_status != "not included (no loading >= 0.30)"), nrow(item_table)))
