# ==============================================================================
# g9_07_partial_correlations_efa.R
# Apathy-depression vs apathy-anxiety partial correlations using the EFA
# apathy factors
# ==============================================================================
#
# g1_clinical_apathy_fig1_tab2_fig3.R used the Pedersen et al. (2012) SAS
# subscales. For consistency with the factor analysis, the partial
# correlations here are computed for the SAS total and the three EFA apathy factors:
#   F6 indifference & inertia = AS09-AS14
#   F8 cognitive apathy       = AS01, AS02, AS06
#   F9 behavioural apathy     = AS04, AS05, AS07
# (item means, as in g2_efa_cfa_model_syntax.txt). The Pedersen subscales are
# reported alongside for the supplement.
#
# Sample and covariates exactly as in g1_clinical_apathy_fig1_tab2_fig3.R: pooled NESDA Wave E
# + NESDO baseline; partial Spearman rho of apathy with IDS-SR total
# controlling for BAI total, age and education (within-cohort z), and with
# BAI total controlling for IDS-SR total, age and education.
# Strata: pooled (all), not on antidepressant, on antidepressant.
# 95% CIs: nonparametric bootstrap, 2,000 resamples (percentile).
#
# Outputs: outputs/g9_07_<NN>_<description>.csv
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_07_%02d_%s.csv", n, name))

N_BOOT <- 2000
set.seed(20261006)

clean <- function(x) ifelse(!is.na(x) & x < 0, NA_real_, x)

read_data <- function(path) {
  if (!file.exists(path)) stop("data file not found: ", path)
  read_csv(path, show_col_types = FALSE, guess_max = 5000)
}

# ------------------------------------------------------------------------------
# Data build (as g1_clinical_apathy_fig1_tab2_fig3.R)
# ------------------------------------------------------------------------------

nesda_e <- read_data("../data_cleaned/nesda/b1_05_wave_E_6year.csv")
nesda_a <- read_data("../data_cleaned/nesda/b1_01_wave_A_baseline.csv")
nesdo_a <- read_data("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv")

nesda <- nesda_e %>%
  left_join(nesda_a %>% select(pident, Age, aeducat), by = "pident") %>%
  transmute(pident, Cohort = "NESDA", Apathy = clean(eassscal), Age = Age + 6,
            AD_use = ifelse(eantidepressant_fr >= 1, 1L, 0L), Edu_raw = as.numeric(aeducat))

nesdo <- nesdo_a %>%
  transmute(pident, Cohort = "NESDO", Apathy = clean(aAssscal),
            Age = as.numeric(difftime(Amat_dat, Gebdat, units = "days")) / 365.25,
            AD_use = ifelse(antidepressant_fr >= 1, 1L, 0L), Edu_raw = as.numeric(Opleidin)) %>%
  mutate(Age = ifelse(Age < 50 | Age > 100, NA_real_, Age))

pooled <- bind_rows(nesda, nesdo) %>%
  filter(!is.na(Apathy), !is.na(Age)) %>%
  group_by(Cohort) %>%
  mutate(Edu_z = (Edu_raw - mean(Edu_raw, na.rm = TRUE)) / sd(Edu_raw, na.rm = TRUE)) %>%
  ungroup()

SUBSCALES <- list(
  # EFA factors (main text)
  F6_indifference_inertia = c(9, 10, 11, 12, 13, 14),
  F8_cognitive            = c(1, 2, 6),
  F9_behavioural          = c(4, 5, 7),
  # Pedersen et al. (2012) subscales (supplement)
  Pedersen_indifference   = c(10, 13),
  Pedersen_cognitive      = c(1, 2, 6, 11),
  Pedersen_behavioural    = c(4, 5, 8, 9),
  Pedersen_motivation     = c(7, 12),
  Pedersen_insight        = c(3, 14)
)

subscale_scores <- function(df, prefix) {
  out <- tibble(.rows = nrow(df))
  for (nm in names(SUBSCALES)) {
    items <- sprintf("%s%02d", prefix, SUBSCALES[[nm]])
    missing_items <- setdiff(items, names(df))
    if (length(missing_items) > 0) stop("missing SAS items: ", paste(missing_items, collapse = ", "))
    item_data <- df[, items, drop = FALSE] %>% mutate(across(everything(), ~ clean(as.numeric(.x))))
    out[[nm]] <- rowMeans(item_data, na.rm = TRUE)
    out[[nm]][is.nan(out[[nm]])] <- NA_real_
  }
  out
}

corr_data <- bind_rows(
  bind_cols(subscale_scores(nesdo_a, "AAss"),
            nesdo_a %>% transmute(pident, SAS_total = clean(aAssscal),
                                  IDS_total = clean(aids_total), BAI_total = clean(abaiscal))) %>%
    mutate(Cohort = "NESDO"),
  bind_cols(subscale_scores(nesda_e, "eass"),
            nesda_e %>% transmute(pident, SAS_total = clean(eassscal),
                                  IDS_total = clean(eids), BAI_total = clean(ebaiscal))) %>%
    mutate(Cohort = "NESDA")
) %>%
  filter(!is.na(SAS_total), !is.na(IDS_total), !is.na(BAI_total)) %>%
  inner_join(pooled %>% select(pident, AD_use, Age, Edu_z), by = "pident") %>%
  filter(!is.na(AD_use), !is.na(Age), !is.na(Edu_z))

cat(sprintf("Pooled sample: N = %d (NESDA %d, NESDO %d; on antidepressant %d)\n",
            nrow(corr_data), sum(corr_data$Cohort == "NESDA"), sum(corr_data$Cohort == "NESDO"),
            sum(corr_data$AD_use == 1)))

# ------------------------------------------------------------------------------
# Partial Spearman rho (identical to the g1 helper, using lm.fit for speed)
# ------------------------------------------------------------------------------

partial_spearman <- function(x, y, covariates) {
  ok <- complete.cases(x, y, covariates)
  x <- x[ok]; y <- y[ok]; covariates <- covariates[ok, , drop = FALSE]
  n <- length(x)
  if (n < 10) return(c(rho = NA_real_, p = NA_real_, n = n))
  X <- cbind(1, sapply(covariates, rank))
  rx <- lm.fit(X, rank(x))$residuals
  ry <- lm.fit(X, rank(y))$residuals
  rho <- cor(rx, ry)
  df <- n - 2 - ncol(covariates)
  t_stat <- rho * sqrt(df / (1 - rho^2))
  c(rho = rho, p = 2 * pt(abs(t_stat), df, lower.tail = FALSE), n = n)
}

MEASURES <- c("SAS_total", names(SUBSCALES))
TARGETS <- list(
  depression_IDS = list(y = "IDS_total", covs = c("BAI_total", "Age", "Edu_z")),
  anxiety_BAI    = list(y = "BAI_total", covs = c("IDS_total", "Age", "Edu_z"))
)
STRATA <- list(
  pooled                = function(d) d,
  not_on_antidepressant = function(d) filter(d, AD_use == 0),
  on_antidepressant     = function(d) filter(d, AD_use == 1)
)

estimate_all <- function(d) {
  res <- list()
  for (m in MEASURES) for (tg in names(TARGETS)) {
    t <- TARGETS[[tg]]
    res[[paste(m, tg, sep = "|")]] <- partial_spearman(d[[m]], d[[t$y]], d[, t$covs])
  }
  res
}

results <- list()
for (st in names(STRATA)) {
  d <- STRATA[[st]](corr_data)
  point <- estimate_all(d)
  boot <- replicate(N_BOOT, {
    b <- d[sample.int(nrow(d), replace = TRUE), ]
    vapply(estimate_all(b), function(r) r[["rho"]], numeric(1))
  })
  for (k in names(point)) {
    parts <- strsplit(k, "|", fixed = TRUE)[[1]]
    ci <- quantile(boot[k, ], c(0.025, 0.975), na.rm = TRUE)
    results[[paste(st, k)]] <- tibble(
      stratum = st, apathy_measure = parts[1], target = parts[2],
      n = point[[k]][["n"]], partial_rho = point[[k]][["rho"]],
      ci_lo = ci[[1]], ci_hi = ci[[2]], p = point[[k]][["p"]]
    )
  }
  cat("done stratum:", st, "\n")
}

partial_table <- bind_rows(results) %>%
  mutate(set = case_when(apathy_measure == "SAS_total" ~ "SAS total",
                         startsWith(apathy_measure, "F") ~ "EFA factor",
                         TRUE ~ "Pedersen subscale"),
         .after = apathy_measure)
write_csv(partial_table, out_file(1, "partial_spearman"))

# Zero-order Spearman correlations (pooled)
zero_order <- expand_grid(apathy_measure = MEASURES, target = c("IDS_total", "BAI_total")) %>%
  rowwise() %>%
  mutate(
    n = sum(complete.cases(corr_data[[apathy_measure]], corr_data[[target]])),
    rho = cor(corr_data[[apathy_measure]], corr_data[[target]], method = "spearman", use = "complete.obs"),
    p = cor.test(corr_data[[apathy_measure]], corr_data[[target]], method = "spearman", exact = FALSE)$p.value
  ) %>%
  ungroup()
write_csv(zero_order, out_file(2, "zero_order_spearman"))

cat("\nReproduction check (published, pooled SAS total: depression 0.37, anxiety -0.01):\n")
print(partial_table %>% filter(apathy_measure == "SAS_total") %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("\nEFA factors and Pedersen subscales, pooled:\n")
print(partial_table %>% filter(stratum == "pooled") %>%
        select(apathy_measure, target, n, partial_rho, ci_lo, ci_hi, p) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
cat("\nZero-order:\n")
print(zero_order %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
