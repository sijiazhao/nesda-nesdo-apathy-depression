# ==============================================================================
# g9_11_sas_longitudinal_invariance.R
# Longitudinal measurement invariance of the CLPM measures
# ==============================================================================
#
# The original invariance test (g2_measurement_invariance_tab3.R) stacked the
# three NESDO waves and fitted a multi-group CFA, treating repeated measures of
# the same people as independent groups. Here each measure is tested in one
# repeated-measures (wide-format) CFA across baseline, 2 and 6 years:
#   - N = 510 (all baseline participants), FIML, robust ML (MLR)
#   - residuals of the same item correlated across waves
#   - factor (co)variances free across waves
#
# Identification (fixed-factor approach):
#   configural: all factor variances = 1, all factor means = 0; loadings and
#               intercepts free at every wave
#   metric:     loadings equal across waves; variance = 1 at baseline only
#   scalar:     + intercepts equal across waves; mean = 0 at baseline only
# Invariance criteria: delta-CFI >= -0.010 and delta-RMSEA <= 0.015 (Chen 2007),
# plus the scaled chi-square difference test (lavTestLRT; scaled difference for
# MLR). If scalar invariance fails, intercept constraints are released one at a
# time (largest univariate score test) to reach partial scalar invariance.
#
# Measures:
#   SAS (14 items, one factor)        - primary; the CLPM uses the SAS total
#   SAS (3 factors: F6, F8, F9)       - secondary; items 3 and 8 not on these factors
#   Depressed mood (IDS-SR 5, 10, 18) - the CLPM depressed-mood composite
#   Anxiety (9 BAI F2 items)          - the CLPM anxiety composite
#
# Outputs: outputs/g9_11_<NN>_<description>.csv
# ==============================================================================

source("g9_00_data.R")
suppressPackageStartupMessages(library(lavaan))

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_11_%02d_%s.csv", n, name))

WAVE_FILES <- c(t1 = "b1_01_wave_A_baseline.csv", t2 = "b1_02_wave_M_2year.csv", t3 = "b1_03_wave_E_6year.csv")
WAVE_PREFIX <- c(t1 = "a", t2 = "m", t3 = "e")

# ------------------------------------------------------------------------------
# Item-level data, wide (one row per baseline participant)
# ------------------------------------------------------------------------------

# column name of an item at a wave; `base` is the baseline column name
item_column <- function(base, t) {
  if (t == "t1") base else tolower(sub("^[Aa]", WAVE_PREFIX[[t]], base))
}

read_items <- function(item_map) {
  # item_map: named character vector, short name -> baseline column
  waves <- map(names(WAVE_FILES), function(t) {
    df <- read_wave(WAVE_FILES[[t]])
    cols <- vapply(item_map, item_column, character(1), t = t)
    missing_cols <- setdiff(cols, names(df))
    if (length(missing_cols)) stop("missing columns at ", t, ": ", paste(missing_cols, collapse = ", "))
    out <- df %>% select(pident, all_of(unname(cols))) %>% mutate(across(-pident, clean_var))
    names(out) <- c("pident", paste0(names(item_map), "_", t))
    out
  })
  baseline_ids <- read_wave(WAVE_FILES[["t1"]]) %>% select(pident)
  reduce(waves, left_join, by = "pident", .init = baseline_ids)
}

SAS_ITEMS  <- setNames(sprintf("AAss%02d", 1:14), sprintf("sas%02d", 1:14))
MOOD_ITEMS <- setNames(c("aids05", "aids10", "aids16"), c("ids05", "ids10", "ids18"))
F2_ITEMS   <- setNames(c("ABai04", "ABai05", "ABai09", "ABai10", "ABai11", "ABai14", "ABai15", "ABai16", "ABai17"),
                       sprintf("bai%02d", c(4, 5, 9, 10, 11, 14, 15, 16, 17)))

items <- read_items(c(SAS_ITEMS, MOOD_ITEMS, F2_ITEMS))
stopifnot(nrow(items) == 510)

# Check that the SAS items are scored in the direction of the SAS total
# (i.e. any reverse-keyed items are already recoded in the data)
wide <- build_nesdo_wide()
sas_sum <- rowSums(items[, paste0(names(SAS_ITEMS), "_t1")])
agree <- cor(sas_sum, wide$apathy_t1[match(items$pident, wide$pident)], use = "complete.obs")
cat(sprintf("SAS item sum vs SAS total at baseline: r = %.3f\n", agree))
if (agree < 0.95) warning("SAS item sum does not match the SAS total; check item keying")

# ------------------------------------------------------------------------------
# Syntax builder
# ------------------------------------------------------------------------------

#' @param factors named list: factor name -> character vector of item short names
#' @param level "configural", "metric", "scalar"
#' @param free_intercepts items whose intercepts stay free across waves (partial scalar)
invariance_syntax <- function(factors, level, free_intercepts = character(0)) {
  waves <- names(WAVE_FILES)
  lines <- character(0)
  for (f in names(factors)) {
    its <- factors[[f]]
    for (t in waves) {
      lab <- if (level == "configural") paste0("l_", f, "_", its, "_", t) else paste0("l_", f, "_", its)
      lines <- c(lines, sprintf("%s_%s =~ NA*%s_%s + %s", f, t, its[1], t,
                                paste0(lab, "*", its, "_", t, collapse = " + ")))
      # factor variance and mean
      fixed_var <- level == "configural" || t == "t1"
      fixed_mean <- level != "scalar" || t == "t1"
      lines <- c(lines,
                 sprintf("%s_%s ~~ %s%s_%s", f, t, if (fixed_var) "1*" else "", f, t),
                 sprintf("%s_%s ~ %s1", f, t, if (fixed_mean) "0*" else ""))
      # intercepts
      for (it in its) {
        shared <- level == "scalar" && !(it %in% free_intercepts)
        lab_i <- if (shared) paste0("i_", it) else paste0("i_", it, "_", t)
        lines <- c(lines, sprintf("%s_%s ~ %s*1", it, t, lab_i))
      }
    }
  }
  # same-item residual covariances across waves
  all_items <- unique(unlist(factors))
  for (it in all_items) {
    lines <- c(lines,
               sprintf("%s_t1 ~~ %s_t2", it, it),
               sprintf("%s_t1 ~~ %s_t3", it, it),
               sprintf("%s_t2 ~~ %s_t3", it, it))
  }
  paste(lines, collapse = "\n")
}

fit_level <- function(factors, level, free_intercepts = character(0)) {
  cfa(invariance_syntax(factors, level, free_intercepts), data = items,
      estimator = "MLR", missing = "fiml", meanstructure = TRUE,
      auto.cov.lv.x = TRUE, std.lv = FALSE)
}

FIT_IDX <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.robust", "tli.robust", "rmsea.robust", "srmr")

fit_row <- function(fit, measure, model) {
  fm <- fitMeasures(fit, FIT_IDX)
  tibble(measure = measure, model = model, nobs = lavInspect(fit, "nobs"),
         converged = lavInspect(fit, "converged"),
         chisq = fm[["chisq.scaled"]], df = fm[["df.scaled"]], p = fm[["pvalue.scaled"]],
         cfi = fm[["cfi.robust"]], tli = fm[["tli.robust"]], rmsea = fm[["rmsea.robust"]], srmr = fm[["srmr"]])
}

compare <- function(fit_restricted, fit_free) {
  lrt <- lavTestLRT(fit_free, fit_restricted)
  tibble(delta_chisq_scaled = lrt$`Chisq diff`[2], delta_df = lrt$`Df diff`[2], p_delta = lrt$`Pr(>Chisq)`[2])
}

# Release one shared intercept at a time (largest univariate score test)
partial_scalar <- function(factors, metric_fit, max_release = 4) {
  freed <- character(0)
  repeat {
    fit <- fit_level(factors, "scalar", freed)
    d_cfi <- fitMeasures(fit, "cfi.robust") - fitMeasures(metric_fit, "cfi.robust")
    d_rmsea <- fitMeasures(fit, "rmsea.robust") - fitMeasures(metric_fit, "rmsea.robust")
    if ((d_cfi >= -0.010 && d_rmsea <= 0.015) || length(freed) >= max_release) {
      return(list(fit = fit, freed = freed))
    }
    score <- lavTestScore(fit)$uni
    pt <- parTable(fit)
    lhs_label <- pt$label[match(score$lhs, pt$plabel)]
    candidates <- tibble(label = lhs_label, x2 = score$X2) %>%
      filter(grepl("^i_", label)) %>%
      mutate(item = sub("^i_", "", label)) %>%
      filter(!item %in% freed) %>%
      group_by(item) %>% summarise(x2 = sum(x2), .groups = "drop") %>%
      arrange(desc(x2))
    if (nrow(candidates) == 0) return(list(fit = fit, freed = freed))
    freed <- c(freed, candidates$item[1])
    cat("  releasing intercept:", candidates$item[1], sprintf("(score X2 = %.1f)\n", candidates$x2[1]))
  }
}

MEASURES <- list(
  "SAS, 14 items, 1 factor" = list(SAS = names(SAS_ITEMS)),
  "SAS, 3 factors (F6, F8, F9)" = list(F6 = sprintf("sas%02d", 9:14),
                                       F8 = sprintf("sas%02d", c(1, 2, 6)),
                                       F9 = sprintf("sas%02d", c(4, 5, 7))),
  "Depressed mood (IDS-SR 5, 10, 18)" = list(MOOD = names(MOOD_ITEMS)),
  "Anxiety (BAI F2, 9 items)" = list(ANX = names(F2_ITEMS))
)

fits <- list(); comparisons <- list(); released <- list(); loadings <- list()
for (m in names(MEASURES)) {
  cat("\n==", m, "==\n")
  factors <- MEASURES[[m]]
  res <- list(configural = fit_level(factors, "configural"),
              metric     = fit_level(factors, "metric"),
              scalar     = fit_level(factors, "scalar"))
  for (lv in names(res)) fits[[paste(m, lv)]] <- fit_row(res[[lv]], m, lv)

  comparisons[[paste(m, "metric")]] <- bind_cols(
    tibble(measure = m, comparison = "metric vs configural"),
    compare(res$metric, res$configural),
    tibble(delta_cfi = fits[[paste(m, "metric")]]$cfi - fits[[paste(m, "configural")]]$cfi,
           delta_rmsea = fits[[paste(m, "metric")]]$rmsea - fits[[paste(m, "configural")]]$rmsea))
  comparisons[[paste(m, "scalar")]] <- bind_cols(
    tibble(measure = m, comparison = "scalar vs metric"),
    compare(res$scalar, res$metric),
    tibble(delta_cfi = fits[[paste(m, "scalar")]]$cfi - fits[[paste(m, "metric")]]$cfi,
           delta_rmsea = fits[[paste(m, "scalar")]]$rmsea - fits[[paste(m, "metric")]]$rmsea))

  scalar_ok <- comparisons[[paste(m, "scalar")]]$delta_cfi >= -0.010 &&
               comparisons[[paste(m, "scalar")]]$delta_rmsea <= 0.015
  if (!scalar_ok) {
    ps <- partial_scalar(factors, res$metric)
    fits[[paste(m, "partial scalar")]] <- fit_row(ps$fit, m, "partial scalar")
    comparisons[[paste(m, "partial")]] <- bind_cols(
      tibble(measure = m, comparison = "partial scalar vs metric"),
      compare(ps$fit, res$metric),
      tibble(delta_cfi = fits[[paste(m, "partial scalar")]]$cfi - fits[[paste(m, "metric")]]$cfi,
             delta_rmsea = fits[[paste(m, "partial scalar")]]$rmsea - fits[[paste(m, "metric")]]$rmsea))
    released[[m]] <- tibble(measure = m, intercepts_freed = paste(ps$freed, collapse = ", "))
  }

  # standardised loadings at baseline in the metric model
  loadings[[m]] <- standardizedSolution(res$metric) %>%
    filter(op == "=~", grepl("_t1$", lhs)) %>%
    transmute(measure = m, factor = sub("_t1$", "", lhs), item = sub("_t1$", "", rhs), std_loading = est.std)
}

fit_table <- bind_rows(fits)
comparison_table <- bind_rows(comparisons)
write_csv(fit_table, out_file(1, "fit"))
write_csv(comparison_table, out_file(2, "comparisons"))
write_csv(bind_rows(released), out_file(3, "partial_scalar_released"))
write_csv(bind_rows(loadings), out_file(4, "baseline_loadings_metric"))

cat("\nFit\n")
print(fit_table %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf, width = Inf)
cat("\nComparisons\n")
print(comparison_table %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf, width = Inf)
cat("\nPartial scalar: released intercepts\n")
print(bind_rows(released))
