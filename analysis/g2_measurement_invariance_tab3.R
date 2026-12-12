# ==============================================================================
# g2_measurement_invariance_tab3.R
# Longitudinal Measurement Invariance Testing
# ==============================================================================
#
# Purpose: Test whether the 10-factor structure is stable across time points
#
# Scales: SAS (GREEN), BAI (RED), IDS (BLUE)
#
# 10-Factor Model (from c2 EFA):
#   F1:  IDS Low Mood & Anhedonia
#   F2:  BAI Fear
#   F3:  BAI Tremor
#   F4:  IDS+SAS Fatigue
#   F5:  BAI Autonomic
#   F6:  SAS Indifference & Inertia
#   F7:  BAI Dizziness
#   F8:  SAS Cognitive Apathy
#   F9:  SAS Behavioural Apathy
#   F10: IDS+BAI Somatic (Sleep)
#
# Invariance levels tested:
#   1. Configural: Same factor structure across waves
#   2. Metric (Weak): Equal factor loadings
#   3. Scalar (Strong): Equal intercepts
#   4. Strict: Equal residual variances
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "lavaan", "ggtext")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

# Single output directory
output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

config <- list(
  analysis_name = "NESDO_invariance",
  figure_dpi = 300
)

# THREE SCALE COLOURS
scale_colours <- list(
  Apathy = "#228B22",    # GREEN - SAS

  BAI = "#DC143C",       # RED
  IDS = "#4169E1"        # BLUE
)

# Factor labels (consistent with c2)
factor_label_map <- c(
  "F1"  = "IDS Low Mood & Anhedonia",
  "F2"  = "BAI Fear",
  "F3"  = "BAI Tremor",
  "F4"  = "IDS+SAS Fatigue",
  "F5"  = "BAI Autonomic",
  "F6"  = "SAS Indifference & Inertia",
  "F7"  = "BAI Dizziness",
  "F8"  = "SAS Cognitive Apathy",
  "F9"  = "SAS Behavioural Apathy",
  "F10" = "IDS+BAI Somatic (Sleep)"
)

# Factor category for coloring
factor_category <- c(
  "F1" = "IDS", "F2" = "BAI", "F3" = "BAI", "F4" = "IDS",
  "F5" = "BAI", "F6" = "Apathy", "F7" = "BAI", "F8" = "Apathy",
  "F9" = "Apathy", "F10" = "IDS"
)

# ==============================================================================
# LOAD AND PREPARE DATA
# ==============================================================================

cat("Loading NESDO data...\n")

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
wave_m <- read_csv("../data_cleaned/nesdo/b1_02_wave_M_2year.csv", show_col_types = FALSE)
wave_e <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv", show_col_types = FALSE)

prepare_wave_data <- function(df, apathy_prefix, bai_prefix, ids_prefix, wave_label) {
  apathy_old <- paste0(apathy_prefix, sprintf("%02d", 1:14))
  bai_old <- paste0(bai_prefix, sprintf("%02d", 1:21))
  ids_old <- c(paste0(ids_prefix, sprintf("%02d", 1:8)), paste0(ids_prefix, 10:28))

  apathy_new <- paste0("AS", sprintf("%02d", 1:14))
  bai_new <- paste0("BAI", sprintf("%02d", 1:21))
  ids_new <- c(paste0("IDS", sprintf("%02d", 1:8)), paste0("IDS", 10:28))

  df_out <- df %>% select(pident, any_of(c(apathy_old, bai_old, ids_old)))

  for (i in 1:14) {
    if (apathy_old[i] %in% names(df_out)) {
      names(df_out)[names(df_out) == apathy_old[i]] <- apathy_new[i]
    }
  }
  for (i in 1:21) {
    if (bai_old[i] %in% names(df_out)) {
      names(df_out)[names(df_out) == bai_old[i]] <- bai_new[i]
    }
  }
  for (i in seq_along(ids_old)) {
    if (ids_old[i] %in% names(df_out)) {
      names(df_out)[names(df_out) == ids_old[i]] <- ids_new[i]
    }
  }

  df_out$wave <- wave_label
  df_out %>% mutate(across(starts_with(c("AS", "BAI", "IDS")), ~ifelse(. < 0, NA, .)))
}

data_A <- prepare_wave_data(baseline, "AAss", "ABai", "aids", "Baseline")
data_M <- prepare_wave_data(wave_m, "mass", "mbai", "mids", "2-Year")
data_E <- prepare_wave_data(wave_e, "eass", "ebai", "eids", "6-Year")

cat("Data prepared:\n")
cat("  Baseline:", nrow(data_A), "cases\n")
cat("  2-Year:", nrow(data_M), "cases\n")
cat("  6-Year:", nrow(data_E), "cases\n")

data_combined <- bind_rows(data_A, data_M, data_E)
data_combined$wave <- factor(data_combined$wave, levels = c("Baseline", "2-Year", "6-Year"))

cat("  Combined:", nrow(data_combined), "total observations\n")

# ==============================================================================
# DEFINE MODEL (10-factor based on EFA, top 3-4 items per factor)
# ==============================================================================
# Using simplified model with top-loading items for computational tractability
# Full model with all items may not converge in multi-group CFA

model <- '
  # F1: IDS Low Mood & Anhedonia (top items)
  F1 =~ IDS05 + IDS08 + IDS06 + IDS10 + IDS19

  # F2: BAI Fear (top items)
  F2 =~ BAI17 + BAI09 + BAI05 + BAI16 + BAI14

  # F3: BAI Tremor (top items)
  F3 =~ BAI12 + BAI13 + BAI03

  # F4: IDS+SAS Fatigue (top items)
  F4 =~ IDS28 + IDS18 + IDS23 + AS08

  # F5: BAI Autonomic (top items)
  F5 =~ BAI02 + BAI20 + BAI21

  # F6: SAS Indifference & Inertia (top items)
  F6 =~ AS11 + AS10 + AS12 + AS13

  # F7: BAI Dizziness (top items)
  F7 =~ BAI08 + BAI06

  # F8: SAS Cognitive Apathy (top items)
  F8 =~ AS01 + AS02 + AS06

  # F9: SAS Behavioural Apathy (top items)
  F9 =~ AS04 + AS07 + AS05

  # F10: IDS+BAI Somatic/Sleep (top items)
  F10 =~ IDS04 + IDS01 + IDS03 + BAI18
'

# ==============================================================================
# MEASUREMENT INVARIANCE TESTING
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("=== MEASUREMENT INVARIANCE TESTING (10-Factor Model) ===\n")
cat(rep("=", 70), "\n", sep = "")

results <- list()
fit_summary <- tibble()

# 1. Configural Invariance
cat("\n1. CONFIGURAL INVARIANCE (same factor structure)\n")
cat(rep("-", 50), "\n", sep = "")

tryCatch({
  fit_configural <- cfa(model, data = data_combined, group = "wave",
                         missing = "fiml", std.lv = TRUE)

  indices <- fitMeasures(fit_configural, c("chisq", "df", "cfi", "tli", "rmsea", "srmr"))
  cat(sprintf("  Chi-square: %.2f (df = %.0f)\n", indices["chisq"], indices["df"]))
  cat(sprintf("  CFI: %.3f, TLI: %.3f\n", indices["cfi"], indices["tli"]))
  cat(sprintf("  RMSEA: %.3f, SRMR: %.3f\n", indices["rmsea"], indices["srmr"]))

  results$configural <- fit_configural
  fit_summary <- bind_rows(fit_summary, tibble(
    Model = "Configural", ChiSq = indices["chisq"], df = indices["df"],
    CFI = indices["cfi"], TLI = indices["tli"], RMSEA = indices["rmsea"], SRMR = indices["srmr"]
  ))
}, error = function(e) {
  cat("  Error:", e$message, "\n")
})

# 2. Metric Invariance
cat("\n2. METRIC INVARIANCE (equal factor loadings)\n")
cat(rep("-", 50), "\n", sep = "")

tryCatch({
  fit_metric <- cfa(model, data = data_combined, group = "wave",
                     group.equal = c("loadings"), missing = "fiml", std.lv = TRUE)

  indices <- fitMeasures(fit_metric, c("chisq", "df", "cfi", "tli", "rmsea", "srmr"))
  cat(sprintf("  Chi-square: %.2f (df = %.0f)\n", indices["chisq"], indices["df"]))
  cat(sprintf("  CFI: %.3f, TLI: %.3f\n", indices["cfi"], indices["tli"]))
  cat(sprintf("  RMSEA: %.3f, SRMR: %.3f\n", indices["rmsea"], indices["srmr"]))

  results$metric <- fit_metric
  fit_summary <- bind_rows(fit_summary, tibble(
    Model = "Metric", ChiSq = indices["chisq"], df = indices["df"],
    CFI = indices["cfi"], TLI = indices["tli"], RMSEA = indices["rmsea"], SRMR = indices["srmr"]
  ))

  if (!is.null(results$configural)) {
    delta_cfi <- indices["cfi"] - fitMeasures(results$configural, "cfi")
    delta_rmsea <- indices["rmsea"] - fitMeasures(results$configural, "rmsea")
    cat(sprintf("  ΔCFI: %.4f, ΔRMSEA: %.4f\n", delta_cfi, delta_rmsea))
    cat(sprintf("  --> %s\n", ifelse(delta_cfi > -0.01, "METRIC INVARIANCE SUPPORTED", "Metric invariance may not hold")))
  }
}, error = function(e) {
  cat("  Error:", e$message, "\n")
})

# 3. Scalar Invariance
cat("\n3. SCALAR INVARIANCE (equal intercepts)\n")
cat(rep("-", 50), "\n", sep = "")

tryCatch({
  fit_scalar <- cfa(model, data = data_combined, group = "wave",
                     group.equal = c("loadings", "intercepts"), missing = "fiml", std.lv = TRUE)

  indices <- fitMeasures(fit_scalar, c("chisq", "df", "cfi", "tli", "rmsea", "srmr"))
  cat(sprintf("  Chi-square: %.2f (df = %.0f)\n", indices["chisq"], indices["df"]))
  cat(sprintf("  CFI: %.3f, TLI: %.3f\n", indices["cfi"], indices["tli"]))
  cat(sprintf("  RMSEA: %.3f, SRMR: %.3f\n", indices["rmsea"], indices["srmr"]))

  results$scalar <- fit_scalar
  fit_summary <- bind_rows(fit_summary, tibble(
    Model = "Scalar", ChiSq = indices["chisq"], df = indices["df"],
    CFI = indices["cfi"], TLI = indices["tli"], RMSEA = indices["rmsea"], SRMR = indices["srmr"]
  ))

  if (!is.null(results$metric)) {
    delta_cfi <- indices["cfi"] - fitMeasures(results$metric, "cfi")
    delta_rmsea <- indices["rmsea"] - fitMeasures(results$metric, "rmsea")
    cat(sprintf("  ΔCFI: %.4f, ΔRMSEA: %.4f\n", delta_cfi, delta_rmsea))
    cat(sprintf("  --> %s\n", ifelse(delta_cfi > -0.01, "SCALAR INVARIANCE SUPPORTED", "Scalar invariance may not hold")))
  }
}, error = function(e) {
  cat("  Error:", e$message, "\n")
})

# 4. Strict Invariance
cat("\n4. STRICT INVARIANCE (equal residual variances)\n")
cat(rep("-", 50), "\n", sep = "")

tryCatch({
  fit_strict <- cfa(model, data = data_combined, group = "wave",
                     group.equal = c("loadings", "intercepts", "residuals"),
                     missing = "fiml", std.lv = TRUE)

  indices <- fitMeasures(fit_strict, c("chisq", "df", "cfi", "tli", "rmsea", "srmr"))
  cat(sprintf("  Chi-square: %.2f (df = %.0f)\n", indices["chisq"], indices["df"]))
  cat(sprintf("  CFI: %.3f, TLI: %.3f\n", indices["cfi"], indices["tli"]))
  cat(sprintf("  RMSEA: %.3f, SRMR: %.3f\n", indices["rmsea"], indices["srmr"]))

  results$strict <- fit_strict
  fit_summary <- bind_rows(fit_summary, tibble(
    Model = "Strict", ChiSq = indices["chisq"], df = indices["df"],
    CFI = indices["cfi"], TLI = indices["tli"], RMSEA = indices["rmsea"], SRMR = indices["srmr"]
  ))

  if (!is.null(results$scalar)) {
    delta_cfi <- indices["cfi"] - fitMeasures(results$scalar, "cfi")
    delta_rmsea <- indices["rmsea"] - fitMeasures(results$scalar, "rmsea")
    cat(sprintf("  ΔCFI: %.4f, ΔRMSEA: %.4f\n", delta_cfi, delta_rmsea))
    cat(sprintf("  --> %s\n", ifelse(delta_cfi > -0.01, "STRICT INVARIANCE SUPPORTED", "Strict invariance may not hold")))
  }
}, error = function(e) {
  cat("  Error:", e$message, "\n")
})

# ==============================================================================
# SUMMARY TABLE
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("=== MEASUREMENT INVARIANCE SUMMARY ===\n")
cat(rep("=", 70), "\n", sep = "")

if (nrow(fit_summary) > 0) {
  # Chi-square difference tests between successive models
  cat("\n--- Chi-Square Difference Tests ---\n")
  chisq_tests <- tibble(
    Comparison = character(),
    Delta_ChiSq = numeric(),
    Delta_df = numeric(),
    p_value = numeric()
  )

  model_pairs <- list(
    list("Configural", "Metric", "configural", "metric"),
    list("Metric", "Scalar", "metric", "scalar"),
    list("Scalar", "Strict", "scalar", "strict")
  )

  for (pair in model_pairs) {
    if (!is.null(results[[pair[[3]]]]) && !is.null(results[[pair[[4]]]])) {
      tryCatch({
        diff_test <- anova(results[[pair[[3]]]], results[[pair[[4]]]])
        delta_chisq <- diff_test[["Chisq diff"]][2]
        delta_df <- diff_test[["Df diff"]][2]
        p_val <- diff_test[["Pr(>Chisq)"]][2]
        cat(sprintf("  %s vs %s: Δχ² = %.2f, Δdf = %.0f, p = %.4f\n",
                    pair[[1]], pair[[2]], delta_chisq, delta_df, p_val))
        chisq_tests <- bind_rows(chisq_tests, tibble(
          Comparison = paste0(pair[[1]], " vs ", pair[[2]]),
          Delta_ChiSq = round(delta_chisq, 3),
          Delta_df = delta_df,
          p_value = p_val
        ))
      }, error = function(e) {
        cat(sprintf("  %s vs %s: Error - %s\n", pair[[1]], pair[[2]], e$message))
      })
    }
  }

  fit_summary <- fit_summary %>%
    mutate(
      Delta_CFI = CFI - lag(CFI),
      Delta_RMSEA = RMSEA - lag(RMSEA),
      Supported = case_when(
        is.na(Delta_CFI) ~ "Baseline",
        Delta_CFI > -0.01 & Delta_RMSEA < 0.015 ~ "YES",
        TRUE ~ "NO"
      )
    )

  # Merge chi-square difference test results into summary
  if (nrow(chisq_tests) > 0) {
    fit_summary$ChiSq_diff <- c(NA, chisq_tests$Delta_ChiSq)
    fit_summary$df_diff <- c(NA, chisq_tests$Delta_df)
    fit_summary$p_diff <- c(NA, chisq_tests$p_value)
  }

  fit_summary_display <- fit_summary %>%
    mutate(across(c(ChiSq, CFI, TLI, RMSEA, SRMR), ~round(., 3)),
           across(c(Delta_CFI, Delta_RMSEA), ~round(., 4)))

  print(as.data.frame(fit_summary_display), row.names = FALSE)

  write_csv(fit_summary, file.path(output_dir, "g2_measurement_invariance_01_invariance_summary.csv"))
  cat("\nSaved:", file.path(output_dir, "g2_measurement_invariance_01_invariance_summary.csv"), "\n")
}

# ==============================================================================
# FIGURE 1: INVARIANCE FIT COMPARISON
# ==============================================================================

cat("\n=== Generating Figures ===\n")

if (nrow(fit_summary) > 0) {
  fit_long <- fit_summary %>%
    select(Model, CFI, TLI, RMSEA, SRMR) %>%
    pivot_longer(cols = -Model, names_to = "Index", values_to = "Value") %>%
    mutate(Model = factor(Model, levels = c("Configural", "Metric", "Scalar", "Strict")))

  ref_lines <- tibble(
    Index = c("CFI", "TLI", "RMSEA", "SRMR"),
    Good = c(0.95, 0.95, 0.06, 0.08),
    Acceptable = c(0.90, 0.90, 0.08, 0.10)
  )

  fit_plot <- fit_long %>%
    ggplot(aes(x = Model, y = Value, group = 1)) +
    geom_line(color = "#4575b4", linewidth = 1) +
    geom_point(size = 4, color = "#4575b4") +
    geom_text(aes(label = sprintf("%.3f", Value)), vjust = -1, size = 3) +
    geom_hline(data = ref_lines, aes(yintercept = Good), linetype = "dashed", color = "green4") +
    geom_hline(data = ref_lines, aes(yintercept = Acceptable), linetype = "dotted", color = "orange") +
    facet_wrap(~Index, scales = "free_y", ncol = 2) +
    labs(title = "Measurement invariance: fit indices (10-factor model)",
         subtitle = "Dashed = good fit, dotted = acceptable",
         x = "Invariance model", y = "Value") +
    theme_minimal(base_size = 10) +
    theme(plot.title.position = "plot",
          plot.title = element_text(face = "bold", size = 12),
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(face = "bold"),
          plot.background = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA))

  ggsave(file.path(output_dir, "g2_measurement_invariance_fig1_invariance_fit.pdf"),
         plot = fit_plot, width = 9, height = 7, units = "in", dpi = config$figure_dpi)

  cat("Saved:", file.path(output_dir, "g2_measurement_invariance_fig1_invariance_fit.png"), "\n")
}

# ==============================================================================
# FIGURE 2: DELTA CFI PLOT
# ==============================================================================

if (nrow(fit_summary) > 1) {
  delta_plot_data <- fit_summary %>%
    filter(!is.na(Delta_CFI)) %>%
    mutate(Model = factor(Model, levels = c("Metric", "Scalar", "Strict")),
           Color = ifelse(Delta_CFI > -0.01, "Supported", "Not Supported"))

  delta_plot <- delta_plot_data %>%
    ggplot(aes(x = Model, y = Delta_CFI, fill = Color)) +
    geom_col(width = 0.6) +
    geom_hline(yintercept = -0.01, linetype = "dashed", color = "red", linewidth = 1) +
    geom_text(aes(label = sprintf("%.4f", Delta_CFI)),
              vjust = ifelse(delta_plot_data$Delta_CFI > 0, -0.5, 1.5), size = 4) +
    scale_fill_manual(values = c("Supported" = "#4daf4a", "Not Supported" = "#e41a1c")) +
    labs(title = "ΔCFI for measurement invariance tests",
         subtitle = "Dashed line = -0.01 criterion (Chen, 2007)",
         x = "Comparison", y = "ΔCFI", fill = "Invariance") +
    theme_minimal(base_size = 11) +
    theme(plot.title.position = "plot",
          plot.title = element_text(face = "bold", size = 12),
          legend.position = "top",
          plot.background = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA)) +
    coord_cartesian(ylim = c(min(delta_plot_data$Delta_CFI) - 0.005, 0.005))

  ggsave(file.path(output_dir, "g2_measurement_invariance_fig2_delta_cfi.pdf"),
         plot = delta_plot, width = 8, height = 5, units = "in", dpi = config$figure_dpi)

  cat("Saved:", file.path(output_dir, "g2_measurement_invariance_fig2_delta_cfi.png"), "\n")
}

# ==============================================================================
# LATENT FACTOR MEANS
# ==============================================================================

if (!is.null(results$scalar)) {
  cat("\n")
  cat(rep("=", 70), "\n", sep = "")
  cat("=== LATENT FACTOR MEANS BY WAVE ===\n")
  cat(rep("=", 70), "\n", sep = "")

  params <- parameterEstimates(results$scalar)
  factors <- paste0("F", 1:10)

  latent_means <- params %>%
    filter(op == "~1", lhs %in% factors) %>%
    select(Factor = lhs, group, Estimate = est, SE = se, pvalue) %>%
    mutate(
      Wave = case_when(group == 1 ~ "Baseline", group == 2 ~ "2-Year", group == 3 ~ "6-Year"),
      Sig = case_when(pvalue < 0.001 ~ "***", pvalue < 0.01 ~ "**", pvalue < 0.05 ~ "*", TRUE ~ ""),
      Factor_Label = factor_label_map[Factor]
    ) %>%
    select(Wave, Factor, Factor_Label, Estimate, SE, Sig)

  cat("\nLatent Mean Differences from Baseline:\n")
  print(as.data.frame(latent_means %>% filter(Wave != "Baseline") %>%
                        mutate(Estimate = round(Estimate, 3), SE = round(SE, 3))), row.names = FALSE)

  write_csv(latent_means, file.path(output_dir, "g2_measurement_invariance_02_latent_means.csv"))
  cat("\nSaved:", file.path(output_dir, "g2_measurement_invariance_02_latent_means.csv"), "\n")

  # Latent means plot
  latent_means_plot <- latent_means %>%
    mutate(
      Wave = factor(Wave, levels = c("Baseline", "2-Year", "6-Year")),
      Factor = factor(Factor, levels = factors),
      Category = factor_category[as.character(Factor)]
    ) %>%
    ggplot(aes(x = Wave, y = Estimate, color = Category, group = Factor)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_line(linewidth = 1) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = Estimate - 1.96*SE, ymax = Estimate + 1.96*SE), width = 0.1) +
    facet_wrap(~Factor_Label, ncol = 5, scales = "free_y") +
    scale_color_manual(values = c("Apathy" = scale_colours$Apathy,
                                   "BAI" = scale_colours$BAI,
                                   "IDS" = scale_colours$IDS),
                       labels = c("Apathy" = "SAS", "BAI" = "BAI", "IDS" = "IDS")) +
    labs(title = "Latent factor mean changes across waves",
         subtitle = "Baseline = 0 (reference). Error bars = 95% CI",
         x = "Wave", y = "Latent mean", color = "Scale") +
    theme_minimal(base_size = 10) +
    theme(plot.title.position = "plot",
          plot.title = element_text(face = "bold", size = 12),
          strip.text = element_text(size = 7),
          legend.position = "top",
          plot.background = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA))

  ggsave(file.path(output_dir, "g2_measurement_invariance_fig3_latent_means.pdf"),
         plot = latent_means_plot, width = 14, height = 8, units = "in", dpi = config$figure_dpi)

  cat("Saved:", file.path(output_dir, "g2_measurement_invariance_fig3_latent_means.png"), "\n")
}

# ==============================================================================
# SAVE DETAILED RESULTS
# ==============================================================================

sink(file.path(output_dir, "g2_measurement_invariance_03_invariance_detailed.txt"))
cat("MEASUREMENT INVARIANCE ANALYSIS - 10-FACTOR MODEL\n")
cat("NESDO Longitudinal Data (DAP 25-43)\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat(rep("=", 70), "\n\n", sep = "")

cat("SAMPLE SIZES:\n")
cat("  Baseline:", sum(data_combined$wave == "Baseline"), "\n")
cat("  2-Year:", sum(data_combined$wave == "2-Year"), "\n")
cat("  6-Year:", sum(data_combined$wave == "6-Year"), "\n\n")

cat("MODEL: 10-factor structure based on EFA (simplified for invariance testing)\n\n")
for (f in names(factor_label_map)) {
  cat(sprintf("  %s: %s\n", f, factor_label_map[f]))
}
cat("\n")

if (nrow(fit_summary) > 0) {
  cat("FIT SUMMARY:\n")
  print(as.data.frame(fit_summary_display), row.names = FALSE)
}
sink()

cat("\nSaved:", file.path(output_dir, "g2_measurement_invariance_03_invariance_detailed.txt"), "\n")
