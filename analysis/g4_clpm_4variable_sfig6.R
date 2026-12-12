# ==============================================================================
# g4_clpm_4variable_sfig6.R
# Full 4-Variable Cross-Lagged Panel Model (Sensitivity Analysis)
# ==============================================================================
#
# Purpose: Test ALL bidirectional cross-lagged paths among apathy, anhedonia,
#          sadness, and anxiety simultaneously in a single lavaan CLPM.
#
# Rationale: p10 tested separate bivariate CLPMs (apathy <-> each symptom).
#            This script runs one unified model to confirm that the
#            apathy -> anhedonia path survives when controlling for shared
#            variance among all four constructs.
#
# Design: 4 variables x 3 waves = 12 observed variables
#         Each variable at t+1 is regressed on ALL variables at t
#         Contemporaneous residual covariances allowed within each wave
#
# Data: NESDO cohort, 3 waves (Baseline, 2-Year, 6-Year)
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "lavaan", "patchwork")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

config <- list(
  anhedonia_definition = "narrow",
  figure_dpi = 300
)

# ==============================================================================
# LOAD AND PREPARE DATA (same as p10)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("p10b: FULL 4-VARIABLE CROSS-LAGGED PANEL MODEL\n")
cat(rep("=", 70), "\n", sep = "")

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
wave_m <- read_csv("../data_cleaned/nesdo/b1_02_wave_M_2year.csv", show_col_types = FALSE)
wave_e <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv", show_col_types = FALSE)

clean_var <- function(x) ifelse(x < 0, NA, x)

# Item definitions (same as p10)
bai_fear_items <- c("ABai04", "ABai05", "ABai09", "ABai10", "ABai11",
                    "ABai14", "ABai15", "ABai16", "ABai17")

ids_anhedonia_items <- switch(config$anhedonia_definition,
  "broad"    = c("aids17", "aids19", "aids20"),  # IDS19 + IDS21 + IDS22 (Felger/Zwiep)
  "two_item" = c("aids17", "aids19"),            # IDS19 + IDS21: drops sex (Zhao ADAM 2026)
  "narrow"   = c("aids19"),                       # IDS21 only
  c("aids19")
)

ids_sadness_items <- c("aids05", "aids10", "aids16")

compute_scale <- function(df, items, min_valid_prop = 0.5) {
  item_data <- df %>% select(any_of(items)) %>% mutate(across(everything(), clean_var))
  n_items <- ncol(item_data)
  if (n_items == 0) return(rep(NA, nrow(df)))
  min_valid <- ceiling(n_items * min_valid_prop)
  apply(item_data, 1, function(row) {
    if (sum(!is.na(row)) >= min_valid) mean(row, na.rm = TRUE) else NA
  })
}

# Build wide-format data
sem_data <- baseline %>%
  transmute(
    pident = pident,
    apathy_t1 = clean_var(aAssscal),
    anhedonia_t1 = compute_scale(baseline, ids_anhedonia_items),
    sadness_t1 = compute_scale(baseline, ids_sadness_items),
    anxiety_t1 = compute_scale(baseline, bai_fear_items)
  ) %>%
  inner_join(
    wave_m %>% transmute(
      pident = pident,
      apathy_t2 = clean_var(massscal),
      anhedonia_t2 = compute_scale(wave_m, gsub("^a", "m", ids_anhedonia_items)),
      sadness_t2 = compute_scale(wave_m, gsub("^a", "m", ids_sadness_items)),
      anxiety_t2 = compute_scale(wave_m, tolower(gsub("^A", "m", bai_fear_items)))
    ),
    by = "pident"
  ) %>%
  inner_join(
    wave_e %>% transmute(
      pident = pident,
      apathy_t3 = clean_var(eassscal),
      anhedonia_t3 = compute_scale(wave_e, gsub("^a", "e", ids_anhedonia_items)),
      sadness_t3 = compute_scale(wave_e, gsub("^a", "e", ids_sadness_items)),
      anxiety_t3 = compute_scale(wave_e, tolower(gsub("^A", "e", bai_fear_items)))
    ),
    by = "pident"
  )

# Standardize all variables
sem_data_z <- sem_data %>% mutate(across(-pident, ~scale(.)[,1]))

cat("\nSample size (all 3 waves complete):", nrow(sem_data), "participants\n")
cat("Variables: apathy, anhedonia, sadness, anxiety × 3 timepoints = 12 observed\n\n")

# ==============================================================================
# FULL 4-VARIABLE CLPM
# ==============================================================================

cat(rep("=", 70), "\n", sep = "")
cat("FULL CROSS-LAGGED PANEL MODEL\n")
cat(rep("=", 70), "\n\n", sep = "")

# Model specification:
# - Each variable at t+1 regressed on ALL 4 variables at t
# - Autoregressive paths (stability): apathy_t2 ~ apathy_t1, etc.
# - Cross-lagged paths: apathy_t2 ~ anhedonia_t1, anhedonia_t2 ~ apathy_t1, etc.
# - Residual covariances within each wave

full_clpm <- '
  # === T1 -> T2 PATHS ===

  # Autoregressive (stability)
  apathy_t2    ~ ap_ap1*apathy_t1
  anhedonia_t2 ~ an_an1*anhedonia_t1
  sadness_t2   ~ sa_sa1*sadness_t1
  anxiety_t2   ~ ax_ax1*anxiety_t1

  # Cross-lagged: Apathy -> Others
  anhedonia_t2 ~ ap_an1*apathy_t1
  sadness_t2   ~ ap_sa1*apathy_t1
  anxiety_t2   ~ ap_ax1*apathy_t1

  # Cross-lagged: Anhedonia -> Others
  apathy_t2    ~ an_ap1*anhedonia_t1
  sadness_t2   ~ an_sa1*anhedonia_t1
  anxiety_t2   ~ an_ax1*anhedonia_t1

  # Cross-lagged: Sadness -> Others
  apathy_t2    ~ sa_ap1*sadness_t1
  anhedonia_t2 ~ sa_an1*sadness_t1
  anxiety_t2   ~ sa_ax1*sadness_t1

  # Cross-lagged: Anxiety -> Others
  apathy_t2    ~ ax_ap1*anxiety_t1
  anhedonia_t2 ~ ax_an1*anxiety_t1
  sadness_t2   ~ ax_sa1*anxiety_t1

  # === T2 -> T3 PATHS ===

  # Autoregressive (stability)
  apathy_t3    ~ ap_ap2*apathy_t2
  anhedonia_t3 ~ an_an2*anhedonia_t2
  sadness_t3   ~ sa_sa2*sadness_t2
  anxiety_t3   ~ ax_ax2*anxiety_t2

  # Cross-lagged: Apathy -> Others
  anhedonia_t3 ~ ap_an2*apathy_t2
  sadness_t3   ~ ap_sa2*apathy_t2
  anxiety_t3   ~ ap_ax2*apathy_t2

  # Cross-lagged: Anhedonia -> Others
  apathy_t3    ~ an_ap2*anhedonia_t2
  sadness_t3   ~ an_sa2*anhedonia_t2
  anxiety_t3   ~ an_ax2*anhedonia_t2

  # Cross-lagged: Sadness -> Others
  apathy_t3    ~ sa_ap2*sadness_t2
  anhedonia_t3 ~ sa_an2*sadness_t2
  anxiety_t3   ~ sa_ax2*sadness_t2

  # Cross-lagged: Anxiety -> Others
  apathy_t3    ~ ax_ap2*anxiety_t2
  anhedonia_t3 ~ ax_an2*anxiety_t2
  sadness_t3   ~ ax_sa2*anxiety_t2

  # === CONTEMPORANEOUS RESIDUAL COVARIANCES ===

  # T1 covariances (freely estimated)
  apathy_t1    ~~ anhedonia_t1 + sadness_t1 + anxiety_t1
  anhedonia_t1 ~~ sadness_t1 + anxiety_t1
  sadness_t1   ~~ anxiety_t1

  # T2 residual covariances
  apathy_t2    ~~ anhedonia_t2 + sadness_t2 + anxiety_t2
  anhedonia_t2 ~~ sadness_t2 + anxiety_t2
  sadness_t2   ~~ anxiety_t2

  # T3 residual covariances
  apathy_t3    ~~ anhedonia_t3 + sadness_t3 + anxiety_t3
  anhedonia_t3 ~~ sadness_t3 + anxiety_t3
  sadness_t3   ~~ anxiety_t3
'

fit_full <- sem(full_clpm, data = sem_data_z, missing = "fiml",
                estimator = "MLR")

cat("Model fit:\n")
fit_measures <- fitMeasures(fit_full, c("chisq", "df", "pvalue",
                                         "cfi", "tli", "rmsea",
                                         "rmsea.ci.lower", "rmsea.ci.upper",
                                         "srmr", "bic"))
for (nm in names(fit_measures)) {
  cat(sprintf("  %-20s %8.3f\n", nm, fit_measures[nm]))
}

# ==============================================================================
# EXTRACT AND FORMAT RESULTS
# ==============================================================================

# Extract all parameters
params <- parameterEstimates(fit_full, standardized = TRUE)

# Identify cross-lagged paths (regressions with labelled parameters)
cross_lagged <- params %>%
  filter(op == "~", label != "") %>%
  mutate(
    # Parse labels to identify from/to/period
    period = ifelse(grepl("1$", label), "T1 -> T2", "T2 -> T3"),
    from_var = case_when(
      grepl("^ap_", label) ~ "Apathy",
      grepl("^an_", label) ~ "Anhedonia",
      grepl("^sa_", label) ~ "Sadness",
      grepl("^ax_", label) ~ "Anxiety"
    ),
    to_var = case_when(
      grepl("_ap[12]$", label) ~ "Apathy",
      grepl("_an[12]$", label) ~ "Anhedonia",
      grepl("_sa[12]$", label) ~ "Sadness",
      grepl("_ax[12]$", label) ~ "Anxiety"
    ),
    path_type = ifelse(from_var == to_var, "Autoregressive", "Cross-lagged"),
    std_beta = std.all,
    sig = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.01 ~ "**",
      pvalue < 0.05 ~ "*",
      pvalue < 0.1 ~ ".",
      TRUE ~ ""
    )
  ) %>%
  select(from_var, to_var, period, path_type, est, se, z, pvalue, std_beta, sig, label)

# Apply FDR correction to cross-lagged paths only
cl_paths <- cross_lagged %>% filter(path_type == "Cross-lagged")
cl_paths$fdr <- p.adjust(cl_paths$pvalue, method = "BH")
cl_paths$fdr_sig <- case_when(
  cl_paths$fdr < 0.001 ~ "***",
  cl_paths$fdr < 0.01 ~ "**",
  cl_paths$fdr < 0.05 ~ "*",
  cl_paths$fdr < 0.1 ~ ".",
  TRUE ~ ""
)

# Print results
cat("\n\nAUTOREGRESSIVE (STABILITY) PATHS:\n")
cat(rep("-", 70), "\n", sep = "")
ar_paths <- cross_lagged %>% filter(path_type == "Autoregressive")
for (i in 1:nrow(ar_paths)) {
  r <- ar_paths[i, ]
  cat(sprintf("  %-12s %s: beta = %6.3f (SE = %.3f), std = %6.3f, p = %.4f %s\n",
              r$from_var, r$period, r$est, r$se, r$std_beta, r$pvalue, r$sig))
}

cat("\n\nCROSS-LAGGED PATHS (all 12 per period):\n")
cat(rep("-", 70), "\n", sep = "")
for (p in c("T1 -> T2", "T2 -> T3")) {
  cat(sprintf("\n  %s:\n", p))
  period_paths <- cl_paths %>% filter(period == p) %>% arrange(from_var, to_var)
  for (i in 1:nrow(period_paths)) {
    r <- period_paths[i, ]
    cat(sprintf("    %-12s -> %-12s: std = %6.3f, p = %.4f, FDR = %.4f %s\n",
                r$from_var, r$to_var, r$std_beta, r$pvalue, r$fdr, r$fdr_sig))
  }
}

# ==============================================================================
# SAVE RESULTS
# ==============================================================================

# Full cross-lagged results table
cl_export <- cl_paths %>%
  select(from_var, to_var, period, std_beta, se, pvalue, fdr, fdr_sig) %>%
  mutate(across(where(is.numeric), ~round(., 4)))

write_csv(cl_export, file.path(output_dir, "g4_clpm_4variable_01_full_clpm_cross_lagged.csv"))
cat("\nSaved:", file.path(output_dir, "g4_clpm_4variable_01_full_clpm_cross_lagged.csv"), "\n")

# Autoregressive paths
ar_export <- ar_paths %>%
  select(from_var, period, std_beta, se, pvalue, sig) %>%
  mutate(across(where(is.numeric), ~round(., 4)))

write_csv(ar_export, file.path(output_dir, "g4_clpm_4variable_02_full_clpm_autoregressive.csv"))
cat("Saved:", file.path(output_dir, "g4_clpm_4variable_02_full_clpm_autoregressive.csv"), "\n")

# Fit indices
fit_df <- tibble(
  index = names(fit_measures),
  value = round(as.numeric(fit_measures), 4)
)
write_csv(fit_df, file.path(output_dir, "g4_clpm_4variable_03_full_clpm_fit.csv"))
cat("Saved:", file.path(output_dir, "g4_clpm_4variable_03_full_clpm_fit.csv"), "\n")

# ==============================================================================
# FIGURE: CROSS-LAGGED HEATMAP
# ==============================================================================

cat("\n=== Generating figure ===\n")

# Build heatmap of cross-lagged effects (from rows, to columns)
heatmap_data <- cl_paths %>%
  mutate(
    from_label = factor(from_var, levels = c("Apathy", "Anhedonia", "Sadness", "Anxiety")),
    to_label = factor(to_var, levels = c("Apathy", "Anhedonia", "Sadness", "Anxiety")),
    sig_label = ifelse(fdr < 0.05, sprintf("%.2f%s", std_beta, fdr_sig),
                       sprintf("%.2f", std_beta)),
    text_color = ifelse(fdr < 0.05, "black", "gray50")
  )

make_heatmap <- function(data, period_label) {
  d <- data %>% filter(period == period_label)
  ggplot(d, aes(x = to_label, y = from_label, fill = std_beta)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = sig_label, color = text_color), size = 3.5, fontface = "bold") +
    scale_color_identity() +
    scale_fill_gradient2(
      low = "#4575b4", mid = "white", high = "#d73027",
      midpoint = 0, limits = c(-0.3, 0.3),
      name = "Std. beta"
    ) +
    scale_x_discrete(position = "top") +
    labs(
      title = period_label,
      x = "Outcome at later time",
      y = "Predictor at earlier time"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
      axis.text.x = element_text(angle = 30, hjust = 0, face = "bold"),
      axis.text.y = element_text(face = "bold"),
      panel.grid = element_blank(),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

p1 <- make_heatmap(heatmap_data, "T1 -> T2")
p2 <- make_heatmap(heatmap_data, "T2 -> T3")

combined <- p1 + p2 +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Full 4-variable cross-lagged panel model: all bidirectional paths",
    subtitle = sprintf("NESDO 3-wave (n = %d) | Standardized betas | FDR-corrected | Bold = FDR < 0.05",
                       nrow(sem_data)),
    theme = theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9, color = "gray40"),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

ggsave(file.path(output_dir, "g4_clpm_4variable_fig1_full_clpm_heatmap.pdf"), plot = combined,
       width = 10, height = 5, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "g4_clpm_4variable_fig1_full_clpm_heatmap.png"), "\n")
