# ==============================================================================
# g5_change_correlates_fig6.R
# Spearman correlation matrix: what predicts apathy dimension change over 6yr?
# Change scores are residualised for baseline level to remove regression to mean
# ==============================================================================

library(tidyverse)
library(patchwork)

output_dir <- "outputs"

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("CORRELATES OF APATHY CHANGE\n")
cat(rep("=", 70), "\n", sep = "")

# Load per-person trajectory data (has z-scores and age)
traj <- read_csv("outputs/g5_change_correlates_02_individual_trajectories.csv", show_col_types = FALSE)

# Load baseline and 6-year data
baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
wave_e   <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv", show_col_types = FALSE)

clean_var <- function(x) ifelse(x < 0, NA, x)

# ==============================================================================
# BUILD PREDICTOR MATRIX
# ==============================================================================

# Merge trajectory change scores with baseline predictors
d <- traj %>%
  mutate(
    delta_sas_z = sas_6y_z - sas_bl_z,
    delta_F6_z  = F6_6y_z - F6_bl_z,
    delta_F8_z  = F8_6y_z - F8_bl_z,
    delta_F9_z  = F9_6y_z - F9_bl_z
  ) %>%
  left_join(
    baseline %>% transmute(
      pident,
      sex        = Sexe,
      education  = clean_var(aedu),
      ids_total  = clean_var(aAssscal),  # baseline apathy (for regression to mean)
      depression = clean_var(aidssev),
      anxiety    = clean_var(abaisev),
      mmse       = clean_var(ammsescal),
      whodas     = clean_var(ast32),
      whodas_d1  = clean_var(astdom1),
      whodas_d2  = clean_var(astdom2),
      whodas_d3  = clean_var(astdom3),
      whodas_d4  = clean_var(astdom4),
      whodas_d5  = clean_var(astdom5),
      whodas_d6  = clean_var(astdom6),
      bmi        = clean_var(abmi),
      n_meds     = clean_var(Nmed),
      antidep    = clean_var(antidepressant_fr),
      benzo      = clean_var(benzo),
      n_chronic  = clean_var(anumdisease),
      sas_bl_raw = clean_var(aAssscal)
    ),
    by = "pident"
  )

cat(sprintf("\nN = %d with complete trajectory data\n", nrow(d)))

# ==============================================================================
# RESIDUALISE CHANGE SCORES FOR BASELINE LEVEL
# ==============================================================================
# Regress each change score on its own baseline z-score, then take residuals.
# This removes regression-to-the-mean: the residualised change is orthogonal
# to baseline level, so correlations reflect genuine predictive associations.

cat("\nResidualising change scores for baseline level...\n")

d <- d %>%
  mutate(
    delta_sas_z = residuals(lm(delta_sas_z ~ sas_bl_z, data = ., na.action = na.exclude)),
    delta_F6_z  = residuals(lm(delta_F6_z  ~ F6_bl_z,  data = ., na.action = na.exclude)),
    delta_F8_z  = residuals(lm(delta_F8_z  ~ F8_bl_z,  data = ., na.action = na.exclude)),
    delta_F9_z  = residuals(lm(delta_F9_z  ~ F9_bl_z,  data = ., na.action = na.exclude))
  )

cat("Change scores residualised on baseline level.\n")

# Define predictor columns and labels
# Pain, CRP and IL-6 are not analysed here.
predictors <- tribble(
  ~var,          ~label,
  "age",         "Age",
  "education",   "Education",
  "depression",  "Depression severity (IDS)",
  "anxiety",     "Anxiety severity (BAI)",
  "mmse",        "Cognition (MMSE)",
  "whodas_d1",   "WHO-DAS D1: Cognition",
  "whodas_d2",   "WHO-DAS D2: Mobility",
  "whodas_d3",   "WHO-DAS D3: Self-care",
  "whodas_d4",   "WHO-DAS D4: Getting along",
  "whodas_d5",   "WHO-DAS D5: Household",
  "whodas_d6",   "WHO-DAS D6: Participation",
  "bmi",         "BMI",
  "n_meds",      "Number of medications",
  "n_chronic",   "Chronic diseases"
)

outcomes <- tribble(
  ~var,          ~label,
  "delta_sas_z", "Total SAS change",
  "delta_F9_z",  "F9 Behavioural change",
  "delta_F8_z",  "F8 Cognitive change",
  "delta_F6_z",  "F6 Indifference change"
)

# ==============================================================================
# COMPUTE SPEARMAN CORRELATIONS
# ==============================================================================

cat("\nComputing correlations (partial for age/education where applicable)...\n")

# Predictors that get zero-order correlations (no partialling)
zero_order_preds <- c("age", "education")

cor_results <- expand_grid(
  outcome = outcomes$var,
  predictor = predictors$var
) %>%
  rowwise() %>%
  mutate(
    result = list(tryCatch({
      df <- as.data.frame(d)
      if (predictor %in% zero_order_preds) {
        # Zero-order Spearman for age and education
        ct <- cor.test(df[[outcome]], df[[predictor]], method = "spearman", use = "complete.obs")
        list(rho = unname(ct$estimate), p = ct$p.value,
             n = sum(complete.cases(df[[outcome]], df[[predictor]])))
      } else {
        # Partial Spearman controlling for age + education
        cols <- c(outcome, predictor, "age", "education")
        dd <- df[, cols]
        dd <- dd[complete.cases(dd), ]
        pc <- ppcor::pcor.test(dd[[outcome]], dd[[predictor]],
                               dd[, c("age", "education")], method = "spearman")
        list(rho = pc$estimate, p = pc$p.value, n = nrow(dd))
      }
    }, error = function(e) list(rho = NA_real_, p = NA_real_, n = 0L))),
    rho = result$rho,
    p_value = result$p,
    n_obs = result$n
  ) %>%
  ungroup() %>%
  select(-result)

# FDR correction across all tests
cor_results$p_fdr <- p.adjust(cor_results$p_value, method = "BH")
cor_results$sig <- case_when(
  cor_results$p_fdr < 0.001 ~ "***",
  cor_results$p_fdr < 0.01  ~ "**",
  cor_results$p_fdr < 0.05  ~ "*",
  TRUE ~ ""
)

# Add labels
cor_results <- cor_results %>%
  left_join(outcomes %>% rename(outcome = var, outcome_label = label), by = "outcome") %>%
  left_join(predictors %>% rename(predictor = var, predictor_label = label), by = "predictor")

# Print table
cat("\nSpearman correlations (FDR-corrected):\n")
print(cor_results %>%
        select(outcome_label, predictor_label, rho, p_fdr, sig, n_obs) %>%
        mutate(across(where(is.numeric), ~round(., 3))) %>%
        as.data.frame())

write_csv(cor_results %>% select(outcome = outcome_label, predictor = predictor_label,
                                  rho, p_value, p_fdr, sig, n_obs),
          file.path(output_dir, "g5_change_correlates_03_change_correlates.csv"))
cat("\nSaved:", file.path(output_dir, "g5_change_correlates_03_change_correlates.csv"), "\n")

# ==============================================================================
# HEATMAP FIGURE
# ==============================================================================

cat("\n=== Generating heatmap ===\n")

# Build matrix for plotting
heat_data <- cor_results %>%
  mutate(
    outcome_label = factor(outcome_label, levels = rev(outcomes$label)),
    predictor_label = factor(predictor_label, levels = predictors$label),
    is_sig = p_fdr < 0.05,
    cell_label = ifelse(p_fdr < 0.05, paste0(sprintf("%.2f", rho), sig), "")
  )

theme_nature <- function(base_size = 8, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      axis.ticks        = element_line(color = "black", linewidth = 0.3),
      axis.ticks.length = unit(1.2, "mm"),
      axis.text         = element_text(color = "black", size = rel(0.95)),
      axis.title        = element_text(color = "black", size = rel(1)),
      axis.title.x      = element_text(margin = margin(t = 4)),
      axis.title.y      = element_text(angle = 90, margin = margin(r = 4)),
      panel.grid        = element_blank(),
      axis.line         = element_blank(),
      panel.background  = element_rect(fill = "white", color = NA),
      plot.background   = element_rect(fill = "white", color = NA),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.key.size   = unit(3, "mm"),
      legend.key.height = unit(2.5, "mm"),
      legend.text       = element_text(size = rel(0.85)),
      legend.title      = element_text(size = rel(0.9), face = "plain"),
      legend.margin     = margin(0, 0, 0, 0),
      strip.background  = element_blank(),
      strip.text        = element_text(size = rel(1), face = "plain", margin = margin(b = 3)),
      plot.margin       = margin(2, 4, 2, 2, "mm")
    )
}

fig <- ggplot(heat_data, aes(x = predictor_label, y = outcome_label, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = cell_label, fontface = ifelse(is_sig, "bold", "plain")), size = 8 / .pt) +
  # Vertical lines separating WHO-DAS domains from other predictors
  geom_vline(xintercept = c(5.5, 11.5), color = "black", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    limits = c(-0.35, 0.35), oob = scales::squish,
    name = "Partial \u03c1"
  ) +
  labs(
    title = "Baseline predictors of 6-year apathy change (adjusted for baseline level)",
    subtitle = sprintf("NESDO, N = %d; partial Spearman rho adjusted for age and education (except age/education themselves); * p < .05, ** p < .01, *** p < .001 (FDR)",
                        nrow(d)),
    x = NULL, y = NULL
  ) +
  theme_nature(base_size = 8) +
  theme(
    plot.title    = element_text(face = "bold", size = 9),
    plot.subtitle = element_text(size = 7, color = "grey40"),
    axis.text.x   = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y   = element_text(size = 7),
    axis.ticks    = element_blank(),
    panel.border  = element_blank(),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "g5_change_correlates_fig3_change_correlates.pdf"), fig,
       width = 11, height = 3, dpi = 300)
cat("Saved:", file.path(output_dir, "g5_change_correlates_fig3_change_correlates.png"), "\n")

# ==============================================================================
# FIGURE 3b: RAW CHANGE CORRELATES - SAS TOTAL + EFA FACTORS + PEDERSEN SUBSCALES
# ==============================================================================

cat("\n=== Computing raw SAS scores: EFA factors + Pedersen subscales ===\n")

clean_item <- function(x) ifelse(x < 0, NA, x)

# Helper: compute mean score from item columns
compute_subscale <- function(df, col_names, min_valid_prop = 0.5) {
  item_data <- df %>% select(any_of(col_names)) %>%
    mutate(across(everything(), ~ifelse(. < 0, NA, .)))
  n_items <- ncol(item_data)
  if (n_items == 0) return(rep(NA_real_, nrow(df)))
  min_valid <- ceiling(n_items * min_valid_prop)
  apply(item_data, 1, function(row) {
    if (sum(!is.na(row)) >= min_valid) mean(row, na.rm = TRUE) else NA_real_
  })
}

# --- EFA 3-factor items ---
factor_assignments <- read_csv("outputs/g2_efa_factor_assignments.csv", show_col_types = FALSE)
sas_factors <- factor_assignments %>% filter(category == "Apathy")

efa_defs <- list(
  F9 = sas_factors %>% filter(dominant_factor == 9) %>% pull(cfa_item),  # AS04, AS05, AS07
  F8 = sas_factors %>% filter(dominant_factor == 8) %>% pull(cfa_item),  # AS01, AS02, AS06
  F6 = sas_factors %>% filter(dominant_factor == 6) %>% pull(cfa_item)   # AS09-AS14
)

# --- Pedersen et al. (2012) 5-domain SAS subscales ---
pedersen_defs <- list(
  Cognitive     = c("AS01", "AS02", "AS06", "AS11"),
  Behavioural   = c("AS04", "AS05", "AS08", "AS09"),
  Indifference  = c("AS10", "AS13"),
  Motivation    = c("AS07", "AS12"),
  Insight       = c("AS03", "AS14")
)

# Convert AS## -> NESDO column names
as_to_col <- function(items, prefix) {
  nums <- as.integer(gsub("AS", "", items))
  paste0(prefix, sprintf("%02d", nums))
}

# Compute all subscale scores at baseline (AAss) and 6yr (eass)
bl_scores <- baseline %>% select(pident)
ey_scores <- wave_e %>% select(pident)

# SAS total
bl_scores$sas_total_bl <- clean_item(baseline$aAssscal)
ey_scores$sas_total_6y <- clean_item(wave_e$eassscal)

# EFA factors
for (nm in names(efa_defs)) {
  bl_scores[[paste0("efa_", nm, "_bl")]] <- compute_subscale(baseline, as_to_col(efa_defs[[nm]], "AAss"))
  ey_scores[[paste0("efa_", nm, "_6y")]] <- compute_subscale(wave_e, as_to_col(efa_defs[[nm]], "eass"))
}

# Pedersen subscales
for (nm in names(pedersen_defs)) {
  bl_scores[[paste0("ped_", nm, "_bl")]] <- compute_subscale(baseline, as_to_col(pedersen_defs[[nm]], "AAss"))
  ey_scores[[paste0("ped_", nm, "_6y")]] <- compute_subscale(wave_e, as_to_col(pedersen_defs[[nm]], "eass"))
}

# Merge with main data
d_raw <- d %>%
  left_join(bl_scores, by = "pident") %>%
  left_join(ey_scores, by = "pident")

# Define all outcome variables (change scores)
raw_outcomes <- tribble(
  ~bl_col,           ~yr_col,            ~label,
  "sas_total_bl",    "sas_total_6y",     "SAS total",
  "efa_F9_bl",       "efa_F9_6y",        "EFA: F9 Behavioural apathy",
  "efa_F8_bl",       "efa_F8_6y",        "EFA: F8 Cognitive apathy",
  "efa_F6_bl",       "efa_F6_6y",        "EFA: F6 Indifference & inertia",
  "ped_Cognitive_bl",    "ped_Cognitive_6y",    "Pedersen: Cognitive",
  "ped_Behavioural_bl",  "ped_Behavioural_6y",  "Pedersen: Behavioural",
  "ped_Indifference_bl", "ped_Indifference_6y", "Pedersen: Indifference",
  "ped_Motivation_bl",   "ped_Motivation_6y",   "Pedersen: Motivation",
  "ped_Insight_bl",      "ped_Insight_6y",      "Pedersen: Insight"
)

# Compute raw change and residualise for baseline level
for (i in seq_len(nrow(raw_outcomes))) {
  delta_col <- paste0("delta_", i)
  raw_outcomes$delta_var[i] <- delta_col
  d_raw[[delta_col]] <- d_raw[[raw_outcomes$yr_col[i]]] - d_raw[[raw_outcomes$bl_col[i]]]
  valid <- !is.na(d_raw[[delta_col]]) & !is.na(d_raw[[raw_outcomes$bl_col[i]]])
  if (sum(valid) > 10) {
    fit <- lm(d_raw[[delta_col]] ~ d_raw[[raw_outcomes$bl_col[i]]], na.action = na.exclude)
    d_raw[[delta_col]][valid] <- residuals(fit)[valid]
  }
}

cat("Raw change scores computed and residualised.\n")
cat(sprintf("  Outcomes: %s\n", paste(raw_outcomes$label, collapse = ", ")))

# Spearman correlations (partial for age/education where applicable)
cat("\nComputing correlations (partial for age/education where applicable)...\n")

raw_cor <- expand_grid(
  outcome_idx = seq_len(nrow(raw_outcomes)),
  predictor = predictors$var
) %>%
  rowwise() %>%
  mutate(
    delta_col = raw_outcomes$delta_var[outcome_idx],
    outcome_label = raw_outcomes$label[outcome_idx],
    result = list(tryCatch({
      df <- as.data.frame(d_raw)
      if (predictor %in% zero_order_preds) {
        ct <- cor.test(df[[delta_col]], df[[predictor]], method = "spearman", use = "complete.obs")
        list(rho = unname(ct$estimate), p = ct$p.value,
             n = sum(complete.cases(df[[delta_col]], df[[predictor]])))
      } else {
        cols <- c(delta_col, predictor, "age", "education")
        dd <- df[, cols]
        dd <- dd[complete.cases(dd), ]
        pc <- ppcor::pcor.test(dd[[delta_col]], dd[[predictor]],
                               dd[, c("age", "education")], method = "spearman")
        list(rho = pc$estimate, p = pc$p.value, n = nrow(dd))
      }
    }, error = function(e) list(rho = NA_real_, p = NA_real_, n = 0L))),
    rho = result$rho,
    p_value = result$p,
    n_obs = result$n
  ) %>%
  ungroup() %>%
  select(-result, -delta_col, -outcome_idx)

raw_cor$p_fdr <- p.adjust(raw_cor$p_value, method = "BH")
raw_cor$sig <- case_when(
  raw_cor$p_fdr < 0.001 ~ "***",
  raw_cor$p_fdr < 0.01  ~ "**",
  raw_cor$p_fdr < 0.05  ~ "*",
  TRUE ~ ""
)

raw_cor <- raw_cor %>%
  left_join(predictors %>% rename(predictor = var, predictor_label = label), by = "predictor")

# Build heatmap
raw_heat <- raw_cor %>%
  mutate(
    outcome_label = factor(outcome_label, levels = rev(raw_outcomes$label)),
    predictor_label = factor(predictor_label, levels = predictors$label),
    is_sig = p_fdr < 0.05,
    cell_label = ifelse(p_fdr < 0.05, paste0(sprintf("%.2f", rho), sig), "")
  )

fig_raw <- ggplot(raw_heat, aes(x = predictor_label, y = outcome_label, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = cell_label, fontface = ifelse(is_sig, "bold", "plain")), size = 11 / .pt) +
  # Horizontal lines separating SAS total / EFA factors / Pedersen subscales
  geom_hline(yintercept = c(5.5, 8.5), color = "black", linewidth = 0.5) +
  # Vertical lines separating WHO-DAS domains from other predictors
  geom_vline(xintercept = c(5.5, 11.5), color = "black", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    limits = c(-0.35, 0.35), oob = scales::squish,
    name = "Partial \u03c1"
  ) +
  labs(
    title = "Baseline predictors of 6-year SAS change (raw scores, adjusted for baseline level)",
    subtitle = sprintf("NESDO, N = %d; partial Spearman rho adjusted for age and education (except age/education themselves); * p < .05, ** p < .01, *** p < .001 (FDR)",
                        nrow(d_raw)),
    x = NULL, y = NULL
  ) +
  theme_nature(base_size = 11) +
  theme(
    plot.title    = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9, color = "grey40"),
    axis.text.x   = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y   = element_text(size = 10),
    axis.ticks    = element_blank(),
    panel.border  = element_blank(),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "g5_change_correlates_fig3_change_correlates_raw.pdf"), fig_raw,
       width = 11, height = 5, dpi = 300)
cat("Saved:", file.path(output_dir, "g5_change_correlates_fig3_change_correlates_raw.png"), "\n")

# Save to manuscript folder (main Figure 8)
manuscript_dir <- file.path(output_dir, "manuscript")
ggsave(file.path(manuscript_dir, "fig6_change_correlates.pdf"), fig_raw,
       width = 14, height = 6, dpi = 300)
ggsave(file.path(manuscript_dir, "fig6_change_correlates.pdf"), fig_raw,
       width = 14, height = 6)
cat("Saved:", file.path(manuscript_dir, "fig6_change_correlates.png"), "\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("STRONGEST CORRELATES (FDR < .05):\n")
cat(rep("=", 70), "\n", sep = "")

sig_results <- cor_results %>%
  filter(p_fdr < 0.05) %>%
  arrange(outcome_label, p_fdr) %>%
  select(outcome_label, predictor_label, rho, p_fdr)

if (nrow(sig_results) > 0) {
  print(sig_results %>% mutate(across(where(is.numeric), ~round(., 3))) %>% as.data.frame())
} else {
  cat("  No correlations survived FDR correction.\n")
}
