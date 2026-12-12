# ==============================================================================
# g7_cross_cohort_prediction_sfig5.R
# Supplementary Figure S5: Cross-cohort apathy prediction (4 panels)
# ==============================================================================
#
# Assembles the 4-panel prediction figure from the prediction model outputs (extra/extra_prediction_pipeline.R):
#   A: k-sweep (AUC + R^2 by number of features)
#   B: ROC curve (all features vs top-k)
#   C: Predicted vs observed SAS total (both cohorts)
#   D: Calibration plot (decile bins)
#
# Depends on: extra/extra_prediction_pipeline.R outputs
#
# Reads:
#   outputs/extra/extra_prediction_03a_nesdo2nesda_k_sweep.csv
#   outputs/extra/extra_prediction_04_model_comparison.csv
#   Raw data for ROC/scatter/calibration recomputation
#
# Outputs:
#   outputs/manuscript/sfig5_cross_cohort_prediction.pdf/.pdf
#
# ==============================================================================

required_packages <- c("tidyverse", "glmnet", "pROC", "patchwork")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
manuscript_dir <- "outputs/manuscript"
dir.create(manuscript_dir, showWarnings = FALSE, recursive = TRUE)

config <- list(figure_dpi = 300, sas_cutoff = 14, seed = 42)

# Publication colours
col_blue <- "#2471A3"
col_red  <- "#C0392B"
col_gray <- "grey60"

theme_nature <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(color = "grey40", size = base_size - 2),
      axis.text = element_text(size = base_size - 1, color = "black"),
      axis.title = element_text(size = base_size),
      strip.text = element_text(face = "bold", size = base_size),
      plot.background = element_rect(fill = "white", color = NA),
      legend.background = element_rect(fill = "white", color = NA),
      legend.position = "bottom"
    )
}

clean_var <- function(x) ifelse(is.numeric(x) & x < 0, NA_real_, as.numeric(x))

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("Loading data...\n")

# Raw data for model recomputation
nesdo_bl <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)
nesda_e  <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",
                     show_col_types = FALSE)

# Feature column mapping
ids_nums <- c(1:8, 10:28)
ids_dst <- paste0("IDS", sprintf("%02d", ids_nums))
bai_dst <- paste0("BAI", sprintf("%02d", 1:21))
common_features <- c(ids_dst, bai_dst)

# NESDO
ids_src_nesdo <- paste0("aids", sprintf("%02d", ids_nums))
bai_src_nesdo <- paste0("ABai", sprintf("%02d", 1:21))

nesdo_features <- nesdo_bl %>%
  select(pident, all_of(ids_src_nesdo), all_of(bai_src_nesdo), aAssscal)
names(nesdo_features)[match(ids_src_nesdo, names(nesdo_features))] <- ids_dst
names(nesdo_features)[match(bai_src_nesdo, names(nesdo_features))] <- bai_dst
nesdo_features <- nesdo_features %>%
  mutate(across(all_of(c(ids_dst, bai_dst)), clean_var),
         sas_total = clean_var(aAssscal),
         clinical_apathy = as.integer(clean_var(aAssscal) >= config$sas_cutoff)) %>%
  select(-aAssscal)

# NESDA Wave E
ids_src_nesda <- paste0("eids", sprintf("%02d", ids_nums))
bai_src_nesda <- paste0("ebai", sprintf("%02d", 1:21))

nesda_features <- nesda_e %>%
  select(pident, all_of(ids_src_nesda), all_of(bai_src_nesda), eassscal)
names(nesda_features)[match(ids_src_nesda, names(nesda_features))] <- ids_dst
names(nesda_features)[match(bai_src_nesda, names(nesda_features))] <- bai_dst
nesda_features <- nesda_features %>%
  mutate(across(all_of(c(ids_dst, bai_dst)), clean_var),
         sas_total = clean_var(eassscal),
         clinical_apathy = as.integer(clean_var(eassscal) >= config$sas_cutoff)) %>%
  select(-eassscal)

train_data <- nesdo_features %>%
  select(all_of(c(common_features, "sas_total", "clinical_apathy"))) %>%
  drop_na()
val_data <- nesda_features %>%
  select(all_of(c(common_features, "sas_total", "clinical_apathy"))) %>%
  drop_na()

cat(sprintf("Train (NESDO): N = %d, Validation (NESDA): N = %d\n",
            nrow(train_data), nrow(val_data)))

# Load mRMR rankings
rankings <- read_csv(file.path(output_dir, "extra/extra_prediction_02_mrmr_rankings.csv"),
                     show_col_types = FALSE)
optimal_k <- 5
top_k <- rankings %>% arrange(Median_Rank) %>% head(optimal_k) %>% pull(Feature)

# ==============================================================================
# TRAIN MODELS
# ==============================================================================

cat("Training elastic net models...\n")
set.seed(config$seed)

X_train <- as.matrix(train_data[, common_features])
X_val   <- as.matrix(val_data[, common_features])
X_train_k <- as.matrix(train_data[, top_k])
X_val_k   <- as.matrix(val_data[, top_k])

# Full model (all features) - logistic
cv_full_log <- cv.glmnet(X_train, train_data$clinical_apathy,
                          family = "binomial", alpha = 0.5, nfolds = 10,
                          type.measure = "auc")
pred_full <- predict(cv_full_log, newx = X_val, s = "lambda.min",
                      type = "response")[, 1]
roc_full <- roc(val_data$clinical_apathy, pred_full, quiet = TRUE)

# Top-k model - logistic
cv_k_log <- cv.glmnet(X_train_k, train_data$clinical_apathy,
                       family = "binomial", alpha = 0.5, nfolds = 10,
                       type.measure = "auc")
pred_k <- predict(cv_k_log, newx = X_val_k, s = "lambda.min",
                   type = "response")[, 1]
roc_k <- roc(val_data$clinical_apathy, pred_k, quiet = TRUE)

# Full model - linear (for predicted vs observed)
cv_full_lin <- cv.glmnet(X_train, train_data$sas_total,
                          family = "gaussian", alpha = 0.5, nfolds = 10)
pred_train_lin <- predict(cv_full_lin, newx = X_train, s = "lambda.min")[, 1]
pred_val_lin   <- predict(cv_full_lin, newx = X_val, s = "lambda.min")[, 1]

cat(sprintf("Full AUC = %.3f, Top-%d AUC = %.3f\n",
            auc(roc_full), optimal_k, auc(roc_k)))

# ==============================================================================
# PANEL A: K-SWEEP
# ==============================================================================

cat("Panel A: k-sweep...\n")

k_sweep <- read_csv(file.path(output_dir, "extra/extra_prediction_03_mrmr_k_sweep.csv"),
                    show_col_types = FALSE)

k_long <- k_sweep %>%
  filter(!is.na(Val_AUC)) %>%
  pivot_longer(cols = c(Val_AUC, Val_R2),
               names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = recode(Metric,
                          "Val_AUC" = "AUC (classification)",
                          "Val_R2"  = "R\u00b2 (regression)"))

panel_a <- ggplot(k_long, aes(x = k, y = Value, color = Metric)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1) +
  geom_vline(xintercept = optimal_k, linetype = "dashed",
             color = col_gray, linewidth = 0.4) +
  annotate("text", x = optimal_k + 1.5,
           y = min(k_long$Value, na.rm = TRUE) + 0.02,
           label = paste0("k = ", optimal_k),
           hjust = 0, size = 3.5, color = "black") +
  scale_color_manual(values = c("AUC (classification)" = col_red,
                                 "R\u00b2 (regression)" = col_blue)) +
  scale_x_continuous(breaks = seq(0, 50, by = 10)) +
  scale_y_continuous(limits = c(0, 0.85), breaks = seq(0, 0.8, by = 0.2)) +
  labs(x = "Number of symptom features (k)",
       y = "External validation performance",
       color = NULL) +
  theme_nature(base_size = 11) +
  theme(
    legend.position = c(0.72, 0.45),
    legend.key.width = unit(8, "mm"),
    legend.text = element_text(size = 9)
  )

# ==============================================================================
# PANEL B: ROC CURVES
# ==============================================================================

cat("Panel B: ROC curves...\n")

roc_to_df <- function(roc_obj, label) {
  tibble(FPR = 1 - roc_obj$specificities,
         TPR = roc_obj$sensitivities,
         Model = label) %>%
    filter(!is.na(FPR), !is.na(TPR)) %>%
    arrange(FPR, TPR)
}

roc_df <- bind_rows(
  roc_to_df(roc_full,
            sprintf("All %d features (AUC = %.2f)", length(common_features), auc(roc_full))),
  roc_to_df(roc_k,
            sprintf("Top %d features (AUC = %.2f)", optimal_k, auc(roc_k)))
)
roc_df$Model <- factor(roc_df$Model, levels = unique(roc_df$Model))

panel_b <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = col_gray, linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  scale_color_manual(values = c(col_red, col_blue)) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), expand = c(0.02, 0.02)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), expand = c(0.02, 0.02)) +
  labs(x = "False positive rate",
       y = "True positive rate",
       color = NULL) +
  coord_equal() +
  theme_nature(base_size = 11) +
  theme(
    legend.position = c(0.62, 0.15),
    legend.key.width = unit(8, "mm"),
    legend.text = element_text(size = 8.5),
    legend.spacing.y = unit(1, "mm")
  )

# ==============================================================================
# PANEL C: PREDICTED VS OBSERVED
# ==============================================================================

cat("Panel C: predicted vs observed...\n")

nesdo_r  <- cor(train_data$sas_total, pred_train_lin)
nesdo_r2 <- 1 - sum((train_data$sas_total - pred_train_lin)^2) /
  sum((train_data$sas_total - mean(train_data$sas_total))^2)
nesda_r  <- cor(val_data$sas_total, pred_val_lin)
nesda_r2 <- 1 - sum((val_data$sas_total - pred_val_lin)^2) /
  sum((val_data$sas_total - mean(val_data$sas_total))^2)

scatter_data <- tibble(
  Observed  = c(train_data$sas_total, val_data$sas_total),
  Predicted = c(pred_train_lin, pred_val_lin),
  Cohort    = factor(c(rep("NESDO (train)", nrow(train_data)),
                       rep("NESDA (validation)", nrow(val_data))),
                     levels = c("NESDO (train)", "NESDA (validation)"))
)

ann_label <- sprintf(
  "NESDO: r = %.2f, R\u00b2 = %.2f (N = %d)\nNESDA: r = %.2f, R\u00b2 = %.2f (N = %d)",
  nesdo_r, nesdo_r2, nrow(train_data),
  nesda_r, nesda_r2, nrow(val_data))

panel_c <- ggplot(scatter_data, aes(x = Observed, y = Predicted, color = Cohort)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = col_gray, linewidth = 0.3) +
  geom_point(alpha = 0.15, size = 0.8, stroke = 0) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.7, alpha = 0.15) +
  scale_color_manual(values = c("NESDO (train)" = col_red,
                                 "NESDA (validation)" = col_blue)) +
  annotate("text", x = 1, y = max(scatter_data$Predicted, na.rm = TRUE) - 0.5,
           label = ann_label, hjust = 0, vjust = 1, size = 3.2,
           color = "grey30", lineheight = 1.2) +
  coord_equal(xlim = c(0, 35), ylim = c(0, 35)) +
  labs(x = "Observed SAS total",
       y = "Predicted SAS total",
       color = NULL) +
  theme_nature(base_size = 11) +
  theme(
    legend.position = c(0.78, 0.12),
    legend.key.size = unit(4, "mm"),
    legend.text = element_text(size = 9)
  )

# ==============================================================================
# PANEL D: CALIBRATION
# ==============================================================================

cat("Panel D: calibration...\n")

n_bins <- 10
cal_data <- tibble(prob = pred_full,
                    actual = val_data$clinical_apathy) %>%
  mutate(bin = ntile(prob, n_bins)) %>%
  group_by(bin) %>%
  summarise(
    mean_predicted = mean(prob),
    mean_observed  = mean(actual),
    n = n(),
    se = sqrt(mean_observed * (1 - mean_observed) / n),
    .groups = "drop"
  )

panel_d <- ggplot(cal_data, aes(x = mean_predicted, y = mean_observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = col_gray, linewidth = 0.3) +
  geom_errorbar(aes(ymin = pmax(0, mean_observed - 1.96 * se),
                     ymax = pmin(1, mean_observed + 1.96 * se)),
                width = 0.02, color = "grey50", linewidth = 0.4) +
  geom_point(size = 3, color = col_red) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), expand = c(0.02, 0.02)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), expand = c(0.02, 0.02)) +
  labs(x = "Predicted probability",
       y = "Observed prevalence") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_nature(base_size = 11)

# ==============================================================================
# COMBINE 4 PANELS
# ==============================================================================

cat("Combining panels...\n")

fig_s5 <- (panel_a + panel_b) / (panel_c + panel_d) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.background = element_rect(fill = "white", color = NA)
    )
  ) &
  theme(plot.tag = element_text(size = 14, face = "bold"))

ggsave(file.path(manuscript_dir, "sfig5_cross_cohort_prediction.pdf"), fig_s5,
       width = 14, height = 12, dpi = config$figure_dpi)
ggsave(file.path(manuscript_dir, "sfig5_cross_cohort_prediction.pdf"), fig_s5,
       width = 14, height = 12)
cat("Saved: outputs/manuscript/sfig5_cross_cohort_prediction.pdf/.pdf\n")

cat("\nDone.\n")
