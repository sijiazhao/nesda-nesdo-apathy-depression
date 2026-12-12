# ==============================================================================
# extra_prediction_pipeline.R
# Predicting apathy from non-apathy features (exploratory)
# ==============================================================================
#
# Purpose: Can we predict (a) clinical apathy status (SAS >= 14) and
# (b) continuous SAS total score from individual IDS/BAI items and demographics
# - WITHOUT using any SAS items?
#
# Design:
#   Train on NESDO baseline (N ~ 388) -> Validate on NESDA Wave E (N ~ 1835)
#   Features: 28 IDS + 21 BAI items + age, education, sex (52 candidates)
#   5 feature ranking methods -> elastic net regularised regression
#
# Output files:
#   - outputs/extra/extra_prediction_01_feature_overview.csv
#   - outputs/extra/extra_prediction_02_mrmr_rankings.csv
#   - outputs/extra/extra_prediction_03_mrmr_k_sweep.csv
#   - outputs/extra/extra_prediction_04_model_comparison.csv        (incl. LOOCV)
#   - outputs/extra/extra_prediction_05_elastic_net_coefficients.csv
#   - outputs/extra/extra_prediction_fig1_mrmr_rankings.png
#   - outputs/extra/extra_prediction_fig2_k_sweep.png
#   - outputs/extra/extra_prediction_fig3_roc_curves.png            (incl. LOOCV ROC)
#   - outputs/extra/extra_prediction_fig4_predicted_vs_observed.png
#   - outputs/extra/extra_prediction_fig5_coefficient_importance.png
#   - outputs/extra/extra_prediction_fig6_calibration.png
#
# Manuscript outputs:
#   - outputs/manuscript/fig9_extra_prediction_prediction.png/.pdf  (composite: k-sweep + coefficients)
#   - outputs/manuscript/table4_extra_prediction_prediction_model.csv
#   - outputs/manuscript/supp_extra_prediction_fig1_mrmr_rankings.png
#   - outputs/manuscript/supp_extra_prediction_fig3_roc_curves.png
#   - outputs/manuscript/supp_extra_prediction_fig4_predicted_vs_observed.png
#   - outputs/manuscript/supp_extra_prediction_fig6_calibration.png
#   - outputs/manuscript/supp_table_extra_prediction_coefficients.csv
#   - outputs/manuscript/supp_table_extra_prediction_mrmr_rankings.csv
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "glmnet", "pROC", "patchwork", "praznik", "randomForest")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs/extra"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

config <- list(
  figure_dpi = 300,
  sas_cutoff = 14,
  seed = 42,
  alpha_grid = seq(0, 1, by = 0.1),
  nfolds = 10,
  mrmr_k_values = 1:52
)

set.seed(config$seed)

clean_var <- function(x) ifelse(x < 0, NA, x)

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("APATHY PREDICTION MODEL (EXPLORATORY)\n")
cat(rep("=", 70), "\n", sep = "")
cat("Train on NESDO baseline -> Validate on NESDA Wave E\n")
cat("Symptom items + demographics only (no biomarkers)\n\n")

# ==============================================================================
# LOAD DATA
# ==============================================================================

nesdo <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                   show_col_types = FALSE)
nesda_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",
                     show_col_types = FALSE)
nesda_a <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)

nesda_e <- nesda_e %>%
  left_join(nesda_a %>% select(pident, Sexe, Age, aeducat), by = "pident")

cat(sprintf("NESDO baseline: N = %d\n", nrow(nesdo)))
cat(sprintf("NESDA Wave E:   N = %d\n", nrow(nesda_e)))

# ==============================================================================
# FEATURE ENGINEERING - ITEM LEVEL
# ==============================================================================

cat("\n--- Building item-level feature matrices ---\n")

ids_nums <- c(paste0("0", 1:8), 10:28)
bai_nums <- sprintf("%02d", 1:21)

build_item_features <- function(df, prefix, cohort_name) {

  find <- function(patterns) {
    for (p in patterns) {
      m <- grep(p, names(df), ignore.case = TRUE, value = TRUE)
      if (length(m) > 0) return(m[1])
    }
    return(NA_character_)
  }

  feat <- tibble(pident = df$pident)

  sas_var <- find(c(paste0("^", prefix, "assscal$"), paste0("^", prefix, "Assscal$")))
  if (!is.na(sas_var)) {
    feat$sas_total <- clean_var(df[[sas_var]])
    feat$clinical_apathy <- as.integer(feat$sas_total >= config$sas_cutoff)
  }

  ids_found <- 0
  for (num in ids_nums) {
    std_name <- paste0("IDS", num)
    var_name <- find(c(paste0("^", prefix, "ids", num, "$")))
    if (!is.na(var_name)) {
      feat[[std_name]] <- clean_var(df[[var_name]])
      ids_found <- ids_found + 1
    }
  }

  ids9a <- find(c(paste0("^", prefix, "ids09a$"), paste0("^", prefix, "ids9a$")))
  ids9b <- find(c(paste0("^", prefix, "ids09b$"), paste0("^", prefix, "ids9b$")))
  if (!is.na(ids9a) && !is.na(ids9b)) {
    a_val <- clean_var(df[[ids9a]])
    b_val <- clean_var(df[[ids9b]])
    feat$IDS09 <- pmax(a_val, b_val, na.rm = TRUE)
    ids_found <- ids_found + 1
  }

  bai_found <- 0
  for (num in bai_nums) {
    std_name <- paste0("BAI", num)
    var_name <- find(c(paste0("^", prefix, "bai", num, "$"),
                       paste0("^", prefix, "Bai", num, "$")))
    if (!is.na(var_name)) {
      feat[[std_name]] <- clean_var(df[[var_name]])
      bai_found <- bai_found + 1
    }
  }

  age_var <- find(c("^age$", "^Age$"))
  if (!is.na(age_var)) feat$age <- df[[age_var]]

  sex_var <- find(c("^Sexe$", "^sexe$"))
  if (!is.na(sex_var)) feat$female <- as.integer(df[[sex_var]] == 2)

  edu_var <- find(c(paste0("^", prefix, "educat$"), "^aeducat$",
                    "^Opleidin$", "^educat$"))
  if (!is.na(edu_var)) feat$education <- clean_var(df[[edu_var]])

  cat(sprintf("  %s: %d IDS items, %d BAI items, %d total features\n",
              cohort_name, ids_found, bai_found, ncol(feat) - 3))

  return(feat)
}

nesdo_feat <- build_item_features(nesdo, "a", "NESDO")
nesda_feat <- build_item_features(nesda_e, "e", "NESDA")

# ==============================================================================
# HARMONISE FEATURES
# ==============================================================================

cat("\n--- Harmonising features across cohorts ---\n")

outcome_cols <- c("pident", "sas_total", "clinical_apathy")
nesdo_pred_cols <- setdiff(names(nesdo_feat), outcome_cols)
nesda_pred_cols <- setdiff(names(nesda_feat), outcome_cols)
common_features <- intersect(nesdo_pred_cols, nesda_pred_cols)

n_ids <- sum(grepl("^IDS", common_features))
n_bai <- sum(grepl("^BAI", common_features))
n_demo <- length(common_features) - n_ids - n_bai

cat(sprintf("IDS items:     %d\n", n_ids))
cat(sprintf("BAI items:     %d\n", n_bai))
cat(sprintf("Demographics:  %s\n",
            paste(common_features[!grepl("^IDS|^BAI", common_features)], collapse = ", ")))
cat(sprintf("Total:         %d features\n", length(common_features)))

# Complete cases - training (NESDO) and validation (NESDA)
train_data <- nesdo_feat %>% select(all_of(c(outcome_cols, common_features))) %>% drop_na()
val_data <- nesda_feat %>% select(all_of(c(outcome_cols, common_features))) %>% drop_na()

cat(sprintf("\nTraining (NESDO baseline):  N = %d (%.1f%% clinical apathy)\n",
            nrow(train_data), 100 * mean(train_data$clinical_apathy)))
cat(sprintf("Validation (NESDA Wave E): N = %d (%.1f%% clinical apathy)\n",
            nrow(val_data), 100 * mean(val_data$clinical_apathy)))

# Feature overview
feature_overview <- tibble(
  Feature = common_features,
  Type = case_when(
    grepl("^IDS", common_features) ~ "IDS item",
    grepl("^BAI", common_features) ~ "BAI item",
    TRUE ~ "Demographic"
  ),
  NESDA_N = sapply(common_features, function(f) sum(!is.na(nesda_feat[[f]]))),
  NESDA_Mean = sapply(common_features, function(f)
    round(mean(nesda_feat[[f]], na.rm = TRUE), 2)),
  NESDO_N = sapply(common_features, function(f) sum(!is.na(nesdo_feat[[f]]))),
  NESDO_Mean = sapply(common_features, function(f)
    round(mean(nesdo_feat[[f]], na.rm = TRUE), 2))
)
write_csv(feature_overview, file.path(output_dir, "extra_prediction_01_feature_overview.csv"))
cat("Saved:", file.path(output_dir, "extra_prediction_01_feature_overview.csv"), "\n")

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

fit_elastic_net <- function(X_train, y_train, X_val, y_val,
                             family, type_measure, label) {
  cat(sprintf("\n--- %s ---\n", label))
  cat(sprintf("  Train: N = %d, p = %d\n", nrow(X_train), ncol(X_train)))
  cat(sprintf("  Val:   N = %d\n", nrow(X_val)))

  best_alpha <- 0.5
  best_metric <- ifelse(type_measure == "auc", 0, Inf)

  for (a in config$alpha_grid) {
    cv_fit <- cv.glmnet(X_train, y_train, family = family, alpha = a,
                         nfolds = config$nfolds, type.measure = type_measure)
    if (type_measure == "auc") {
      metric <- max(cv_fit$cvm)
      if (metric > best_metric) { best_alpha <- a; best_metric <- metric }
    } else {
      metric <- min(cv_fit$cvm)
      if (metric < best_metric) { best_alpha <- a; best_metric <- metric }
    }
  }

  cv_final <- cv.glmnet(X_train, y_train, family = family, alpha = best_alpha,
                          nfolds = config$nfolds, type.measure = type_measure)

  cat(sprintf("  Best alpha: %.1f\n", best_alpha))
  if (type_measure == "auc") {
    cat(sprintf("  CV AUC at lambda.min: %.3f\n", max(cv_final$cvm)))
  } else {
    cat(sprintf("  CV RMSE at lambda.min: %.2f\n", sqrt(min(cv_final$cvm))))
  }

  if (family == "binomial") {
    val_pred <- predict(cv_final, newx = X_val, s = "lambda.min", type = "response")[, 1]
  } else {
    val_pred <- predict(cv_final, newx = X_val, s = "lambda.min")[, 1]
  }

  coefs <- as.matrix(coef(cv_final, s = "lambda.min"))
  coef_df <- tibble(Feature = rownames(coefs), Coefficient = coefs[, 1]) %>%
    filter(Feature != "(Intercept)")
  n_nonzero <- sum(coef_df$Coefficient != 0)
  cat(sprintf("  Non-zero coefficients: %d / %d\n", n_nonzero, nrow(coef_df)))

  list(cv_fit = cv_final, alpha = best_alpha, val_pred = val_pred, coef_df = coef_df)
}

get_metrics <- function(cm) {
  sens <- cm[2, 2] / sum(cm[, 2])
  spec <- cm[1, 1] / sum(cm[, 1])
  ppv <- cm[2, 2] / sum(cm[2, ])
  npv <- cm[1, 1] / sum(cm[1, ])
  acc <- sum(diag(cm)) / sum(cm)
  c(Sensitivity = sens, Specificity = spec, PPV = ppv, NPV = npv, Accuracy = acc)
}

# Item description lookup
item_labels <- c(
  IDS01 = "Falling asleep", IDS02 = "Sleep during the night",
  IDS03 = "Waking up too early", IDS04 = "Sleeping too much",
  IDS05 = "Feeling sad", IDS06 = "Feeling irritable",
  IDS07 = "Feeling anxious or tense", IDS08 = "Mood response to good events",
  IDS09 = "Appetite change", IDS10 = "Quality of mood",
  IDS11 = "Change in appetite", IDS12 = "Weight change",
  IDS13 = "Concentration/decision making", IDS14 = "View of myself",
  IDS15 = "View of my future", IDS16 = "Thoughts of death or suicide",
  IDS17 = "General interest", IDS18 = "Energy level",
  IDS19 = "Capacity for pleasure", IDS20 = "Interest in sex",
  IDS21 = "Feeling slowed down", IDS22 = "Feeling restless",
  IDS23 = "Aches and pains", IDS24 = "Other bodily symptoms",
  IDS25 = "Panic/phobic symptoms", IDS26 = "Constipation/diarrhea",
  IDS27 = "Interpersonal sensitivity", IDS28 = "Leaden paralysis/physical energy",
  BAI01 = "Numbness or tingling", BAI02 = "Feeling hot",
  BAI03 = "Wobbliness in legs", BAI04 = "Unable to relax",
  BAI05 = "Fear of worst happening", BAI06 = "Dizzy or lightheaded",
  BAI07 = "Heart pounding, racing", BAI08 = "Unsteady",
  BAI09 = "Terrified or afraid", BAI10 = "Nervous",
  BAI11 = "Feeling of choking", BAI12 = "Hands trembling",
  BAI13 = "Shaky, unsteady", BAI14 = "Fear of losing control",
  BAI15 = "Difficulty in breathing", BAI16 = "Fear of dying",
  BAI17 = "Scared", BAI18 = "Indigestion",
  BAI19 = "Faint, lightheaded", BAI20 = "Face flushed",
  BAI21 = "Hot, cold sweats",
  age = "Age", female = "Female sex", education = "Education level"
)

make_label <- function(feat) {
  desc <- item_labels[feat]
  ifelse(is.na(desc), feat, paste0(feat, ": ", desc))
}

# ==============================================================================
# STEP 1: MULTI-METHOD FEATURE RANKING (trained on NESDO baseline)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("STEP 1: FEATURE RANKING - 5 METHODS (trained on NESDO baseline)\n")
cat(rep("=", 70), "\n", sep = "")

cat(sprintf("Ranking input: N = %d, p = %d\n", nrow(train_data), length(common_features)))
cat(sprintf("Target: SAS total (continuous), clinical apathy: %d (%.1f%%)\n",
            sum(train_data$clinical_apathy),
            100 * mean(train_data$clinical_apathy)))

# --- Method 1: Spearman rho ---
cat("\n[1/5] Spearman rho with SAS total...\n")
spearman_cors <- sapply(common_features, function(f) {
  cor(train_data[[f]], train_data$sas_total, method = "spearman", use = "complete.obs")
})
rank_spearman <- tibble(
  Feature = names(sort(abs(spearman_cors), decreasing = TRUE)),
  Spearman_rho = spearman_cors[names(sort(abs(spearman_cors), decreasing = TRUE))],
  Rank_Spearman = seq_along(Feature)
)
cat(sprintf("  Top 5: %s\n", paste(head(rank_spearman$Feature, 5), collapse = ", ")))

# --- Method 2: Partial Spearman rho (SAS | IDS total) ---
cat("[2/5] Partial Spearman rho (SAS | IDS total)...\n")
ids_cols_train <- grep("^IDS", common_features, value = TRUE)
ids_total_train <- rowSums(train_data[ids_cols_train], na.rm = FALSE)

partial_cors <- sapply(common_features, function(f) {
  r_item_sas <- cor(rank(train_data[[f]]), rank(train_data$sas_total), use = "complete.obs")
  r_item_ids <- cor(rank(train_data[[f]]), rank(ids_total_train), use = "complete.obs")
  r_sas_ids  <- cor(rank(train_data$sas_total), rank(ids_total_train), use = "complete.obs")
  (r_item_sas - r_item_ids * r_sas_ids) /
    (sqrt(1 - r_item_ids^2) * sqrt(1 - r_sas_ids^2))
})
rank_partial <- tibble(
  Feature = names(sort(abs(partial_cors), decreasing = TRUE)),
  Partial_rho = partial_cors[names(sort(abs(partial_cors), decreasing = TRUE))],
  Rank_Partial = seq_along(Feature)
)
cat(sprintf("  Top 5: %s\n", paste(head(rank_partial$Feature, 5), collapse = ", ")))

# --- Method 3: mRMR (decile-discretised) ---
cat("[3/5] mRMR (decile-discretised SAS)...\n")
X_mrmr <- train_data %>% select(all_of(common_features)) %>% as.data.frame()
y_mrmr_decile <- factor(ntile(train_data$sas_total, 10))
mrmr_result <- MRMR(X_mrmr, y_mrmr_decile, k = ncol(X_mrmr))
rank_mrmr <- tibble(
  Feature = names(mrmr_result$score),
  mRMR_Score = mrmr_result$score,
  Rank_mRMR = seq_along(mrmr_result$score)
)
cat(sprintf("  Top 5: %s\n", paste(head(rank_mrmr$Feature, 5), collapse = ", ")))

# --- Method 4: Elastic net entry order ---
cat("[4/5] Elastic net entry order (lambda path)...\n")
X_enet <- as.matrix(train_data[common_features])
fit_path <- glmnet(X_enet, train_data$sas_total, family = "gaussian", alpha = 0.5)
entry_lambda <- sapply(common_features, function(f) {
  coefs <- fit_path$beta[f, ]
  nonzero <- which(coefs != 0)
  if (length(nonzero) == 0) return(0)
  fit_path$lambda[min(nonzero)]
})
rank_enet <- tibble(
  Feature = names(sort(entry_lambda, decreasing = TRUE)),
  Entry_lambda = sort(entry_lambda, decreasing = TRUE),
  Rank_ElasticNet = seq_along(Feature)
)
cat(sprintf("  Top 5: %s\n", paste(head(rank_enet$Feature, 5), collapse = ", ")))

# --- Method 5: Random forest permutation importance ---
cat("[5/5] Random forest permutation importance...\n")
set.seed(config$seed)
rf_fit <- randomForest(x = X_enet, y = train_data$sas_total,
                       ntree = 1000, importance = TRUE)
rf_imp <- importance(rf_fit, type = 1)  # %IncMSE
rank_rf <- tibble(
  Feature = rownames(rf_imp)[order(rf_imp[, 1], decreasing = TRUE)],
  RF_IncMSE = sort(rf_imp[, 1], decreasing = TRUE),
  Rank_RF = seq_along(Feature)
)
cat(sprintf("  Top 5: %s\n", paste(head(rank_rf$Feature, 5), collapse = ", ")))

# --- Combine all rankings ---
cat("\nCombining rankings...\n")
mrmr_rankings <- rank_spearman %>%
  select(Feature, Spearman_rho, Rank_Spearman) %>%
  left_join(rank_partial %>% select(Feature, Partial_rho, Rank_Partial), by = "Feature") %>%
  left_join(rank_mrmr %>% select(Feature, mRMR_Score, Rank_mRMR), by = "Feature") %>%
  left_join(rank_enet %>% select(Feature, Entry_lambda, Rank_ElasticNet), by = "Feature") %>%
  left_join(rank_rf %>% select(Feature, RF_IncMSE, Rank_RF), by = "Feature") %>%
  mutate(
    Median_Rank = apply(cbind(Rank_Spearman, Rank_Partial, Rank_mRMR,
                               Rank_ElasticNet, Rank_RF), 1, median),
    Mean_Rank = (Rank_Spearman + Rank_Partial + Rank_mRMR +
                   Rank_ElasticNet + Rank_RF) / 5,
    Type = case_when(
      grepl("^IDS", Feature) ~ "IDS item",
      grepl("^BAI", Feature) ~ "BAI item",
      TRUE ~ "Demographic"
    )
  ) %>%
  arrange(Median_Rank, Mean_Rank)

write_csv(mrmr_rankings, file.path(output_dir, "extra_prediction_02_mrmr_rankings.csv"))
cat("Saved:", file.path(output_dir, "extra_prediction_02_mrmr_rankings.csv"), "\n")

cat("\nTop 15 features (sorted by median rank across 5 methods):\n")
print(head(mrmr_rankings %>%
             select(Feature, Type, Rank_Spearman, Rank_Partial, Rank_mRMR,
                    Rank_ElasticNet, Rank_RF, Median_Rank), 15))

# Primary ranking for k-sweep: Spearman rho (simplest, transparent)
ranked_features <- rank_spearman$Feature

# ==============================================================================
# STEP 2: K-SWEEP - FIND OPTIMAL FEATURE SUBSET SIZE
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("STEP 2: K-SWEEP (mRMR top-k features)\n")
cat(rep("=", 70), "\n", sep = "")

k_values <- config$mrmr_k_values[config$mrmr_k_values <= length(ranked_features)]

k_results <- tibble()

for (k in k_values) {
  sel_features <- ranked_features[1:k]
  X_tr <- as.matrix(train_data[, sel_features])
  X_va <- as.matrix(val_data[, sel_features])

  cv_logit <- tryCatch({
    cv.glmnet(X_tr, train_data$clinical_apathy, family = "binomial",
              alpha = 0.5, nfolds = config$nfolds, type.measure = "auc")
  }, error = function(e) NULL)

  if (!is.null(cv_logit)) {
    pred_bin <- predict(cv_logit, newx = X_va, s = "lambda.min",
                        type = "response")[, 1]
    roc_k <- roc(val_data$clinical_apathy, pred_bin, quiet = TRUE)
    val_auc <- as.numeric(auc(roc_k))
  } else {
    val_auc <- NA
  }

  cv_lin <- tryCatch({
    cv.glmnet(X_tr, train_data$sas_total, family = "gaussian",
              alpha = 0.5, nfolds = config$nfolds, type.measure = "mse")
  }, error = function(e) NULL)

  if (!is.null(cv_lin)) {
    pred_cont <- predict(cv_lin, newx = X_va, s = "lambda.min")[, 1]
    val_r2 <- 1 - sum((val_data$sas_total - pred_cont)^2) /
      sum((val_data$sas_total - mean(val_data$sas_total))^2)
    val_rmse <- sqrt(mean((val_data$sas_total - pred_cont)^2))
    val_cor <- cor(val_data$sas_total, pred_cont)
  } else {
    val_r2 <- NA; val_rmse <- NA; val_cor <- NA
  }

  cat(sprintf("  k = %2d: AUC = %.3f, R2 = %.3f, RMSE = %.2f, r = %.3f\n",
              k, val_auc, val_r2, val_rmse, val_cor))

  k_results <- bind_rows(k_results, tibble(
    k = k, n_IDS = sum(grepl("^IDS", sel_features)),
    n_BAI = sum(grepl("^BAI", sel_features)),
    n_demo = k - sum(grepl("^IDS|^BAI", sel_features)),
    Val_AUC = val_auc, Val_R2 = val_r2,
    Val_RMSE = val_rmse, Val_Correlation = val_cor
  ))
}

write_csv(k_results, file.path(output_dir, "extra_prediction_03_mrmr_k_sweep.csv"))
cat("\nSaved:", file.path(output_dir, "extra_prediction_03_mrmr_k_sweep.csv"), "\n")

best_auc <- max(k_results$Val_AUC, na.rm = TRUE)
optimal_k <- min(k_results$k[k_results$Val_AUC >= best_auc - 0.01], na.rm = TRUE)
cat(sprintf("\nOptimal k = %d (AUC = %.3f, within 0.01 of max %.3f)\n",
            optimal_k, k_results$Val_AUC[k_results$k == optimal_k], best_auc))

# ==============================================================================
# STEP 2b: SYMPTOM-ONLY K-SWEEP (IDS + BAI only, no demographics)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("STEP 2b: SYMPTOM-ONLY K-SWEEP (IDS + BAI items only)\n")
cat(rep("=", 70), "\n", sep = "")

symptom_features <- common_features[grepl("^IDS|^BAI", common_features)]
cat(sprintf("Symptom features: %d (%d IDS + %d BAI)\n",
            length(symptom_features),
            sum(grepl("^IDS", symptom_features)),
            sum(grepl("^BAI", symptom_features))))

# Rank symptom features by |Spearman rho| with SAS total (NESDO)
sym_cors <- sapply(symptom_features, function(f) {
  cor(train_data[[f]], train_data$sas_total, method = "spearman", use = "complete.obs")
})
ranked_sym <- names(sort(abs(sym_cors), decreasing = TRUE))
k_sym_values <- 1:length(ranked_sym)

k_sym_results <- tibble()

for (k in k_sym_values) {
  sel <- ranked_sym[1:k]
  X_tr <- as.matrix(train_data[, sel])
  X_va <- as.matrix(val_data[, sel])

  cv_logit <- tryCatch({
    cv.glmnet(X_tr, train_data$clinical_apathy, family = "binomial",
              alpha = 0.5, nfolds = config$nfolds, type.measure = "auc")
  }, error = function(e) NULL)

  if (!is.null(cv_logit)) {
    pred_bin <- predict(cv_logit, newx = X_va, s = "lambda.min",
                        type = "response")[, 1]
    roc_k <- roc(val_data$clinical_apathy, pred_bin, quiet = TRUE)
    val_auc <- as.numeric(auc(roc_k))
  } else {
    val_auc <- NA
  }

  cv_lin <- tryCatch({
    cv.glmnet(X_tr, train_data$sas_total, family = "gaussian",
              alpha = 0.5, nfolds = config$nfolds, type.measure = "mse")
  }, error = function(e) NULL)

  if (!is.null(cv_lin)) {
    pred_cont <- predict(cv_lin, newx = X_va, s = "lambda.min")[, 1]
    val_r2 <- 1 - sum((val_data$sas_total - pred_cont)^2) /
      sum((val_data$sas_total - mean(val_data$sas_total))^2)
  } else {
    val_r2 <- NA
  }

  k_sym_results <- bind_rows(k_sym_results, tibble(
    k = k,
    n_IDS = sum(grepl("^IDS", sel)),
    n_BAI = sum(grepl("^BAI", sel)),
    Val_AUC = val_auc, Val_R2 = val_r2
  ))
}

write_csv(k_sym_results, file.path(output_dir, "extra_prediction_03_symptom_only_k_sweep.csv"))
cat("Saved:", file.path(output_dir, "extra_prediction_03_symptom_only_k_sweep.csv"), "\n")

best_sym_auc <- max(k_sym_results$Val_AUC, na.rm = TRUE)
optimal_k_sym <- min(k_sym_results$k[k_sym_results$Val_AUC >= best_sym_auc - 0.01],
                     na.rm = TRUE)
cat(sprintf("Symptom-only optimal k = %d (AUC = %.3f)\n", optimal_k_sym, best_sym_auc))

# ==============================================================================
# STEP 3: FINAL MODELS - mRMR-SELECTED vs FULL ELASTIC NET
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat(sprintf("STEP 3: FINAL MODELS (mRMR top-%d vs full %d features)\n",
            optimal_k, length(common_features)))
cat(rep("=", 70), "\n", sep = "")

mrmr_features <- ranked_features[1:optimal_k]
cat(sprintf("mRMR-selected features (%d): %s\n",
            length(mrmr_features), paste(mrmr_features, collapse = ", ")))

# --- Model A: Full elastic net (all 52 features) ---
X_train_full <- as.matrix(train_data[, common_features])
X_val_full <- as.matrix(val_data[, common_features])

full_logit <- fit_elastic_net(X_train_full, train_data$clinical_apathy,
                               X_val_full, val_data$clinical_apathy,
                               "binomial", "auc", "Full elastic net - logistic")
full_logit_roc <- roc(val_data$clinical_apathy, full_logit$val_pred, quiet = TRUE)
cat(sprintf("  Validation AUC: %.3f\n", auc(full_logit_roc)))

full_linear <- fit_elastic_net(X_train_full, train_data$sas_total,
                                X_val_full, val_data$sas_total,
                                "gaussian", "mse", "Full elastic net - linear")
full_lin_r2 <- 1 - sum((val_data$sas_total - full_linear$val_pred)^2) /
  sum((val_data$sas_total - mean(val_data$sas_total))^2)
full_lin_rmse <- sqrt(mean((val_data$sas_total - full_linear$val_pred)^2))
full_lin_cor <- cor(val_data$sas_total, full_linear$val_pred)

# --- Model B: mRMR-selected elastic net (optimal k features) ---
X_train_mrmr <- as.matrix(train_data[, mrmr_features])
X_val_mrmr <- as.matrix(val_data[, mrmr_features])

mrmr_logit <- fit_elastic_net(X_train_mrmr, train_data$clinical_apathy,
                                X_val_mrmr, val_data$clinical_apathy,
                                "binomial", "auc",
                                sprintf("mRMR top-%d - logistic", optimal_k))
mrmr_logit_roc <- roc(val_data$clinical_apathy, mrmr_logit$val_pred, quiet = TRUE)
cat(sprintf("  Validation AUC: %.3f\n", auc(mrmr_logit_roc)))

mrmr_linear <- fit_elastic_net(X_train_mrmr, train_data$sas_total,
                                 X_val_mrmr, val_data$sas_total,
                                 "gaussian", "mse",
                                 sprintf("mRMR top-%d - linear", optimal_k))
mrmr_lin_r2 <- 1 - sum((val_data$sas_total - mrmr_linear$val_pred)^2) /
  sum((val_data$sas_total - mean(val_data$sas_total))^2)
mrmr_lin_rmse <- sqrt(mean((val_data$sas_total - mrmr_linear$val_pred)^2))
mrmr_lin_cor <- cor(val_data$sas_total, mrmr_linear$val_pred)

# ==============================================================================
# PERFORMANCE COMPARISON TABLE
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("MODEL COMPARISON\n")
cat(rep("=", 70), "\n", sep = "")

logit_thresh_full <- coords(full_logit_roc, "best", ret = "threshold",
                             best.method = "youden")$threshold[1]
logit_thresh_mrmr <- coords(mrmr_logit_roc, "best", ret = "threshold",
                              best.method = "youden")$threshold[1]

full_cm <- table(Predicted = as.integer(full_logit$val_pred >= logit_thresh_full),
                 Actual = val_data$clinical_apathy)
mrmr_cm <- table(Predicted = as.integer(mrmr_logit$val_pred >= logit_thresh_mrmr),
                 Actual = val_data$clinical_apathy)

full_m <- get_metrics(full_cm)
mrmr_m <- get_metrics(mrmr_cm)

model_comparison <- tibble(
  Model = c(
    sprintf("Full elastic net (all %d features)", length(common_features)),
    sprintf("mRMR top-%d + elastic net", optimal_k)
  ),
  N_Features = c(length(common_features), optimal_k),
  N_Train = nrow(train_data),
  N_Val = nrow(val_data),
  Val_AUC = c(as.numeric(auc(full_logit_roc)),
              as.numeric(auc(mrmr_logit_roc))),
  Sensitivity = c(full_m["Sensitivity"], mrmr_m["Sensitivity"]),
  Specificity = c(full_m["Specificity"], mrmr_m["Specificity"]),
  Val_R2 = c(full_lin_r2, mrmr_lin_r2),
  Val_RMSE = c(full_lin_rmse, mrmr_lin_rmse),
  Val_Correlation = c(full_lin_cor, mrmr_lin_cor)
)

write_csv(model_comparison, file.path(output_dir, "extra_prediction_04_model_comparison.csv"))
cat("\nSaved:", file.path(output_dir, "extra_prediction_04_model_comparison.csv"), "\n")

cat("\nModel comparison:\n")
print(as.data.frame(model_comparison))

# Coefficient table (mRMR top-k model)
coef_combined <- mrmr_logit$coef_df %>%
  rename(Logistic_Coef = Coefficient) %>%
  left_join(mrmr_linear$coef_df %>% rename(Linear_Coef = Coefficient),
            by = "Feature") %>%
  mutate(
    Abs_Linear = abs(Linear_Coef),
    Type = case_when(
      grepl("^IDS", Feature) ~ "IDS item",
      grepl("^BAI", Feature) ~ "BAI item",
      TRUE ~ "Demographic"
    )
  ) %>%
  arrange(desc(Abs_Linear))

write_csv(coef_combined, file.path(output_dir, "extra_prediction_05_elastic_net_coefficients.csv"))
cat("\nSaved:", file.path(output_dir, "extra_prediction_05_elastic_net_coefficients.csv"), "\n")

cat(sprintf("\nTop %d predictors (mRMR top-%d elastic net):\n", optimal_k, optimal_k))
print(head(coef_combined %>% select(Feature, Type, Linear_Coef, Logistic_Coef), optimal_k))

# ==============================================================================
# STEP 4: LEAVE-ONE-OUT CROSS-VALIDATION (POOLED DATA)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("STEP 4: LOOCV ON POOLED DATA (mRMR top-k features)\n")
cat(rep("=", 70), "\n", sep = "")

pooled_data <- bind_rows(
  train_data %>% mutate(cohort = "NESDO"),
  val_data %>% mutate(cohort = "NESDA")
)
cat(sprintf("Pooled N = %d (NESDO %d + NESDA %d)\n",
            nrow(pooled_data), nrow(train_data), nrow(val_data)))

X_pooled <- as.matrix(pooled_data[, mrmr_features])
y_pooled_bin <- pooled_data$clinical_apathy

# LOOCV: use cv.glmnet with nfolds = N (true LOOCV)
cat("Running LOOCV logistic elastic net (this may take a few minutes)...\n")
loocv_logit <- cv.glmnet(X_pooled, y_pooled_bin, family = "binomial",
                           alpha = mrmr_logit$alpha, nfolds = nrow(pooled_data),
                           type.measure = "auc", keep = TRUE, grouped = FALSE)

# Extract LOO predictions at lambda.min
lambda_idx <- which(loocv_logit$lambda == loocv_logit$lambda.min)
loocv_pred <- loocv_logit$fit.preval[, lambda_idx]

loocv_roc <- roc(y_pooled_bin, loocv_pred, quiet = TRUE)
loocv_auc <- as.numeric(auc(loocv_roc))
cat(sprintf("LOOCV AUC (pooled, N = %d): %.3f\n", nrow(pooled_data), loocv_auc))

# Also get LOOCV sens/spec at Youden threshold
loocv_thresh <- coords(loocv_roc, "best", ret = "threshold",
                        best.method = "youden")$threshold[1]
loocv_cm <- table(Predicted = as.integer(loocv_pred >= loocv_thresh),
                   Actual = y_pooled_bin)
loocv_m <- get_metrics(loocv_cm)
cat(sprintf("LOOCV: Sens = %.3f, Spec = %.3f\n",
            loocv_m["Sensitivity"], loocv_m["Specificity"]))

# LOOCV for continuous outcome
cat("Running LOOCV linear elastic net...\n")
y_pooled_cont <- pooled_data$sas_total
loocv_lin <- cv.glmnet(X_pooled, y_pooled_cont, family = "gaussian",
                         alpha = mrmr_linear$alpha, nfolds = nrow(pooled_data),
                         type.measure = "mse", keep = TRUE, grouped = FALSE)
lambda_idx_lin <- which(loocv_lin$lambda == loocv_lin$lambda.min)
loocv_pred_cont <- loocv_lin$fit.preval[, lambda_idx_lin]
loocv_r2 <- 1 - sum((y_pooled_cont - loocv_pred_cont)^2) /
  sum((y_pooled_cont - mean(y_pooled_cont))^2)
loocv_rmse <- sqrt(mean((y_pooled_cont - loocv_pred_cont)^2))
loocv_cor <- cor(y_pooled_cont, loocv_pred_cont)
cat(sprintf("LOOCV: R2 = %.3f, RMSE = %.2f, r = %.3f\n",
            loocv_r2, loocv_rmse, loocv_cor))

# Add LOOCV row to model comparison table
model_comparison <- bind_rows(model_comparison, tibble(
  Model = sprintf("LOOCV (pooled N = %d, mRMR top-%d)", nrow(pooled_data), optimal_k),
  N_Features = optimal_k,
  N_Train = nrow(pooled_data),
  N_Val = nrow(pooled_data),
  Val_AUC = loocv_auc,
  Sensitivity = loocv_m["Sensitivity"],
  Specificity = loocv_m["Specificity"],
  Val_R2 = loocv_r2,
  Val_RMSE = loocv_rmse,
  Val_Correlation = loocv_cor
))

write_csv(model_comparison, file.path(output_dir, "extra_prediction_04_model_comparison.csv"))
cat("Updated:", file.path(output_dir, "extra_prediction_04_model_comparison.csv"), "\n")

# ==============================================================================
# STEP 5: BIDIRECTIONAL CROSS-VALIDATION (symptom-only mRMR)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("STEP 5: BIDIRECTIONAL CROSS-VALIDATION\n")
cat(rep("=", 70), "\n", sep = "")

# --- Direction A: NESDA -> NESDO (reverse of primary; train NESDA, validate NESDO) ---
cat("\n--- Direction A: Train NESDA -> Validate NESDO ---\n")

# Rank features by |Spearman rho| with SAS total in NESDA
spearman_a <- sapply(common_features, function(f) {
  cor(val_data[[f]], val_data$sas_total, method = "spearman", use = "complete.obs")
})
mrmr_a_ranks <- tibble(
  Feature = names(sort(abs(spearman_a), decreasing = TRUE)),
  Spearman_rho = spearman_a[names(sort(abs(spearman_a), decreasing = TRUE))],
  Rank = seq_along(Feature)
)

write_csv(mrmr_a_ranks, file.path(output_dir, "extra_prediction_02a_nesda2nesdo_mrmr_rankings.csv"))

# K-sweep for direction A (train NESDA, validate NESDO)
ranked_a <- mrmr_a_ranks$Feature
k_results_a <- tibble()
for (k in k_values) {
  sel <- ranked_a[1:k]
  X_tr <- as.matrix(val_data[, sel])
  X_va <- as.matrix(train_data[, sel])
  cv_log <- tryCatch(
    cv.glmnet(X_tr, val_data$clinical_apathy, family = "binomial",
              alpha = 0.5, nfolds = config$nfolds, type.measure = "auc"),
    error = function(e) NULL)
  if (!is.null(cv_log)) {
    pred_a <- predict(cv_log, newx = X_va, s = "lambda.min", type = "response")[, 1]
    roc_a <- roc(train_data$clinical_apathy, pred_a, quiet = TRUE)
    auc_a <- as.numeric(auc(roc_a))
  } else { auc_a <- NA }
  k_results_a <- bind_rows(k_results_a, tibble(k = k, Val_AUC = auc_a))
}

write_csv(k_results_a, file.path(output_dir, "extra_prediction_03a_nesdo2nesda_k_sweep.csv"))
best_auc_a <- max(k_results_a$Val_AUC, na.rm = TRUE)
optimal_k_a <- min(k_results_a$k[k_results_a$Val_AUC >= best_auc_a - 0.01], na.rm = TRUE)
cat(sprintf("NESDA->NESDO: optimal k = %d (AUC = %.3f)\n", optimal_k_a,
            k_results_a$Val_AUC[k_results_a$k == optimal_k_a]))

# Final models for direction A
mrmr_feat_a <- ranked_a[1:optimal_k_a]
X_tr_a <- as.matrix(val_data[, mrmr_feat_a])
X_va_a <- as.matrix(train_data[, mrmr_feat_a])

nesdo2nesda_logit <- fit_elastic_net(X_tr_a, val_data$clinical_apathy,
                                      X_va_a, train_data$clinical_apathy,
                                      "binomial", "auc",
                                      sprintf("NESDA->NESDO logistic (k=%d)", optimal_k_a))
nesdo2nesda_roc <- roc(train_data$clinical_apathy, nesdo2nesda_logit$val_pred, quiet = TRUE)
cat(sprintf("  Validation AUC: %.3f\n", auc(nesdo2nesda_roc)))

nesdo2nesda_linear <- fit_elastic_net(X_tr_a, val_data$sas_total,
                                       X_va_a, train_data$sas_total,
                                       "gaussian", "mse",
                                       sprintf("NESDA->NESDO linear (k=%d)", optimal_k_a))

coef_a <- nesdo2nesda_logit$coef_df %>%
  rename(Logistic_Coef = Coefficient) %>%
  left_join(nesdo2nesda_linear$coef_df %>% rename(Linear_Coef = Coefficient), by = "Feature") %>%
  mutate(Abs_Linear = abs(Linear_Coef),
         Type = case_when(grepl("^IDS", Feature) ~ "IDS item",
                          grepl("^BAI", Feature) ~ "BAI item",
                          TRUE ~ "Demographic/clinical")) %>%
  arrange(desc(Abs_Linear))
write_csv(coef_a, file.path(output_dir, "extra_prediction_05a_nesdo2nesda_coefficients.csv"))

# --- Direction C: NESDO -> NESDA (reuse primary model) ---
cat("\n--- Direction C: Train NESDO -> Validate NESDA (reusing primary model) ---\n")
nesdo2nesda_roc <- mrmr_logit_roc
optimal_k_c <- optimal_k

coef_c <- coef_combined %>%
  mutate(Type = case_when(grepl("^IDS", Feature) ~ "IDS item",
                          grepl("^BAI", Feature) ~ "BAI item",
                          TRUE ~ "Demographic/clinical"))
write_csv(coef_c, file.path(output_dir, "extra_prediction_05c_nesda2nesdo_coefficients.csv"))
cat(sprintf("NESDO->NESDA: AUC = %.3f (k = %d, reused from primary)\n",
            as.numeric(auc(nesdo2nesda_roc)), optimal_k_c))

# ==============================================================================
# FIGURES
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("GENERATING FIGURES\n")
cat(rep("=", 70), "\n", sep = "")

# --- Nature-style theme ---
# Conventions: L-shaped axes (theme_classic), no gridlines, Arial/Helvetica,
# 7pt base, thin axis lines, outward ticks, pure white background, no titles
# on individual panels (captions go in manuscript text).

theme_nature <- function(base_size = 7, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # Axis ticks
      axis.ticks       = element_line(color = "black", linewidth = 0.3),
      axis.ticks.length = unit(1.2, "mm"),
      axis.text        = element_text(color = "black", size = rel(0.95)),
      axis.title       = element_text(color = "black", size = rel(1)),
      axis.title.x     = element_text(margin = ggplot2::margin(t = 4)),
      axis.title.y     = element_text(angle = 90, margin = ggplot2::margin(r = 4)),
      # No gridlines
      panel.grid       = element_blank(),
      # Background - closed box (panel.border) with no axis.line duplication
      axis.line        = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background  = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.3),
      # Legend
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.key.size   = unit(3, "mm"),
      legend.key.height = unit(2.5, "mm"),
      legend.text       = element_text(size = rel(0.85)),
      legend.title      = element_text(size = rel(0.9), face = "plain"),
      legend.margin     = ggplot2::margin(0, 0, 0, 0),
      # Strip (for facets)
      strip.background  = element_blank(),
      strip.text        = element_text(size = rel(1), face = "plain",
                                       margin = ggplot2::margin(b = 3)),
      # Margins
      plot.margin = ggplot2::margin(2, 4, 2, 2, "mm")
    )
}

# Nature Publishing Group (npg) inspired palette
col_red   <- "#E64B35"   # NPG red: classification / positive coefs
col_blue  <- "#3C5488"   # NPG dark blue: regression / negative coefs
col_teal  <- "#00A087"   # NPG teal: LOOCV / validation
col_gray  <- "#868686"   # neutral gray

# --- Figure 1a: Spearman rho bar chart (all features, NESDO) ---
spearman_plot_data <- mrmr_rankings %>%
  mutate(Feature_Label = make_label(Feature),
         Feature_Label = fct_reorder(Feature_Label, abs(Spearman_rho)))

fig1a <- ggplot(spearman_plot_data, aes(x = Spearman_rho, y = Feature_Label, fill = Type)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.3) +
  geom_vline(xintercept = 0.3, color = "grey50", linewidth = 0.3, linetype = "dashed") +
  scale_fill_manual(values = c("IDS item" = col_red,
                                "BAI item" = col_blue,
                                "Demographic" = col_gray)) +
  labs(x = "Spearman \u03c1 with SAS total (NESDO)", y = NULL, fill = NULL) +
  theme_nature(base_size = 7) +
  theme(
    legend.position = "bottom",
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ggsave(file.path(output_dir, "extra_prediction_fig1_mrmr_rankings.png"), plot = fig1a,
       width = 170, height = 220, units = "mm", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig1_mrmr_rankings.png"), "\n")

# --- Figure 1b: Multi-method rank comparison (top 20) ---
rank_compare <- mrmr_rankings %>%
  head(20) %>%
  mutate(Feature_Label = make_label(Feature),
         Feature_Label = fct_reorder(Feature_Label, -Median_Rank)) %>%
  select(Feature_Label, Type, Rank_Spearman, Rank_Partial, Rank_mRMR,
         Rank_ElasticNet, Rank_RF) %>%
  pivot_longer(cols = starts_with("Rank_"),
               names_to = "Method", values_to = "Rank") %>%
  mutate(Method = recode(Method,
                          "Rank_Spearman" = "Spearman \u03c1",
                          "Rank_Partial" = "Partial \u03c1",
                          "Rank_mRMR" = "mRMR",
                          "Rank_ElasticNet" = "Elastic net",
                          "Rank_RF" = "Random forest"),
         Method = factor(Method, levels = c("Spearman \u03c1", "Partial \u03c1",
                                             "mRMR", "Elastic net", "Random forest")))

fig1b <- ggplot(rank_compare, aes(x = Method, y = Feature_Label, fill = Rank)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = Rank, color = Rank < 27), size = 2, fontface = "bold") +
  scale_color_manual(values = c("TRUE" = "white", "FALSE" = "grey30"), guide = "none") +
  scale_fill_gradient(low = col_red, high = "white",
                       limits = c(1, 52), breaks = c(1, 10, 20, 30, 40, 52)) +
  labs(x = NULL, y = NULL, fill = "Rank") +
  theme_nature(base_size = 7) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 6),
    axis.text.y = element_text(size = 6),
    axis.ticks = element_blank(),
    legend.position = "right",
    legend.key.height = unit(8, "mm"),
    legend.key.width = unit(3, "mm"),
    panel.border = element_blank(),
    plot.margin = ggplot2::margin(2, 2, 2, 2)
  )

ggsave(file.path(output_dir, "extra_prediction_fig1b_method_comparison.png"), plot = fig1b,
       width = 110, height = 90, units = "mm", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig1b_method_comparison.png"), "\n")

# --- Figure 2: K-Sweep Performance (symptom-only, k=1 increments) ---
k_sym_long <- k_sym_results %>%
  filter(!is.na(Val_AUC)) %>%
  pivot_longer(cols = c(Val_AUC, Val_R2),
               names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = recode(Metric,
                          "Val_AUC" = "AUC (classification)",
                          "Val_R2" = "R\u00b2 (regression)"))

fig2 <- ggplot(k_sym_long, aes(x = k, y = Value, color = Metric)) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 0.6) +
  geom_vline(xintercept = optimal_k_sym, linetype = "dashed", color = col_gray,
             linewidth = 0.35) +
  annotate("text", x = optimal_k_sym + 1.5,
           y = min(k_sym_long$Value, na.rm = TRUE) + 0.01,
           label = paste0("k = ", optimal_k_sym),
           hjust = 0, size = 3, color = "black") +
  scale_color_manual(values = c("AUC (classification)" = col_red,
                                 "R\u00b2 (regression)" = col_blue)) +
  scale_x_continuous(breaks = seq(0, 50, by = 5)) +
  scale_y_continuous(limits = c(0, 0.85), breaks = seq(0, 0.8, by = 0.2)) +
  labs(x = "Number of symptom features (k)",
       y = "External validation performance",
       color = NULL,
       subtitle = "Symptom items only (IDS + BAI, no demographics)") +
  theme_nature(base_size = 9) +
  theme(
    legend.position = c(0.75, 0.5),
    legend.key.width = unit(5, "mm"),
    plot.subtitle = element_text(size = 7, color = "gray50")
  )

ggsave(file.path(output_dir, "extra_prediction_fig2_k_sweep.png"), plot = fig2,
       width = 4, height = 3, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig2_k_sweep.png"), "\n")

# --- Figure 2+3 combined: K-Sweep (A) + ROC (B) ---
# Helper: extract ROC curve as sorted tibble
roc_to_df <- function(roc_obj, label) {
  tibble(FPR = 1 - roc_obj$specificities,
         TPR = roc_obj$sensitivities,
         Model = label) %>%
    filter(!is.na(FPR), !is.na(TPR)) %>%
    arrange(FPR, TPR)
}

roc_df <- bind_rows(
  roc_to_df(full_logit_roc,
            sprintf("All %d features (AUC = %.2f)", length(common_features), auc(full_logit_roc))),
  roc_to_df(mrmr_logit_roc,
            sprintf("Top %d features (AUC = %.2f)", optimal_k, auc(mrmr_logit_roc)))
)
roc_df$Model <- factor(roc_df$Model, levels = unique(roc_df$Model))

fig3 <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = col_gray, linewidth = 0.25) +
  geom_line(linewidth = 0.5) +
  scale_color_manual(values = c(col_red, col_blue)) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), expand = c(0.01, 0.01)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), expand = c(0.01, 0.01)) +
  labs(x = "False positive rate", y = "True positive rate", color = NULL) +
  coord_equal() +
  theme_nature() +
  theme(
    legend.position = c(0.62, 0.18),
    legend.key.width = unit(4, "mm"),
    legend.spacing.y = unit(0.5, "mm")
  )

ggsave(file.path(output_dir, "extra_prediction_fig3_roc_curves.png"), plot = fig3,
       width = 80, height = 80, units = "mm", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig3_roc_curves.png"), "\n")

# --- Combined k-sweep + ROC (one row, two square panels) ---
fig2_sq <- fig2 +
  coord_cartesian(expand = FALSE) +
  labs(subtitle = NULL) +
  theme_nature(base_size = 8) +
  theme(
    legend.position = c(0.75, 0.35),
    legend.key.width = unit(4, "mm"),
    legend.text = element_text(size = 6),
    aspect.ratio = 1
  )

fig3_sq <- fig3 +
  theme_nature(base_size = 8) +
  theme(
    legend.position = c(0.62, 0.18),
    legend.key.width = unit(4, "mm"),
    legend.text = element_text(size = 6),
    legend.spacing.y = unit(0.5, "mm")
  )

fig_ksweep_roc <- fig2_sq + fig3_sq +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 10, face = "bold"))

ggsave(file.path(output_dir, "extra_prediction_fig2_3_ksweep_roc.png"), plot = fig_ksweep_roc,
       width = 180, height = 90, units = "mm", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig2_3_ksweep_roc.png"), "\n")

# --- Figure 4: Predicted vs Observed (single panel, both cohorts) ---
nesdo_pred_train <- predict(mrmr_linear$cv_fit, newx = X_train_mrmr,
                             s = "lambda.min")[, 1]
nesda_pred_val <- mrmr_linear$val_pred

scatter_data <- tibble(
  Observed = c(train_data$sas_total, val_data$sas_total),
  Predicted = c(nesdo_pred_train, nesda_pred_val),
  Cohort = c(
    rep("NESDO (train)", nrow(train_data)),
    rep("NESDA (validation)", nrow(val_data))
  )
)
scatter_data$Cohort <- factor(scatter_data$Cohort,
                               levels = c("NESDO (train)", "NESDA (validation)"))

# Compute per-cohort stats for annotation
nesdo_r <- cor(train_data$sas_total, nesdo_pred_train)
nesdo_r2 <- 1 - sum((train_data$sas_total - nesdo_pred_train)^2) /
  sum((train_data$sas_total - mean(train_data$sas_total))^2)
nesda_r <- cor(val_data$sas_total, nesda_pred_val)
nesda_r2 <- 1 - sum((val_data$sas_total - nesda_pred_val)^2) /
  sum((val_data$sas_total - mean(val_data$sas_total))^2)

ann_label <- sprintf(
  "NESDO: r = %.2f, R\u00b2 = %.2f (N = %d)\nNESDA: r = %.2f, R\u00b2 = %.2f (N = %d)",
  nesdo_r, nesdo_r2, nrow(train_data),
  nesda_r, nesda_r2, nrow(val_data))

fig4 <- ggplot(scatter_data, aes(x = Observed, y = Predicted, color = Cohort)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = col_gray, linewidth = 0.3) +
  geom_point(alpha = 0.2, size = 0.6, stroke = 0) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
  scale_color_manual(values = c("NESDO (train)" = col_red,
                                 "NESDA (validation)" = col_blue)) +
  annotate("text", x = 1, y = max(scatter_data$Predicted) - 0.5,
           label = ann_label, hjust = 0, vjust = 1, size = 2.8,
           color = "grey30", lineheight = 1.2) +
  coord_equal(xlim = c(0, 35), ylim = c(0, 35)) +
  labs(x = "Observed SAS total", y = "Predicted SAS total", color = NULL) +
  theme_nature(base_size = 9) +
  theme(
    legend.position = c(0.8, 0.15),
    legend.key.size = unit(3, "mm"),
    legend.text = element_text(size = 7)
  )

ggsave(file.path(output_dir, "extra_prediction_fig4_predicted_vs_observed.png"), plot = fig4,
       width = 100, height = 100, units = "mm", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig4_predicted_vs_observed.png"), "\n")

# --- Figure 5: Coefficient Importance (standardised) ---
# Standardise: beta_std = beta_raw * SD(x) / SD(y)
sd_y <- sd(train_data$sas_total, na.rm = TRUE)
top_coefs <- coef_combined %>%
  filter(Abs_Linear > 0) %>%
  head(20) %>%
  mutate(
    SD_x = sapply(Feature, function(f) sd(train_data[[f]], na.rm = TRUE)),
    Std_Coef = Linear_Coef * SD_x / sd_y,
    Feature_Label = make_label(Feature),
    Feature_Label = fct_reorder(Feature_Label, Std_Coef),
    Direction = ifelse(Std_Coef > 0, "Positive", "Negative")
  )

fig5 <- ggplot(top_coefs, aes(x = Std_Coef, y = Feature_Label, fill = Direction)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", Std_Coef),
                hjust = ifelse(Std_Coef > 0, -0.15, 1.15)),
            size = 2.5, color = "grey20") +
  scale_fill_manual(values = c("Positive" = col_red, "Negative" = col_blue),
                    guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.18))) +
  labs(x = "Standardised elastic net coefficient (\u03b2)", y = NULL) +
  theme_nature(base_size = 8) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 7),
    plot.margin = ggplot2::margin(4, 8, 4, 4)
  )

ggsave(file.path(output_dir, "extra_prediction_fig5_coefficient_importance.png"), plot = fig5,
       width = 95, height = 45, units = "mm", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig5_coefficient_importance.png"), "\n")

# --- Figure 6: Calibration Plot ---
n_bins <- 10
cal_data <- tibble(prob = mrmr_logit$val_pred,
                    actual = val_data$clinical_apathy) %>%
  mutate(bin = ntile(prob, n_bins)) %>%
  group_by(bin) %>%
  summarise(
    mean_predicted = mean(prob),
    mean_observed = mean(actual),
    n = n(),
    se = sqrt(mean_observed * (1 - mean_observed) / n),
    .groups = "drop"
  )

fig6 <- ggplot(cal_data, aes(x = mean_predicted, y = mean_observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = col_gray, linewidth = 0.25) +
  geom_errorbar(aes(ymin = pmax(0, mean_observed - 1.96 * se),
                     ymax = pmin(1, mean_observed + 1.96 * se)),
                width = 0.015, color = col_gray, linewidth = 0.3) +
  geom_point(size = 1.8, color = col_red) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), expand = c(0.02, 0.02)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), expand = c(0.02, 0.02)) +
  labs(x = "Predicted probability", y = "Observed prevalence") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_nature()

ggsave(file.path(output_dir, "extra_prediction_fig6_calibration.png"), plot = fig6,
       width = 80, height = 80, units = "mm", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig6_calibration.png"), "\n")

# --- Combined: Predicted vs Observed (A) + Calibration (B) ---
fig4_combined <- fig4 +
  labs(title = "Continuous: predicted vs observed SAS") +
  theme_nature(base_size = 8) +
  theme(
    legend.position = c(0.8, 0.15),
    legend.key.size = unit(3, "mm"),
    legend.text = element_text(size = 6),
    plot.title = element_text(size = 8, face = "bold", hjust = 0.5)
  )

fig6_combined <- fig6 +
  labs(title = "Binary: calibration (SAS \u2265 14)") +
  theme_nature(base_size = 8) +
  theme(
    plot.title = element_text(size = 8, face = "bold", hjust = 0.5)
  )

fig_pred_cal <- fig4_combined + fig6_combined +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 10, face = "bold"))

ggsave(file.path(output_dir, "extra_prediction_fig4_6_pred_calibration.png"),
       plot = fig_pred_cal,
       width = 180, height = 90, units = "mm", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig4_6_pred_calibration.png"), "\n")

# --- Figure 5a: NESDO -> NESDA coefficients ---
plot_cross_coefs <- function(coef_df, title_label, train_n, val_n, optimal_k_dir) {
  top <- coef_df %>%
    filter(Abs_Linear > 0) %>%
    head(20) %>%
    mutate(Feature_Label = make_label(Feature))

  coef_long <- top %>%
    pivot_longer(cols = c(Linear_Coef, Logistic_Coef),
                 names_to = "Model", values_to = "Coef") %>%
    mutate(
      Model = recode(Model,
                     "Linear_Coef" = "Continuous SAS total",
                     "Logistic_Coef" = paste0("Clinical apathy (SAS \u2265 14)")),
      Feature_Label = factor(Feature_Label, levels = rev(top$Feature_Label))
    )

  ggplot(coef_long, aes(x = Coef, y = Feature_Label, fill = Model)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.3) +
    scale_fill_manual(values = setNames(c("grey20", "grey60"),
                      c("Continuous SAS total",
                        paste0("Clinical apathy (SAS \u2265 14)")))) +
    labs(x = "Elastic net coefficient", y = NULL, fill = NULL,
         title = title_label,
         subtitle = sprintf("%d features from 52 candidates\nTrain N = %d, validation N = %d",
                            optimal_k_dir, train_n, val_n)) +
    theme_nature(base_size = 7) +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_text(size = 6),
      legend.position = "bottom",
      legend.text = element_text(size = 6),
      plot.title = element_text(face = "bold", size = 8),
      plot.subtitle = element_text(size = 6, colour = "grey40")
    )
}

fig5a <- plot_cross_coefs(coef_a,
  sprintf("mRMR predictors, train NESDO \u2192 validate NESDA"),
  nrow(val_data), nrow(train_data), optimal_k_a)

ggsave(file.path(output_dir, "extra_prediction_fig5a_nesdo2nesda_coefficients.png"), plot = fig5a,
       width = 5, height = 3, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig5a_nesdo2nesda_coefficients.png"), "\n")

# --- Figure 5c: NESDA -> NESDO coefficients ---
fig5c <- plot_cross_coefs(coef_c,
  sprintf("mRMR predictors, train NESDA \u2192 validate NESDO"),
  nrow(train_data), nrow(val_data), optimal_k_c)

ggsave(file.path(output_dir, "extra_prediction_fig5c_nesda2nesdo_coefficients.png"), plot = fig5c,
       width = 5, height = 3, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig5c_nesda2nesdo_coefficients.png"), "\n")

# --- Figure 3 ROC comparison: bidirectional ---
# Primary: NESDO -> NESDA (mrmr_logit_roc = nesdo2nesda_roc from Direction C)
# Reverse: NESDA -> NESDO (nesdo2nesda_roc from Direction A, actually nesda2nesdo)
roc_comp_df <- bind_rows(
  tibble(FPR = 1 - mrmr_logit_roc$specificities,
         TPR = mrmr_logit_roc$sensitivities,
         Model = sprintf("NESDO \u2192 NESDA (AUC = %.3f)", auc(mrmr_logit_roc))),
  tibble(FPR = 1 - nesdo2nesda_roc$specificities,
         TPR = nesdo2nesda_roc$sensitivities,
         Model = sprintf("NESDA \u2192 NESDO (AUC = %.3f)", auc(nesdo2nesda_roc)))
)
roc_comp_df$Model <- factor(roc_comp_df$Model, levels = unique(roc_comp_df$Model))

fig3_comp <- ggplot(roc_comp_df, aes(x = FPR, y = TPR, colour = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = col_gray, linewidth = 0.25) +
  geom_line(linewidth = 0.5) +
  scale_colour_manual(values = c(col_blue, col_red)) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), expand = c(0.01, 0.01)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), expand = c(0.01, 0.01)) +
  labs(x = "False positive rate", y = "True positive rate", colour = NULL) +
  coord_equal() +
  theme_nature(base_size = 10) +
  theme(
    legend.position = c(0.6, 0.15),
    legend.key.width = unit(5, "mm"),
    legend.spacing.y = unit(0.5, "mm"),
    legend.text = element_text(size = 9)
  )

ggsave(file.path(output_dir, "extra_prediction_fig3_roc_comparison.png"), plot = fig3_comp,
       width = 4, height = 4, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "extra_prediction_fig3_roc_comparison.png"), "\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SUMMARY\n")
cat(rep("=", 70), "\n", sep = "")

cat("\nTrained on NESDO baseline, validated on NESDA Wave E.\n")
cat(sprintf("Feature pool: %d symptom items + demographics (no biomarkers)\n",
            length(common_features)))
cat(sprintf("mRMR optimal k = %d\n\n", optimal_k))

cat("Classification (clinical apathy, SAS >= 14):\n")
cat(sprintf("  Full elastic net (%d feat):  AUC = %.3f, Sens = %.3f, Spec = %.3f\n",
            length(common_features), as.numeric(auc(full_logit_roc)),
            full_m["Sensitivity"], full_m["Specificity"]))
cat(sprintf("  mRMR top-%d (external):      AUC = %.3f, Sens = %.3f, Spec = %.3f\n",
            optimal_k, as.numeric(auc(mrmr_logit_roc)),
            mrmr_m["Sensitivity"], mrmr_m["Specificity"]))
cat(sprintf("  mRMR top-%d (LOOCV pooled):  AUC = %.3f, Sens = %.3f, Spec = %.3f\n",
            optimal_k, loocv_auc,
            loocv_m["Sensitivity"], loocv_m["Specificity"]))

cat("\nContinuous prediction (SAS total):\n")
cat(sprintf("  Full elastic net:   R2 = %.3f, RMSE = %.2f, r = %.3f\n",
            full_lin_r2, full_lin_rmse, full_lin_cor))
cat(sprintf("  mRMR top-%d (external):  R2 = %.3f, RMSE = %.2f, r = %.3f\n",
            optimal_k, mrmr_lin_r2, mrmr_lin_rmse, mrmr_lin_cor))
cat(sprintf("  mRMR top-%d (LOOCV):     R2 = %.3f, RMSE = %.2f, r = %.3f\n",
            optimal_k, loocv_r2, loocv_rmse, loocv_cor))

cat("\nmRMR-selected features:\n")
for (i in seq_along(mrmr_features)) {
  cat(sprintf("  %2d. %s\n", i, make_label(mrmr_features[i])))
}
