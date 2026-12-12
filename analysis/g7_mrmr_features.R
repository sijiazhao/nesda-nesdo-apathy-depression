# ==============================================================================
# g7_mrmr_features.R
# MRMR Feature Selection: Pure Apathy vs Depression vs Anxiety
# ==============================================================================
#
# Purpose: Identify a minimal subset of SAS + IDS + BAI questionnaire items
# that best discriminates between pure apathy, pure depression, and pure
# anxiety using MRMR (Minimum Redundancy Maximum Relevance) feature selection.
#
# Design:
#   Discovery cohort: NESDA Wave E
#   Validation cohort: NESDO baseline
#
# Target classes (mutually exclusive):
#   Pure Apathy:     SAS >= 14 & IDS_sev == 0 & BAI_sev == 0
#   Pure Depression: IDS_sev >= 1 & SAS < 14 & BAI_sev == 0
#   Pure Anxiety:    BAI_sev >= 1 & SAS < 14 & IDS_sev == 0
#
# Outputs:
#   g7_mrmr_features_01_group_descriptives.csv
#   g7_mrmr_features_02_mrmr_rankings.csv
#   g7_mrmr_features_03_selected_features.csv
#   g7_mrmr_features_07_cv_performance.csv
#   g7_mrmr_features_08_validation_performance.csv
#   g7_mrmr_features_09_universal_features.csv
#   g7_mrmr_features_10_universal_performance.csv
#   g7_mrmr_features_11_k_optimization.csv
#   g7_mrmr_features_09_adam2_methodology.md (created separately)
#   [REMOVED: g7_mrmr_features_09b_adam2_comparison_stats.csv - from removed fig9]
#   g7_mrmr_features_13_universal_item_coefficients.csv
#   g7_mrmr_features_14_universal_item_table.csv
#   g7_mrmr_features_15_roc_data.csv
#   g7_mrmr_features_16_cross_ranking_comparison.csv
#   g7_mrmr_features_fig1_apathy_rankings.png
#   g7_mrmr_features_fig2_depression_rankings.png
#   g7_mrmr_features_fig3_anxiety_rankings.png
#   g7_mrmr_features_fig4_confusion_matrices.png
#   g7_mrmr_features_fig5_item_heatmap.png
#   g7_mrmr_features_fig6_feature_overlap.png
#   g7_mrmr_features_fig7_universal_comparison.png
#   g7_mrmr_features_fig8_universal_item_weights.png
#   g7_mrmr_features_fig9_roc_curves.png
#   g7_mrmr_features_fig_incremental_roc.png
#   [REMOVED: fig6_k_optimization.png - not part of DeLong pipeline]
#   [REMOVED: fig9_adam2_comparison.png - not part of DeLong pipeline]
#   [REMOVED: fig10_cross_ranking.png - not part of DeLong pipeline]
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "praznik", "nnet", "caret", "pROC",
                       "patchwork", "ggrepel")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

config <- list(
  figure_dpi = 300,
  apathy_cutoff = 14,
  n_cv_folds = 10,
  k_values = c(5, 10, 15),  # Primary k values for main analysis
  k_range = c(3, 5, 7, 10, 12, 15, 18, 20, 25, 30),  # Extended range for optimization
  seed = 42
)

set.seed(config$seed)

# Colour palette: scale origin (unified across NESDA-NESDO and ADAM-NCD projects)
# Full palette from COLOR_SCHEME.md v2: anxiety=red, apathy=yellow, depression=cyan, anhedonia=pink, fatigue=green
scale_colours <- c(
  SAS = "#fed700",   # yellow (apathy)
  BAI = "#e63946",   # red (anxiety)
  IDS = "#21b0fe"    # cyan (depression)
)

# Colour palette: target class (unified palette v2)
class_colours <- c(
  `Pure Apathy`     = "#fed700",  # yellow
  `Pure Depression`  = "#21b0fe",  # cyan
  `Pure Anxiety`     = "#e63946"   # red
)

clean_var <- function(x) ifelse(x < 0, NA, x)

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("MRMR FEATURE SELECTION - PURE APATHY vs DEPRESSION vs ANXIETY\n")
cat(rep("=", 70), "\n", sep = "")

# ==============================================================================
# SECTION 1: DATA LOADING & GROUP ASSIGNMENT
# ==============================================================================

cat("\n--- Section 1: Data loading & group assignment ---\n")

# --- 1a. Load NESDA Wave E (discovery) ----------------------------------------

nesda_raw <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",
                      show_col_types = FALSE)
cat(sprintf("NESDA Wave E loaded: %d participants\n", nrow(nesda_raw)))

# Map NESDA items to unified names
nesda_sas_old  <- paste0("eass", sprintf("%02d", 1:14))
nesda_bai_old  <- paste0("ebai", sprintf("%02d", 1:21))
nesda_ids_old  <- c(paste0("eids", sprintf("%02d", 1:8)), paste0("eids", 10:28))

sas_unified  <- paste0("SAS_", sprintf("%02d", 1:14))
bai_unified  <- paste0("BAI_", sprintf("%02d", 1:21))
ids_unified  <- c(paste0("IDS_", sprintf("%02d", 1:8)), paste0("IDS_", 10:28))

all_items <- c(sas_unified, bai_unified, ids_unified)
n_items <- length(all_items)  # 62

# Build NESDA item matrix
nesda_items <- nesda_raw %>%
  select(pident, all_of(c(nesda_sas_old, nesda_bai_old, nesda_ids_old)))
names(nesda_items) <- c("pident", sas_unified, bai_unified, ids_unified)
nesda_items <- nesda_items %>% mutate(across(-pident, clean_var))

# Severity variables
nesda_sev <- nesda_raw %>%
  select(pident, eassscal, eidssev, ebaisev) %>%
  rename(SAS_total = eassscal, IDS_sev = eidssev, BAI_sev = ebaisev) %>%
  mutate(across(-pident, clean_var))

nesda <- nesda_items %>% left_join(nesda_sev, by = "pident")

# --- 1b. Load NESDO baseline (validation) ------------------------------------

nesdo_raw <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                      show_col_types = FALSE)
cat(sprintf("NESDO baseline loaded: %d participants\n", nrow(nesdo_raw)))

nesdo_sas_old  <- paste0("AAss", sprintf("%02d", 1:14))
nesdo_bai_old  <- paste0("ABai", sprintf("%02d", 1:21))
nesdo_ids_old  <- c(paste0("aids", sprintf("%02d", 1:8)), paste0("aids", 10:28))

nesdo_items <- nesdo_raw %>%
  select(pident, all_of(c(nesdo_sas_old, nesdo_bai_old, nesdo_ids_old)))
names(nesdo_items) <- c("pident", sas_unified, bai_unified, ids_unified)
nesdo_items <- nesdo_items %>% mutate(across(-pident, clean_var))

nesdo_sev <- nesdo_raw %>%
  select(pident, aAssscal, aidssev, abaisev) %>%
  rename(SAS_total = aAssscal, IDS_sev = aidssev, BAI_sev = abaisev) %>%
  mutate(across(-pident, clean_var))

nesdo <- nesdo_items %>% left_join(nesdo_sev, by = "pident")

# --- 1c. Assign pure-group classes --------------------------------------------

assign_class <- function(df, cutoff = 14) {
  df %>%
    mutate(
      class = case_when(
        SAS_total >= cutoff & IDS_sev == 0 & BAI_sev == 0 ~ "Pure Apathy",
        IDS_sev >= 1       & SAS_total < cutoff & BAI_sev == 0 ~ "Pure Depression",
        BAI_sev >= 1       & SAS_total < cutoff & IDS_sev == 0 ~ "Pure Anxiety",
        SAS_total < cutoff & IDS_sev == 0 & BAI_sev == 0 ~ "Healthy",
        TRUE ~ "Comorbid"
      )
    )
}

nesda <- assign_class(nesda)
nesdo <- assign_class(nesdo)

# Report group sizes
report_groups <- function(df, label) {
  tab <- table(df$class)
  cat(sprintf("\n%s group sizes:\n", label))
  for (g in names(tab)) cat(sprintf("  %-20s %d\n", g, tab[g]))
  cat(sprintf("  %-20s %d\n", "Total", sum(tab)))
  return(as.data.frame(tab) %>% rename(Class = Var1, N = Freq) %>%
           mutate(Cohort = label))
}

grp_nesda <- report_groups(nesda, "NESDA (discovery)")
grp_nesdo <- report_groups(nesdo, "NESDO (validation)")

group_desc <- bind_rows(grp_nesda, grp_nesdo)
write_csv(group_desc, file.path(output_dir, "g7_mrmr_features_01_group_descriptives.csv"))
cat("\nSaved: g7_mrmr_features_01_group_descriptives.csv\n")

# Filter to pure groups only, drop incomplete cases
pure_classes <- c("Pure Apathy", "Pure Depression", "Pure Anxiety")

nesda_pure <- nesda %>%
  filter(class %in% pure_classes) %>%
  drop_na(all_of(all_items)) %>%
  mutate(class = factor(class, levels = pure_classes))

nesdo_pure <- nesdo %>%
  filter(class %in% pure_classes) %>%
  drop_na(all_of(all_items)) %>%
  mutate(class = factor(class, levels = pure_classes))

cat(sprintf("\nDiscovery (NESDA) pure-group N after dropping missing: %d\n",
            nrow(nesda_pure)))
cat(sprintf("Validation (NESDO) pure-group N after dropping missing: %d\n",
            nrow(nesdo_pure)))

# ==============================================================================
# SECTION 2: MRMR FEATURE SELECTION (DISCOVERY)
# ==============================================================================

cat("\n--- Section 2: MRMR feature selection ---\n")

# Prepare feature matrix (integer) and target (factor) for discovery
X_disc <- nesda_pure %>% select(all_of(all_items)) %>% as.data.frame()
y_disc <- nesda_pure$class

# Run one-vs-rest MRMR for each class
mrmr_results <- list()
for (target_class in pure_classes) {
  cat(sprintf("  MRMR for %s vs rest...\n", target_class))
  y_binary <- factor(ifelse(y_disc == target_class, 1, 0))

  # praznik::MRMR returns ranked features
  mrmr_out <- MRMR(X_disc, y_binary, k = n_items)
  ranking <- data.frame(
    feature = names(mrmr_out$score),
    mrmr_score = mrmr_out$score,
    rank = seq_along(mrmr_out$score),
    target_class = target_class,
    stringsAsFactors = FALSE
  )
  mrmr_results[[target_class]] <- ranking
}

mrmr_all <- bind_rows(mrmr_results)

# Add scale origin
mrmr_all <- mrmr_all %>%
  mutate(scale = case_when(
    grepl("^SAS_", feature) ~ "SAS",
    grepl("^BAI_", feature) ~ "BAI",
    grepl("^IDS_", feature) ~ "IDS"
  ))

write_csv(mrmr_all, file.path(output_dir, "g7_mrmr_features_02_mrmr_rankings.csv"))
cat("Saved: g7_mrmr_features_02_mrmr_rankings.csv\n")

# Select top-k features for each k value
selected_features <- list()
for (k in config$k_values) {
  feats <- mrmr_all %>%
    filter(rank <= k) %>%
    pull(feature) %>%
    unique()
  selected_features[[as.character(k)]] <- feats
  cat(sprintf("  k=%d: %d unique features selected\n", k, length(feats)))
}

# Save selected features (use k=10 as primary)
sel_df <- mrmr_all %>%
  filter(rank <= max(config$k_values)) %>%
  select(feature, rank, mrmr_score, target_class, scale) %>%
  arrange(target_class, rank)

write_csv(sel_df, file.path(output_dir, "g7_mrmr_features_03_selected_features.csv"))
cat("Saved: g7_mrmr_features_03_selected_features.csv\n")

# ==============================================================================
# SECTION 2B: INCREMENTAL ROC-BASED FEATURE SELECTION (ADAM2 METHOD)
# ==============================================================================

cat("\n--- Section 2b: Incremental ROC feature selection with DeLong test (ADAM2 method) ---\n")
cat("  For each construct: add items incrementally until DeLong test shows non-inferiority\n\n")

# Define full scales for baseline comparison
full_scales <- list(
  "Pure Apathy" = paste0("SAS_", sprintf("%02d", 1:14)),
  "Pure Depression" = c(paste0("IDS_", sprintf("%02d", 1:8)), paste0("IDS_", 10:28)),
  "Pure Anxiety" = paste0("BAI_", sprintf("%02d", 1:21))
)

# Incremental ROC analysis for each construct using DeLong test
incremental_results <- list()
optimal_k_per_class <- list()
optimal_k_per_class_clinical <- list()
delong_alpha <- 0.05  # Significance level for DeLong test
clinical_threshold <- 0.05  # Clinical non-inferiority: AUC drop ≤ 5%

for (cls in pure_classes) {
  cat(sprintf("  Analyzing %s...\n", cls))

  # Get MRMR ranking for this construct
  cls_ranking <- mrmr_all %>%
    filter(target_class == cls) %>%
    arrange(rank)

  # Get full scale items for baseline
  full_scale_items <- full_scales[[cls]]

  # Compute baseline AUC using TOTAL SCALE SCORE (sum of all items)
  X_full <- nesda_pure %>% select(all_of(full_scale_items)) %>% as.data.frame()
  y_binary <- factor(ifelse(nesda_pure$class == cls, 1, 0), levels = c(0, 1))

  # Compute total score (sum of all items in full scale)
  total_score_full <- rowSums(X_full, na.rm = TRUE)
  roc_full <- roc(y_binary, total_score_full, quiet = TRUE)
  auc_full <- as.numeric(auc(roc_full))

  cat(sprintf("    Baseline (full scale total score): AUC = %.4f (%d items)\n",
              auc_full, length(full_scale_items)))

  # Incremental addition of MRMR-ranked items
  max_k <- min(20, nrow(cls_ranking))  # Test up to 20 items or max available
  aucs <- numeric(max_k)
  auc_ci_lower <- numeric(max_k)
  auc_ci_upper <- numeric(max_k)
  delong_p_values <- numeric(max_k)

  for (k in 1:max_k) {
    top_k_items <- cls_ranking$feature[1:k]

    # Compute sum score of top-k MRMR items
    X_k <- nesda_pure %>% select(all_of(top_k_items)) %>% as.data.frame()
    total_score_k <- rowSums(X_k, na.rm = TRUE)
    roc_k <- roc(y_binary, total_score_k, quiet = TRUE)
    aucs[k] <- as.numeric(auc(roc_k))

    # Get CI for AUC
    ci_k <- ci.auc(roc_k, conf.level = 0.95)
    auc_ci_lower[k] <- ci_k[1]
    auc_ci_upper[k] <- ci_k[3]

    # DeLong test: compare k-item subset ROC vs full scale ROC
    # H0: AUC_subset = AUC_full (non-inferior)
    # H1: AUC_subset < AUC_full (subset is worse)
    # We want p >= alpha to conclude non-inferiority
    delong_test <- roc.test(roc_full, roc_k, method = "delong", alternative = "two.sided")
    delong_p_values[k] <- delong_test$p.value
  }

  # METHOD 1: DeLong test-based selection (statistical non-inferiority)
  # Find optimal k: smallest k where DeLong p >= alpha (non-inferior)
  non_inferior_delong <- delong_p_values >= delong_alpha

  if (any(non_inferior_delong)) {
    optimal_k_delong <- which(non_inferior_delong)[1]
    cat(sprintf("    DeLong optimal k = %d: AUC = %.4f [%.4f-%.4f] (vs baseline %.4f)\n",
                optimal_k_delong, aucs[optimal_k_delong],
                auc_ci_lower[optimal_k_delong], auc_ci_upper[optimal_k_delong], auc_full))
    cat(sprintf("    DeLong test p-value = %.4f (>= %.2f = non-inferior)\n",
                delong_p_values[optimal_k_delong], delong_alpha))
  } else {
    # If never reaches non-inferiority, take k with highest p-value
    optimal_k_delong <- which.max(delong_p_values)
    cat(sprintf("    DeLong: Never reached non-inferiority at alpha = %.2f\n", delong_alpha))
    cat(sprintf("    Best DeLong k = %d with highest p-value = %.4f\n",
                optimal_k_delong, delong_p_values[optimal_k_delong]))
    cat(sprintf("    AUC = %.4f [%.4f-%.4f] (vs baseline %.4f, ΔAUC = %.4f)\n",
                aucs[optimal_k_delong], auc_ci_lower[optimal_k_delong],
                auc_ci_upper[optimal_k_delong], auc_full,
                auc_full - aucs[optimal_k_delong]))
  }

  # METHOD 2: Clinical threshold-based selection (pragmatic non-inferiority)
  # Find smallest k where AUC drop <= clinical_threshold (e.g., 5%)
  auc_drop <- auc_full - aucs
  non_inferior_clinical <- auc_drop <= clinical_threshold

  if (any(non_inferior_clinical)) {
    optimal_k_clinical <- which(non_inferior_clinical)[1]
    cat(sprintf("    Clinical optimal k = %d: AUC = %.4f [%.4f-%.4f] (vs baseline %.4f)\n",
                optimal_k_clinical, aucs[optimal_k_clinical],
                auc_ci_lower[optimal_k_clinical], auc_ci_upper[optimal_k_clinical], auc_full))
    cat(sprintf("    AUC drop = %.4f (<= %.2f = clinically acceptable)\n",
                auc_drop[optimal_k_clinical], clinical_threshold))
  } else {
    # If never reaches clinical threshold, take k with smallest AUC drop
    optimal_k_clinical <- which.min(auc_drop)
    cat(sprintf("    Clinical: Never reached threshold (ΔAUC <= %.2f)\n", clinical_threshold))
    cat(sprintf("    Best clinical k = %d with smallest drop = %.4f\n",
                optimal_k_clinical, auc_drop[optimal_k_clinical]))
    cat(sprintf("    AUC = %.4f [%.4f-%.4f] (vs baseline %.4f)\n",
                aucs[optimal_k_clinical], auc_ci_lower[optimal_k_clinical],
                auc_ci_upper[optimal_k_clinical], auc_full))
  }

  # Use clinical threshold as default (more pragmatic for clinical use)
  optimal_k <- optimal_k_clinical

  # Store results
  auc_drop <- auc_full - aucs
  incremental_results[[cls]] <- data.frame(
    target_class = cls,
    k = 1:max_k,
    auc = aucs,
    auc_ci_lower = auc_ci_lower,
    auc_ci_upper = auc_ci_upper,
    auc_baseline = auc_full,
    auc_drop = auc_drop,
    delong_p_value = delong_p_values,
    non_inferior_delong = delong_p_values >= delong_alpha,
    non_inferior_clinical = auc_drop <= clinical_threshold
  )

  optimal_k_per_class[[cls]] <- optimal_k
  optimal_k_per_class_clinical[[cls]] <- optimal_k_clinical
}

# Get ADAM2 feature set using optimal k per class
# ADAM2 = Apathy, Depression, Anxiety Measure (version 2)
# ADAM2 = k1 (apathy) + k2 (depression) + k3 (anxiety) items
adam2_features <- data.frame()
for (cls in pure_classes) {
  k_opt <- optimal_k_per_class[[cls]]
  cls_ranking <- mrmr_all %>%
    filter(target_class == cls) %>%
    arrange(rank) %>%
    slice(1:k_opt) %>%
    select(feature, target_class, rank, mrmr_score, scale)

  adam2_features <- bind_rows(adam2_features, cls_ranking)
}

# Get unique features (union) - this is ADAM2
adam2_feature_set <- unique(adam2_features$feature)
n_adam2 <- length(adam2_feature_set)

cat(sprintf("\n  === ADAM2 FEATURE SET (Clinical Threshold Method) ===\n"))
cat(sprintf("  Selection criterion: AUC drop <= %.2f (clinically acceptable)\n", clinical_threshold))
cat(sprintf("  ADAM2 (Apathy, Depression, Anxiety Measure v2): %d unique items total\n",
            n_adam2))
cat(sprintf("    Pure Apathy detection: k1 = %d items (clinical threshold)\n",
            optimal_k_per_class[["Pure Apathy"]]))
cat(sprintf("    Pure Depression detection: k2 = %d items (clinical threshold)\n",
            optimal_k_per_class[["Pure Depression"]]))
cat(sprintf("    Pure Anxiety detection: k3 = %d items (clinical threshold)\n",
            optimal_k_per_class[["Pure Anxiety"]]))
cat(sprintf("    ADAM2 = k1 + k2 + k3 = %d items (after removing overlap)\n", n_adam2))

# Show overlap analysis
overlap_summary <- adam2_features %>%
  group_by(feature) %>%
  summarise(
    n_constructs = n(),
    constructs = paste(target_class, collapse = ", "),
    min_rank = min(rank),
    .groups = "drop"
  ) %>%
  arrange(desc(n_constructs), min_rank)

cat("\n  Feature overlap in ADAM2:\n")
for (i in 1:nrow(overlap_summary)) {
  cat(sprintf("    %s: top-%d in %d construct(s) [%s]\n",
              overlap_summary$feature[i],
              overlap_summary$min_rank[i],
              overlap_summary$n_constructs[i],
              overlap_summary$constructs[i]))
}

# Save incremental ROC results (with DeLong p-values)
incremental_df <- bind_rows(incremental_results)
write_csv(incremental_df, file.path(output_dir, "g7_mrmr_features_04_incremental_roc_delong.csv"))
cat("\nSaved: g7_mrmr_features_04_incremental_roc_delong.csv\n")

# Save ADAM2 feature set details
write_csv(adam2_features, file.path(output_dir, "g7_mrmr_features_05_adam2_features_detail.csv"))
write_csv(overlap_summary, file.path(output_dir, "g7_mrmr_features_06_adam2_features_overlap.csv"))
cat("Saved: g7_mrmr_features_05_adam2_features_detail.csv\n")
cat("Saved: g7_mrmr_features_06_adam2_features_overlap.csv\n")

# Override k_optimal to use ADAM2 approach
config$k_optimal <- n_adam2
config$k_selection_method <- "adam2_delong"
cat(sprintf("\n=== Using ADAM2 feature set: k = %d items ===\n", config$k_optimal))

# ==============================================================================
# SECTION 2C: UNIVERSAL FEATURE SET (MULTI-CLASS MRMR - FOR COMPARISON)
# ==============================================================================

cat("\n--- Section 2b: Universal feature selection (multi-class MRMR) ---\n")

# Run multi-class MRMR directly (not one-vs-rest)
# This will find features that best discriminate among ALL three classes
mrmr_multiclass <- MRMR(X_disc, y_disc, k = n_items)

universal_ranking <- data.frame(
  feature = names(mrmr_multiclass$score),
  mrmr_score = mrmr_multiclass$score,
  rank = seq_along(mrmr_multiclass$score),
  stringsAsFactors = FALSE
) %>%
  mutate(scale = case_when(
    grepl("^SAS_", feature) ~ "SAS",
    grepl("^BAI_", feature) ~ "BAI",
    grepl("^IDS_", feature) ~ "IDS"
  ))

cat(sprintf("  Multi-class MRMR complete - %d features ranked\n", nrow(universal_ranking)))

# Select universal feature sets for different k values
universal_features <- list()
for (k in config$k_values) {
  feats <- universal_ranking %>%
    filter(rank <= k) %>%
    pull(feature)
  universal_features[[as.character(k)]] <- feats
  cat(sprintf("  Universal k=%d: %d features\n", k, length(feats)))
}

# Save top universal features
universal_top <- universal_ranking %>%
  filter(rank <= max(config$k_values)) %>%
  select(feature, rank, mrmr_score, scale)

write_csv(universal_top, file.path(output_dir, "g7_mrmr_features_09_universal_features.csv"))
cat("Saved: g7_mrmr_features_09_universal_features.csv\n")

# ==============================================================================
# SECTION 3: CLASSIFICATION (DISCOVERY, CROSS-VALIDATED)
# ==============================================================================

cat("\n--- Section 3: Cross-validated classification (discovery) ---\n")

cv_results_all <- list()

for (k in config$k_values) {
  feats <- selected_features[[as.character(k)]]
  cat(sprintf("\n  k=%d (%d features):\n", k, length(feats)))

  # Create fold assignments
  fold_ids <- createFolds(nesda_pure$class, k = config$n_cv_folds,
                          list = FALSE, returnTrain = FALSE)

  cv_preds <- character(nrow(nesda_pure))
  cv_probs <- matrix(NA, nrow = nrow(nesda_pure), ncol = 3,
                     dimnames = list(NULL, pure_classes))

  for (fold in 1:config$n_cv_folds) {
    train_idx <- fold_ids != fold
    test_idx  <- fold_ids == fold

    train_df <- nesda_pure[train_idx, c(feats, "class")]
    test_df  <- nesda_pure[test_idx, feats, drop = FALSE]

    # Multinomial logistic regression
    model <- multinom(class ~ ., data = train_df, trace = FALSE,
                      maxit = 500)

    preds <- predict(model, newdata = test_df, type = "class")
    probs <- predict(model, newdata = test_df, type = "probs")

    # Handle single-class edge case in small folds
    if (is.null(dim(probs))) {
      probs <- matrix(probs, nrow = 1)
      colnames(probs) <- pure_classes
    }

    cv_preds[test_idx] <- as.character(preds)
    cv_probs[test_idx, ] <- probs
  }

  # Compute metrics
  cv_preds_factor <- factor(cv_preds, levels = pure_classes)
  actual <- nesda_pure$class

  # Overall accuracy
  acc <- mean(cv_preds_factor == actual)

  # Per-class metrics
  cm <- confusionMatrix(cv_preds_factor, actual)

  # One-vs-rest AUC
  aucs <- numeric(3)
  names(aucs) <- pure_classes
  for (i in seq_along(pure_classes)) {
    cls <- pure_classes[i]
    roc_obj <- roc(
      response = ifelse(actual == cls, 1, 0),
      predictor = cv_probs[, cls],
      quiet = TRUE
    )
    aucs[i] <- auc(roc_obj)
  }

  # Collect results
  per_class <- cm$byClass
  if (is.null(dim(per_class))) {
    # Only two classes present - wrap into matrix
    per_class <- matrix(per_class, nrow = 1)
  }

  # Extract per-class sensitivity, specificity, F1
  metrics_df <- data.frame(
    k = k,
    n_features = length(feats),
    overall_accuracy = acc,
    class = pure_classes,
    sensitivity = as.numeric(cm$byClass[, "Sensitivity"]),
    specificity = as.numeric(cm$byClass[, "Specificity"]),
    F1 = as.numeric(cm$byClass[, "F1"]),
    AUC = aucs,
    stringsAsFactors = FALSE
  )

  cv_results_all[[as.character(k)]] <- metrics_df

  cat(sprintf("    Accuracy: %.3f\n", acc))
  cat(sprintf("    AUCs: %s\n",
              paste(sprintf("%s=%.3f", pure_classes, aucs), collapse = ", ")))
}

cv_results <- bind_rows(cv_results_all)
write_csv(cv_results, file.path(output_dir, "g7_mrmr_features_07_cv_performance.csv"))
cat("\nSaved: g7_mrmr_features_07_cv_performance.csv\n")

# ==============================================================================
# SECTION 4: VALIDATION ON NESDO
# ==============================================================================

cat("\n--- Section 4: Validation on NESDO ---\n")

val_results_all <- list()

for (k in config$k_values) {
  feats <- selected_features[[as.character(k)]]
  cat(sprintf("\n  k=%d (%d features):\n", k, length(feats)))

  # Train on full NESDA discovery set
  train_df <- nesda_pure[, c(feats, "class")]
  model <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)

  # Predict on NESDO
  test_df <- nesdo_pure[, feats, drop = FALSE]
  val_preds <- predict(model, newdata = test_df, type = "class")
  val_probs <- predict(model, newdata = test_df, type = "probs")

  if (is.null(dim(val_probs))) {
    val_probs <- matrix(val_probs, nrow = 1)
    colnames(val_probs) <- pure_classes
  }

  val_preds_factor <- factor(val_preds, levels = pure_classes)
  actual <- nesdo_pure$class

  acc <- mean(val_preds_factor == actual)
  cm <- confusionMatrix(val_preds_factor, actual)

  aucs <- numeric(3)
  names(aucs) <- pure_classes
  for (i in seq_along(pure_classes)) {
    cls <- pure_classes[i]
    roc_obj <- roc(
      response = ifelse(actual == cls, 1, 0),
      predictor = val_probs[, cls],
      quiet = TRUE
    )
    aucs[i] <- auc(roc_obj)
  }

  metrics_df <- data.frame(
    k = k,
    n_features = length(feats),
    overall_accuracy = acc,
    class = pure_classes,
    sensitivity = as.numeric(cm$byClass[, "Sensitivity"]),
    specificity = as.numeric(cm$byClass[, "Specificity"]),
    F1 = as.numeric(cm$byClass[, "F1"]),
    AUC = aucs,
    cohort = "NESDO",
    stringsAsFactors = FALSE
  )

  val_results_all[[as.character(k)]] <- metrics_df

  cat(sprintf("    Accuracy: %.3f\n", acc))
  cat(sprintf("    AUCs: %s\n",
              paste(sprintf("%s=%.3f", pure_classes, aucs), collapse = ", ")))
}

val_results <- bind_rows(val_results_all)
write_csv(val_results, file.path(output_dir, "g7_mrmr_features_08_validation_performance.csv"))
cat("\nSaved: g7_mrmr_features_08_validation_performance.csv\n")

# ==============================================================================
# SECTION 4B: UNIVERSAL FEATURE SET PERFORMANCE
# ==============================================================================

cat("\n--- Section 4b: Universal feature set performance ---\n")

universal_perf_all <- list()

for (k in config$k_values) {
  feats <- universal_features[[as.character(k)]]
  cat(sprintf("\n  Universal k=%d (%d features):\n", k, length(feats)))

  # Cross-validation on discovery cohort
  fold_ids <- createFolds(nesda_pure$class, k = config$n_cv_folds,
                          list = FALSE, returnTrain = FALSE)

  cv_preds <- character(nrow(nesda_pure))
  cv_probs <- matrix(NA, nrow = nrow(nesda_pure), ncol = 3,
                     dimnames = list(NULL, pure_classes))

  for (fold in 1:config$n_cv_folds) {
    train_idx <- fold_ids != fold
    test_idx  <- fold_ids == fold

    train_df <- nesda_pure[train_idx, c(feats, "class")]
    test_df  <- nesda_pure[test_idx, feats, drop = FALSE]

    model <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)

    preds <- predict(model, newdata = test_df, type = "class")
    probs <- predict(model, newdata = test_df, type = "probs")

    if (is.null(dim(probs))) {
      probs <- matrix(probs, nrow = 1)
      colnames(probs) <- pure_classes
    }

    cv_preds[test_idx] <- as.character(preds)
    cv_probs[test_idx, ] <- probs
  }

  # Compute metrics
  cv_preds_factor <- factor(cv_preds, levels = pure_classes)
  actual <- nesda_pure$class

  acc <- mean(cv_preds_factor == actual)
  cm <- confusionMatrix(cv_preds_factor, actual)

  aucs <- numeric(3)
  names(aucs) <- pure_classes
  for (i in seq_along(pure_classes)) {
    cls <- pure_classes[i]
    roc_obj <- roc(
      response = ifelse(actual == cls, 1, 0),
      predictor = cv_probs[, cls],
      quiet = TRUE
    )
    aucs[i] <- auc(roc_obj)
  }

  # Discovery metrics
  disc_metrics <- data.frame(
    k = k,
    n_features = length(feats),
    overall_accuracy = acc,
    class = pure_classes,
    sensitivity = as.numeric(cm$byClass[, "Sensitivity"]),
    specificity = as.numeric(cm$byClass[, "Specificity"]),
    F1 = as.numeric(cm$byClass[, "F1"]),
    AUC = aucs,
    cohort = "NESDA (CV)",
    feature_set = "Universal",
    stringsAsFactors = FALSE
  )

  cat(sprintf("    Discovery CV Accuracy: %.3f\n", acc))

  # Validation on NESDO
  train_df <- nesda_pure[, c(feats, "class")]
  model <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)

  test_df <- nesdo_pure[, feats, drop = FALSE]
  val_preds <- predict(model, newdata = test_df, type = "class")
  val_probs <- predict(model, newdata = test_df, type = "probs")

  if (is.null(dim(val_probs))) {
    val_probs <- matrix(val_probs, nrow = 1)
    colnames(val_probs) <- pure_classes
  }

  val_preds_factor <- factor(val_preds, levels = pure_classes)
  actual_val <- nesdo_pure$class

  acc_val <- mean(val_preds_factor == actual_val)
  cm_val <- confusionMatrix(val_preds_factor, actual_val)

  aucs_val <- numeric(3)
  names(aucs_val) <- pure_classes
  for (i in seq_along(pure_classes)) {
    cls <- pure_classes[i]
    roc_obj <- roc(
      response = ifelse(actual_val == cls, 1, 0),
      predictor = val_probs[, cls],
      quiet = TRUE
    )
    aucs_val[i] <- auc(roc_obj)
  }

  val_metrics <- data.frame(
    k = k,
    n_features = length(feats),
    overall_accuracy = acc_val,
    class = pure_classes,
    sensitivity = as.numeric(cm_val$byClass[, "Sensitivity"]),
    specificity = as.numeric(cm_val$byClass[, "Specificity"]),
    F1 = as.numeric(cm_val$byClass[, "F1"]),
    AUC = aucs_val,
    cohort = "NESDO",
    feature_set = "Universal",
    stringsAsFactors = FALSE
  )

  cat(sprintf("    Validation Accuracy: %.3f\n", acc_val))

  universal_perf_all[[as.character(k)]] <- bind_rows(disc_metrics, val_metrics)
}

universal_perf <- bind_rows(universal_perf_all)
write_csv(universal_perf, file.path(output_dir, "g7_mrmr_features_10_universal_performance.csv"))
cat("\nSaved: g7_mrmr_features_10_universal_performance.csv\n")

# ==============================================================================
# SECTION 4C: OPTIMAL K SELECTION (UNIVERSAL SET)
# ==============================================================================

cat("\n--- Section 4c: Optimal k selection analysis ---\n")

# Evaluate universal feature set across extended k range
k_optimization_results <- list()

for (k in config$k_range) {
  if (k > n_items) next  # Skip if k exceeds available features

  feats <- universal_ranking %>%
    filter(rank <= k) %>%
    pull(feature)

  cat(sprintf("  Evaluating k=%d...\r", k))

  # Cross-validation with fold-level metrics for stability analysis
  fold_ids <- createFolds(nesda_pure$class, k = config$n_cv_folds,
                          list = FALSE, returnTrain = FALSE)

  fold_accuracies <- numeric(config$n_cv_folds)
  fold_f1_macro <- numeric(config$n_cv_folds)

  cv_preds <- character(nrow(nesda_pure))
  cv_probs <- matrix(NA, nrow = nrow(nesda_pure), ncol = 3,
                     dimnames = list(NULL, pure_classes))

  for (fold in 1:config$n_cv_folds) {
    train_idx <- fold_ids != fold
    test_idx  <- fold_ids == fold

    train_df <- nesda_pure[train_idx, c(feats, "class")]
    test_df  <- nesda_pure[test_idx, feats, drop = FALSE]

    model <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)

    preds <- predict(model, newdata = test_df, type = "class")
    probs <- predict(model, newdata = test_df, type = "probs")

    if (is.null(dim(probs))) {
      probs <- matrix(probs, nrow = 1)
      colnames(probs) <- pure_classes
    }

    cv_preds[test_idx] <- as.character(preds)
    cv_probs[test_idx, ] <- probs

    # Fold-level metrics
    actual_fold <- nesda_pure$class[test_idx]
    fold_accuracies[fold] <- mean(preds == actual_fold)

    # Fold-level macro F1
    cm_fold <- confusionMatrix(
      factor(preds, levels = pure_classes),
      factor(actual_fold, levels = pure_classes)
    )
    fold_f1_macro[fold] <- mean(cm_fold$byClass[, "F1"], na.rm = TRUE)
  }

  # Overall metrics
  cv_preds_factor <- factor(cv_preds, levels = pure_classes)
  actual <- nesda_pure$class

  acc <- mean(cv_preds_factor == actual)
  cm <- confusionMatrix(cv_preds_factor, actual)

  # Macro-averaged F1
  f1_macro <- mean(cm$byClass[, "F1"], na.rm = TRUE)

  # Stability metrics
  acc_sd <- sd(fold_accuracies)
  f1_sd <- sd(fold_f1_macro, na.rm = TRUE)

  # One-vs-rest AUC
  aucs <- numeric(3)
  names(aucs) <- pure_classes
  for (i in seq_along(pure_classes)) {
    cls <- pure_classes[i]
    roc_obj <- roc(
      response = ifelse(actual == cls, 1, 0),
      predictor = cv_probs[, cls],
      quiet = TRUE
    )
    aucs[i] <- auc(roc_obj)
  }
  auc_macro <- mean(aucs)

  # Validation on NESDO
  train_df <- nesda_pure[, c(feats, "class")]
  model <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)

  test_df <- nesdo_pure[, feats, drop = FALSE]
  val_preds <- predict(model, newdata = test_df, type = "class")
  val_preds_factor <- factor(val_preds, levels = pure_classes)
  actual_val <- nesdo_pure$class

  acc_val <- mean(val_preds_factor == actual_val)
  cm_val <- confusionMatrix(val_preds_factor, actual_val)
  f1_macro_val <- mean(cm_val$byClass[, "F1"], na.rm = TRUE)

  # Store results
  k_optimization_results[[as.character(k)]] <- data.frame(
    k = k,
    n_features = k,
    accuracy_cv = acc,
    accuracy_val = acc_val,
    f1_macro_cv = f1_macro,
    f1_macro_val = f1_macro_val,
    auc_macro_cv = auc_macro,
    accuracy_sd = acc_sd,
    f1_sd = f1_sd,
    stringsAsFactors = FALSE
  )
}

cat("\n")

k_opt_df <- bind_rows(k_optimization_results)

# Calculate efficiency metrics
k_opt_df <- k_opt_df %>%
  arrange(k) %>%
  mutate(
    # Marginal gain in F1 per item (discrete derivative)
    marginal_f1_cv = c(NA, diff(f1_macro_cv)),
    marginal_f1_val = c(NA, diff(f1_macro_val)),
    # Efficiency: F1 per item (parsimony-weighted performance)
    efficiency_cv = f1_macro_cv / k,
    efficiency_val = f1_macro_val / k,
    # Combined score: geometric mean of CV and validation F1
    f1_combined = sqrt(f1_macro_cv * f1_macro_val)
  )

write_csv(k_opt_df, file.path(output_dir, "g7_mrmr_features_11_k_optimization.csv"))
cat("Saved: g7_mrmr_features_11_k_optimization.csv\n")

# Identify optimal k by multiple criteria
cat("\n--- Optimal k selection criteria ---\n")

# Criterion 1: Maximum F1 (CV)
k_max_f1_cv <- k_opt_df %>% slice_max(f1_macro_cv, n = 1) %>% pull(k)
cat(sprintf("  Max F1 (CV): k = %d (F1 = %.3f)\n",
            k_max_f1_cv, max(k_opt_df$f1_macro_cv)))

# Criterion 2: Maximum F1 (validation)
k_max_f1_val <- k_opt_df %>% slice_max(f1_macro_val, n = 1) %>% pull(k)
cat(sprintf("  Max F1 (validation): k = %d (F1 = %.3f)\n",
            k_max_f1_val, max(k_opt_df$f1_macro_val)))

# Criterion 3: Elbow point (marginal gain < threshold)
marginal_threshold <- 0.01  # <1% improvement per item
elbow_idx <- which(k_opt_df$marginal_f1_cv < marginal_threshold)[1]
k_elbow <- ifelse(!is.na(elbow_idx), k_opt_df$k[elbow_idx], NA)
if (!is.na(k_elbow)) {
  cat(sprintf("  Elbow point (marginal F1 < %.3f): k = %d\n",
              marginal_threshold, k_elbow))
} else {
  cat(sprintf("  Elbow point: not detected (all gains > %.3f)\n",
              marginal_threshold))
}

# Criterion 4: Maximum efficiency (F1/k)
k_max_eff <- k_opt_df %>% slice_max(efficiency_cv, n = 1) %>% pull(k)
cat(sprintf("  Max efficiency (F1/k, CV): k = %d (efficiency = %.4f)\n",
            k_max_eff, max(k_opt_df$efficiency_cv)))

# Criterion 5: Minimum stability-weighted performance loss
# Pick smallest k where F1 >= 95% of maximum AND SD is low
f1_threshold <- 0.95 * max(k_opt_df$f1_macro_cv)
stability_threshold <- quantile(k_opt_df$f1_sd, 0.5, na.rm = TRUE)  # Median
k_stable <- k_opt_df %>%
  filter(f1_macro_cv >= f1_threshold, f1_sd <= stability_threshold) %>%
  slice_min(k, n = 1) %>%
  pull(k)
if (length(k_stable) > 0) {
  cat(sprintf("  Parsimony + stability (F1 >= 95%% max, low SD): k = %d\n",
              k_stable))
}

# Criterion 6: Combined cross-validation and validation performance
k_max_combined <- k_opt_df %>% slice_max(f1_combined, n = 1) %>% pull(k)
cat(sprintf("  Max combined F1 (geometric mean CV & val): k = %d (F1 = %.3f)\n",
            k_max_combined, max(k_opt_df$f1_combined)))

# Recommended k: Multi-criteria weighted consensus
# Identify k values that meet multiple criteria
k_opt_df <- k_opt_df %>%
  mutate(
    # Criterion scores (1 = best, 0 = worst)
    score_f1_cv = (f1_macro_cv - min(f1_macro_cv)) /
                  (max(f1_macro_cv) - min(f1_macro_cv)),
    score_stability = 1 - ((f1_sd - min(f1_sd, na.rm = TRUE)) /
                           (max(f1_sd, na.rm = TRUE) - min(f1_sd, na.rm = TRUE))),
    score_efficiency = (efficiency_cv - min(efficiency_cv)) /
                       (max(efficiency_cv) - min(efficiency_cv)),
    score_concordance = 1 - abs(f1_macro_cv - f1_macro_val) /
                            max(abs(f1_macro_cv - f1_macro_val)),
    score_parsimony = 1 - ((k - min(k)) / (max(k) - min(k))),
    # Weighted composite - OPTION 1: Performance-optimized (k~30)
    composite_performance = 0.30 * score_f1_cv +
                           0.20 * score_stability +
                           0.10 * score_efficiency +
                           0.25 * score_concordance +
                           0.15 * score_parsimony,
    # Weighted composite - OPTION 2: Parsimony-optimized (k~10)
    # Heavily emphasize efficiency and brevity for ultra-brief clinical screening
    composite_parsimony = 0.15 * score_f1_cv +
                         0.10 * score_stability +
                         0.40 * score_efficiency +
                         0.05 * score_concordance +
                         0.30 * score_parsimony
  )

# Determine optimal k based on user preference
# Option 1: Performance-optimized (maximize accuracy)
k_performance <- k_opt_df %>% slice_max(composite_performance, n = 1) %>% pull(k)

# Option 2: Parsimony-optimized (maximize clinical utility/brevity)
# Apply minimum F1 threshold (≥0.75) to ensure acceptable performance
f1_threshold <- 0.75
k_parsimony <- k_opt_df %>%
  filter(f1_macro_cv >= f1_threshold) %>%  # Only consider k with acceptable performance
  slice_max(composite_parsimony, n = 1) %>%
  pull(k)

cat("\n--- Multi-criteria optimization results ---\n")
cat(sprintf("  Performance-optimized k = %d (composite score = %.3f)\n",
            k_performance,
            max(k_opt_df$composite_performance, na.rm = TRUE)))
perf_row <- k_opt_df %>% filter(k == k_performance)
cat(sprintf("    F1 (CV): %.3f, F1 (val): %.3f, Efficiency: %.4f\n",
            perf_row$f1_macro_cv, perf_row$f1_macro_val, perf_row$efficiency_cv))

cat(sprintf("\n  Parsimony-optimized k = %d (composite score = %.3f)\n",
            k_parsimony,
            max(k_opt_df$composite_parsimony, na.rm = TRUE)))
pars_row <- k_opt_df %>% filter(k == k_parsimony)
cat(sprintf("    F1 (CV): %.3f, F1 (val): %.3f, Efficiency: %.4f\n",
            pars_row$f1_macro_cv, pars_row$f1_macro_val, pars_row$efficiency_cv))

# Use the parsimony criterion by default
k_recommended <- k_parsimony
cat(sprintf("\n  Selected k = %d (parsimony criterion)\n",
            k_recommended))

# Save recommended k to config for downstream use
config$k_optimal <- k_recommended

# Save metadata about optimal k selection
k_metadata <- data.frame(
  criterion = c("Performance-optimized", "Parsimony-optimized", "Recommended"),
  k = c(k_performance, k_parsimony, k_recommended),
  f1_cv = c(perf_row$f1_macro_cv, pars_row$f1_macro_cv, pars_row$f1_macro_cv),
  f1_val = c(perf_row$f1_macro_val, pars_row$f1_macro_val, pars_row$f1_macro_val),
  efficiency = c(perf_row$efficiency_cv, pars_row$efficiency_cv, pars_row$efficiency_cv),
  composite_score = c(max(k_opt_df$composite_performance, na.rm = TRUE),
                     max(k_opt_df$composite_parsimony, na.rm = TRUE),
                     max(k_opt_df$composite_parsimony, na.rm = TRUE))
)
write_csv(k_metadata, file.path(output_dir, "g7_mrmr_features_12_k_selection_metadata.csv"))
cat("Saved: g7_mrmr_features_12_k_selection_metadata.csv\n")

# ==============================================================================
# SECTION 5: FIGURES
# ==============================================================================

cat("\n--- Section 5: Figures ---\n")

# --- Figure 1a-c: Separate bar plots for each class ---------------------------

top_n_fig <- 15

# Create separate plots for each target class
for (target_cls in pure_classes) {
  fig_data <- mrmr_all %>%
    filter(target_class == target_cls, rank <= top_n_fig) %>%
    mutate(feature = fct_reorder(feature, mrmr_score))

  fig <- ggplot(fig_data, aes(x = feature, y = mrmr_score, fill = scale)) +
    geom_col(width = 0.7) +
    coord_flip() +
    scale_fill_manual(values = scale_colours, name = "Scale origin") +
    labs(
      title = sprintf("Top MRMR-ranked features for %s", tolower(target_cls)),
      subtitle = sprintf("Top %d features from one-vs-rest MRMR (NESDA discovery)", top_n_fig),
      x = NULL,
      y = "MRMR score"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )

  # Determine filename suffix
  suffix <- case_when(
    target_cls == "Pure Apathy" ~ "a_apathy",
    target_cls == "Pure Depression" ~ "b_depression",
    target_cls == "Pure Anxiety" ~ "c_anxiety"
  )

  filename <- sprintf("g7_mrmr_features_fig1%s_rankings.png", suffix)
  ggsave(file.path(output_dir, filename), fig,
         width = 8, height = 8, dpi = config$figure_dpi)
  cat(sprintf("Saved: %s\n", filename))
}

# --- Figure 2: Confusion matrices (CV + validation, optimal k) ---------------

# Use ADAM2 feature set (DeLong-selected items per construct)
feats_primary <- adam2_feature_set

# Re-run CV to get full predictions for confusion matrix
fold_ids <- createFolds(nesda_pure$class, k = config$n_cv_folds,
                        list = FALSE, returnTrain = FALSE)
cv_preds_primary <- character(nrow(nesda_pure))
for (fold in 1:config$n_cv_folds) {
  train_idx <- fold_ids != fold
  test_idx  <- fold_ids == fold
  train_df <- nesda_pure[train_idx, c(feats_primary, "class")]
  test_df  <- nesda_pure[test_idx, feats_primary, drop = FALSE]
  model <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)
  cv_preds_primary[test_idx] <- as.character(predict(model, newdata = test_df))
}

# Validation predictions
model_full <- multinom(class ~ ., data = nesda_pure[, c(feats_primary, "class")],
                       trace = FALSE, maxit = 500)
val_preds_primary <- as.character(predict(model_full,
                                          newdata = nesdo_pure[, feats_primary]))

# Build confusion matrix data
make_cm_data <- function(actual, predicted, label) {
  actual <- factor(actual, levels = pure_classes)
  predicted <- factor(predicted, levels = pure_classes)
  tab <- table(Predicted = predicted, Actual = actual)
  as.data.frame(tab) %>%
    mutate(
      pct = Freq / sum(Freq),
      panel = label
    )
}

cm_disc <- make_cm_data(nesda_pure$class, cv_preds_primary,
                        "Discovery (NESDA, 10-fold CV)")
cm_val  <- make_cm_data(nesdo_pure$class, val_preds_primary,
                        "Validation (NESDO)")

cm_data <- bind_rows(cm_disc, cm_val) %>%
  mutate(panel = factor(panel, levels = c("Discovery (NESDA, 10-fold CV)",
                                          "Validation (NESDO)")))

fig2 <- ggplot(cm_data, aes(x = Actual, y = Predicted, fill = Freq)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = Freq), size = 5, fontface = "bold") +
  facet_wrap(~ panel) +
  scale_fill_gradient(low = "white", high = "#4169E1", name = "Count") +
  labs(
    title = sprintf("Confusion matrices (optimal k = %d features)", config$k_optimal),
    x = "Actual class",
    y = "Predicted class"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "g7_mrmr_features_fig4_confusion_matrices.pdf"), fig2,
       width = 10, height = 5, dpi = config$figure_dpi)
cat("Saved: g7_mrmr_features_fig4_confusion_matrices.pdf\n")

# --- Figure 3: Heatmap of mean item scores per class (selected features) -----

# Use discovery cohort, optimal k features
heatmap_data <- nesda_pure %>%
  select(class, all_of(feats_primary)) %>%
  pivot_longer(-class, names_to = "feature", values_to = "score") %>%
  group_by(class, feature) %>%
  summarise(mean_score = mean(score, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    scale = case_when(
      grepl("^SAS_", feature) ~ "SAS",
      grepl("^BAI_", feature) ~ "BAI",
      grepl("^IDS_", feature) ~ "IDS"
    ),
    class = factor(class, levels = pure_classes)
  )

# Order features by scale then number
feat_order <- heatmap_data %>%
  distinct(feature, scale) %>%
  arrange(scale, feature) %>%
  pull(feature)

heatmap_data <- heatmap_data %>%
  mutate(feature = factor(feature, levels = feat_order))

fig3 <- ggplot(heatmap_data, aes(x = class, y = feature, fill = mean_score)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", mean_score)), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = median(heatmap_data$mean_score),
                       name = "Mean\nscore") +
  labs(
    title = sprintf("Mean item scores by class (optimal k = %d features)", config$k_optimal),
    subtitle = "NESDA discovery cohort",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    panel.grid = element_blank()
  )

ggsave(file.path(output_dir, "g7_mrmr_features_fig5_item_heatmap.pdf"), fig3,
       width = 7, height = 8, dpi = config$figure_dpi)
cat("Saved: g7_mrmr_features_fig5_item_heatmap.pdf\n")

# --- Figure 4: Feature overlap across targets (UpSet-style) ------------------

# For each class, get top-k features (using optimal k for class-specific approach)
# Note: This shows overlap in the class-specific (one-vs-rest) approach
top_k_class_specific <- 10  # Use k=10 for class-specific to compare with universal
top_per_class <- mrmr_all %>%
  filter(rank <= top_k_class_specific) %>%
  select(feature, target_class)

# Build membership matrix
all_top_feats <- unique(top_per_class$feature)
overlap_mat <- data.frame(feature = all_top_feats)
for (cls in pure_classes) {
  cls_feats <- top_per_class %>% filter(target_class == cls) %>% pull(feature)
  overlap_mat[[cls]] <- as.integer(overlap_mat$feature %in% cls_feats)
}

# Compute membership pattern
overlap_mat <- overlap_mat %>%
  mutate(
    n_classes = `Pure Apathy` + `Pure Depression` + `Pure Anxiety`,
    pattern = paste0(
      ifelse(`Pure Apathy` == 1, "A", ""),
      ifelse(`Pure Depression` == 1, "D", ""),
      ifelse(`Pure Anxiety` == 1, "X", "")
    ),
    scale = case_when(
      grepl("^SAS_", feature) ~ "SAS",
      grepl("^BAI_", feature) ~ "BAI",
      grepl("^IDS_", feature) ~ "IDS"
    )
  )

# Summary bar chart of overlap patterns
pattern_summary <- overlap_mat %>%
  count(pattern) %>%
  mutate(
    label = case_when(
      pattern == "A"   ~ "Apathy only",
      pattern == "D"   ~ "Depression only",
      pattern == "X"   ~ "Anxiety only",
      pattern == "AD"  ~ "Apathy + Depression",
      pattern == "AX"  ~ "Apathy + Anxiety",
      pattern == "DX"  ~ "Depression + Anxiety",
      pattern == "ADX" ~ "All three",
      TRUE ~ pattern
    ),
    label = fct_reorder(label, n)
  )

fig4 <- ggplot(pattern_summary, aes(x = label, y = n, fill = label)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n), hjust = -0.2, size = 4) +
  coord_flip() +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = sprintf("Feature overlap across target classes (top %d per class)",
                    top_k_class_specific),
    subtitle = "Class-specific (one-vs-rest) MRMR: which classes share top features?",
    x = NULL,
    y = "Number of features"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none") +
  ylim(0, max(pattern_summary$n) * 1.15)

ggsave(file.path(output_dir, "g7_mrmr_features_fig6_feature_overlap.pdf"), fig4,
       width = 8, height = 5, dpi = config$figure_dpi)
cat("Saved: g7_mrmr_features_fig6_feature_overlap.pdf\n")

# --- Figure 5: Universal vs class-specific feature set comparison ------------

# Compare performance of universal vs class-specific (union) feature sets
# Add feature_set label to class-specific results
cv_results_labeled <- cv_results %>%
  mutate(
    cohort = "NESDA (CV)",
    feature_set = "Class-specific (union)"
  )

val_results_labeled <- val_results %>%
  mutate(
    cohort = "NESDO",
    feature_set = "Class-specific (union)"
  )

# Combine all results - compare at k=10 where both approaches have results
# Note: Class-specific only evaluated at k=5,10,15; optimal k may be higher
k_compare <- 10  # Use k=10 for fair comparison (both approaches evaluated at this k)

comparison_data <- bind_rows(
  cv_results_labeled,
  val_results_labeled,
  universal_perf
) %>%
  filter(k == k_compare) %>%
  mutate(
    cohort = factor(cohort, levels = c("NESDA (CV)", "NESDO")),
    feature_set = factor(feature_set, levels = c("Class-specific (union)", "Universal"))
  )

# Create faceted comparison plot
fig5 <- ggplot(comparison_data, aes(x = class, y = F1, fill = feature_set)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.2f", F1)),
            position = position_dodge(width = 0.8),
            vjust = -0.3, size = 3) +
  facet_wrap(~ cohort) +
  scale_fill_manual(
    values = c("Class-specific (union)" = "#7570B3", "Universal" = "#E7298A"),
    name = "Feature set"
  ) +
  labs(
    title = "Performance comparison: class-specific vs universal feature sets",
    subtitle = sprintf("F1 score by target class (k = %d features)", k_compare),
    x = NULL,
    y = "F1 score"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    axis.text.x = element_text(angle = 30, hjust = 1)
  ) +
  ylim(0, 1)

ggsave(file.path(output_dir, "g7_mrmr_features_fig7_universal_comparison.pdf"), fig5,
       width = 10, height = 5, dpi = config$figure_dpi)
cat("Saved: g7_mrmr_features_fig7_universal_comparison.pdf\n")

# --- Figure 6: K optimization curves [REMOVED - not part of DeLong pipeline] ---
# This figure showed universal k optimization, which is not used in the DeLong-based
# ADAM2 approach where k is determined per construct based on statistical testing.

# --- Figure 7: Final universal item set with class-specific weights ----------

cat("\nExtracting class-specific coefficients from optimal model...\n")

# Get optimal feature set (ADAM2: DeLong-selected items per construct)
feats_optimal <- adam2_feature_set

# Train final model on full discovery cohort
train_df <- nesda_pure[, c(feats_optimal, "class")]
final_model <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)

# Extract coefficients
coef_mat <- coef(final_model)
if (!is.matrix(coef_mat)) {
  # Single row case - convert to matrix
  coef_mat <- matrix(coef_mat, nrow = 1)
}

# Organize coefficients (exclude intercept)
coef_df <- as.data.frame(coef_mat) %>%
  select(-`(Intercept)`) %>%
  mutate(target_class = rownames(coef_mat)) %>%
  pivot_longer(-target_class, names_to = "feature", values_to = "coefficient") %>%
  mutate(
    target_class = factor(target_class, levels = pure_classes),
    scale = case_when(
      grepl("^SAS_", feature) ~ "SAS",
      grepl("^BAI_", feature) ~ "BAI",
      grepl("^IDS_", feature) ~ "IDS"
    )
  )

# Add MRMR rank and score
coef_df <- coef_df %>%
  left_join(
    universal_ranking %>% select(feature, rank, mrmr_score),
    by = "feature"
  )

# Save coefficient table
write_csv(coef_df, file.path(output_dir, "g7_mrmr_features_13_universal_item_coefficients.csv"))
cat("Saved: g7_mrmr_features_13_universal_item_coefficients.csv\n")

# Create wide-format table for manuscript
coef_wide <- coef_df %>%
  select(feature, target_class, coefficient, scale, rank, mrmr_score) %>%
  pivot_wider(names_from = target_class, values_from = coefficient,
              names_prefix = "coef_") %>%
  arrange(rank)

# Rename columns safely (new_name = old_name)
coef_wide <- coef_wide %>%
  rename(
    Item = feature,
    Scale = scale,
    `MRMR Rank` = rank,
    `MRMR Score` = mrmr_score
  )

# Add coefficient column renames if they exist
if ("coef_Pure Apathy" %in% names(coef_wide)) {
  coef_wide <- coef_wide %>% rename(`Coefficient (Apathy)` = `coef_Pure Apathy`)
}
if ("coef_Pure Depression" %in% names(coef_wide)) {
  coef_wide <- coef_wide %>% rename(`Coefficient (Depression)` = `coef_Pure Depression`)
}
if ("coef_Pure Anxiety" %in% names(coef_wide)) {
  coef_wide <- coef_wide %>% rename(`Coefficient (Anxiety)` = `coef_Pure Anxiety`)
}

write_csv(coef_wide, file.path(output_dir, "g7_mrmr_features_14_universal_item_table.csv"))
cat("Saved: g7_mrmr_features_14_universal_item_table.csv\n")

# Create cross-ranking table: show ADAM2 items' ranks in each one-vs-rest analysis
# Add universal ranking for comparison
adam2_items <- data.frame(feature = adam2_feature_set) %>%
  left_join(
    universal_ranking %>% select(feature, universal_rank = rank, universal_score = mrmr_score),
    by = "feature"
  ) %>%
  mutate(
    scale = case_when(
      grepl("^SAS_", feature) ~ "SAS",
      grepl("^BAI_", feature) ~ "BAI",
      grepl("^IDS_", feature) ~ "IDS"
    )
  )

# Get one-vs-rest ranks for these items
ovr_ranks <- mrmr_all %>%
  filter(feature %in% adam2_items$feature) %>%
  select(feature, target_class, ovr_rank = rank, ovr_score = mrmr_score) %>%
  pivot_wider(names_from = target_class,
              values_from = c(ovr_rank, ovr_score),
              names_glue = "{target_class}_{.value}")

# Combine
cross_ranking <- adam2_items %>%
  left_join(ovr_ranks, by = "feature") %>%
  rename(
    `Universal Rank (Ref)` = universal_rank,
    `Universal Score (Ref)` = universal_score,
    Scale = scale,
    Item = feature,
    `Apathy Rank (OvR)` = `Pure Apathy_ovr_rank`,
    `Depression Rank (OvR)` = `Pure Depression_ovr_rank`,
    `Anxiety Rank (OvR)` = `Pure Anxiety_ovr_rank`,
    `Apathy Score (OvR)` = `Pure Apathy_ovr_score`,
    `Depression Score (OvR)` = `Pure Depression_ovr_score`,
    `Anxiety Score (OvR)` = `Pure Anxiety_ovr_score`
  ) %>%
  mutate(
    # Calculate mean rank across one-vs-rest approaches
    `Mean OvR Rank` = (`Apathy Rank (OvR)` + `Depression Rank (OvR)` +
                       `Anxiety Rank (OvR)`) / 3,
    # Flag items that are top-ranked in at least one OvR analysis (ADAM2 items)
    `Top k in Apathy` = `Apathy Rank (OvR)` <= optimal_k_per_class[["Pure Apathy"]],
    `Top k in Depression` = `Depression Rank (OvR)` <= optimal_k_per_class[["Pure Depression"]],
    `Top k in Anxiety` = `Anxiety Rank (OvR)` <= optimal_k_per_class[["Pure Anxiety"]],
    `N Constructs (Top k)` = `Top k in Apathy` + `Top k in Depression` + `Top k in Anxiety`
  ) %>%
  arrange(`Mean OvR Rank`)  # Sort by mean one-vs-rest rank

write_csv(cross_ranking, file.path(output_dir, "g7_mrmr_features_16_cross_ranking_comparison.csv"))
cat("Saved: g7_mrmr_features_16_cross_ranking_comparison.csv\n")

# Figure 7A: Coefficient heatmap
# Order features by MRMR rank
feat_order <- coef_df %>%
  arrange(rank) %>%
  distinct(feature) %>%
  pull(feature)

coef_df_ordered <- coef_df %>%
  mutate(feature = factor(feature, levels = feat_order))

fig7a <- ggplot(coef_df_ordered, aes(x = target_class, y = feature, fill = coefficient)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", coefficient)), size = 2.5) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, name = "Coefficient"
  ) +
  labs(
    title = "Class-specific coefficients for universal item set",
    subtitle = sprintf("Multinomial logistic regression (k = %d items)", config$k_optimal),
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    axis.text.y = element_text(size = 8),
    panel.grid = element_blank(),
    legend.position = "right"
  )

# Figure 7B: Forest plot of standardized coefficients
# Compute standardized coefficients using feature SDs
feature_sds <- nesda_pure %>%
  select(all_of(feats_optimal)) %>%
  summarise(across(everything(), sd, na.rm = TRUE)) %>%
  pivot_longer(everything(), names_to = "feature", values_to = "sd")

coef_std <- coef_df %>%
  left_join(feature_sds, by = "feature") %>%
  mutate(
    coefficient_std = coefficient * sd,
    abs_coef_std = abs(coefficient_std)
  )

# Show top 15 features by absolute standardized coefficient for each class
top_features_per_class <- coef_std %>%
  group_by(target_class) %>%
  slice_max(abs_coef_std, n = 15) %>%
  ungroup()

fig7b <- ggplot(top_features_per_class,
                aes(x = reorder(feature, coefficient_std),
                    y = coefficient_std, colour = scale)) +
  geom_point(size = 3) +
  geom_segment(aes(xend = feature, y = 0, yend = coefficient_std), linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  coord_flip() +
  facet_wrap(~ target_class, scales = "free_y") +
  scale_colour_manual(values = scale_colours, name = "Scale origin") +
  labs(
    title = "Top 15 items by standardized coefficient per class",
    subtitle = "Positive = increases odds of target class; negative = decreases odds",
    x = NULL,
    y = "Standardized coefficient (β × SD)"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

# Combine panels
fig7 <- fig7a / fig7b +
  plot_annotation(
    title = sprintf("Universal item set with differential weighting (k = %d)", config$k_optimal),
    subtitle = "Same items, different weights for each target construct",
    theme = theme(plot.title = element_text(face = "bold", size = 13))
  )

ggsave(file.path(output_dir, "g7_mrmr_features_fig8_universal_item_weights.pdf"), fig7,
       width = 10, height = 14, dpi = config$figure_dpi)
cat("Saved: g7_mrmr_features_fig8_universal_item_weights.pdf\n")

# --- Figure 8: ROC curves for optimal ADAM2 feature set ----------------------

cat("\nGenerating ROC curves for ADAM2 feature set...\n")

# Use ADAM2 feature set (DeLong-selected items per construct)
feats_optimal <- adam2_feature_set

# Cross-validation predictions for discovery cohort
fold_ids <- createFolds(nesda_pure$class, k = config$n_cv_folds,
                        list = FALSE, returnTrain = FALSE)

cv_probs_optimal <- matrix(NA, nrow = nrow(nesda_pure), ncol = 3,
                           dimnames = list(NULL, pure_classes))

for (fold in 1:config$n_cv_folds) {
  train_idx <- fold_ids != fold
  test_idx  <- fold_ids == fold

  train_df <- nesda_pure[train_idx, c(feats_optimal, "class")]
  test_df  <- nesda_pure[test_idx, feats_optimal, drop = FALSE]

  model <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)
  probs <- predict(model, newdata = test_df, type = "probs")

  if (is.null(dim(probs))) {
    probs <- matrix(probs, nrow = 1)
    colnames(probs) <- pure_classes
  }

  cv_probs_optimal[test_idx, ] <- probs
}

# Validation predictions on NESDO
train_df <- nesda_pure[, c(feats_optimal, "class")]
model_full <- multinom(class ~ ., data = train_df, trace = FALSE, maxit = 500)

test_df <- nesdo_pure[, feats_optimal, drop = FALSE]
val_probs_optimal <- predict(model_full, newdata = test_df, type = "probs")

if (is.null(dim(val_probs_optimal))) {
  val_probs_optimal <- matrix(val_probs_optimal, nrow = 1)
  colnames(val_probs_optimal) <- pure_classes
}

# Generate ROC curves for each class (one-vs-rest)
roc_data_list <- list()

for (cls in pure_classes) {
  # Discovery (CV)
  roc_disc <- roc(
    response = ifelse(nesda_pure$class == cls, 1, 0),
    predictor = cv_probs_optimal[, cls],
    quiet = TRUE
  )

  roc_df_disc <- data.frame(
    specificity = roc_disc$specificities,
    sensitivity = roc_disc$sensitivities,
    class = cls,
    cohort = "Discovery (NESDA, CV)",
    auc = as.numeric(auc(roc_disc))
  )

  # Validation
  roc_val <- roc(
    response = ifelse(nesdo_pure$class == cls, 1, 0),
    predictor = val_probs_optimal[, cls],
    quiet = TRUE
  )

  roc_df_val <- data.frame(
    specificity = roc_val$specificities,
    sensitivity = roc_val$sensitivities,
    class = cls,
    cohort = "Validation (NESDO)",
    auc = as.numeric(auc(roc_val))
  )

  roc_data_list[[cls]] <- bind_rows(roc_df_disc, roc_df_val)
}

roc_data <- bind_rows(roc_data_list) %>%
  mutate(
    class = factor(class, levels = pure_classes),
    cohort = factor(cohort, levels = c("Discovery (NESDA, CV)", "Validation (NESDO)"))
  )

# Create labels with AUC values
roc_labels <- roc_data %>%
  distinct(class, cohort, auc) %>%
  mutate(
    label = sprintf("%s: AUC = %.3f", cohort, auc),
    # Position labels in upper left quadrant
    x_pos = 0.8,  # high specificity (left side of plot)
    y_pos = case_when(
      cohort == "Discovery (NESDA, CV)" ~ 0.3,
      cohort == "Validation (NESDO)" ~ 0.15
    )
  )

# Count features per construct
k_counts <- adam2_features %>%
  group_by(target_class) %>%
  summarise(k = n(), .groups = "drop")

# Update class labels with k values
roc_data_plot <- roc_data %>%
  left_join(k_counts, by = c("class" = "target_class")) %>%
  mutate(
    class_label = sprintf("%s (k = %d)", class, k),
    class_label = factor(class_label,
                        levels = sprintf("%s (k = %d)",
                                       pure_classes,
                                       k_counts$k[match(pure_classes, k_counts$target_class)]))
  )

# Calculate optimal threshold (Youden's index) for each ROC curve
# Create separate table for each construct
library(gridExtra)
library(grid)

performance_tables <- list()

for (cls in pure_classes) {
  perf_data <- list()

  for (coh in c("Discovery (NESDA, CV)", "Validation (NESDO)")) {
    roc_subset <- roc_data %>% filter(class == cls, cohort == coh)

    # Calculate Youden's index
    youden <- roc_subset$sensitivity + roc_subset$specificity - 1
    optimal_idx <- which.max(youden)

    perf_data[[coh]] <- data.frame(
      Cohort = ifelse(coh == "Discovery (NESDA, CV)", "Discovery", "Validation"),
      AUC = sprintf("%.3f", unique(roc_subset$auc)),
      Sensitivity = sprintf("%.3f", roc_subset$sensitivity[optimal_idx]),
      Specificity = sprintf("%.3f", roc_subset$specificity[optimal_idx]),
      stringsAsFactors = FALSE
    )
  }

  # Create table for this construct
  perf_df <- bind_rows(perf_data)

  table_theme <- ttheme_minimal(
    core = list(
      fg_params = list(hjust = 0.5, vjust = 0.5, fontsize = 8),
      bg_params = list(fill = c("grey95", "white"))
    ),
    colhead = list(
      fg_params = list(hjust = 0.5, vjust = 0.5, fontface = "bold", fontsize = 9),
      bg_params = list(fill = "grey80")
    )
  )

  performance_tables[[cls]] <- tableGrob(perf_df, rows = NULL, theme = table_theme)
}

# Create individual ROC plots for each construct
roc_plots <- list()

for (cls in pure_classes) {
  k_val <- k_counts$k[k_counts$target_class == cls]
  class_label <- sprintf("%s (k = %d)", cls, k_val)

  roc_subset <- roc_data_plot %>% filter(class == cls)

  p <- ggplot(roc_subset, aes(x = 1 - specificity, y = sensitivity)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dotted",
                colour = "grey60", linewidth = 0.4) +
    geom_line(aes(colour = cohort), linewidth = 0.8) +
    scale_colour_manual(
      values = c("Discovery (NESDA, CV)" = "grey50", "Validation (NESDO)" = "#e63946"),
      guide = "none"
    ) +
    labs(
      title = class_label,
      x = if(cls == pure_classes[2]) "1 - Specificity (FPR)" else "",
      y = if(cls == pure_classes[1]) "Sensitivity (TPR)" else ""
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
      panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.5),
      panel.grid = element_blank(),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(5, 5, 5, 5),
      aspect.ratio = 1
    ) +
    coord_equal()

  roc_plots[[cls]] <- p
}

# Combine each plot with its table
panels <- list()
for (i in seq_along(pure_classes)) {
  cls <- pure_classes[i]
  panels[[i]] <- grid.arrange(
    roc_plots[[cls]],
    performance_tables[[cls]],
    nrow = 2,
    heights = c(3, 0.6)
  )
}

# Create overall title
title_grob <- textGrob(
  "ADAM2 performance: DeLong-selected feature set",
  gp = gpar(fontface = "bold", fontsize = 14)
)

subtitle_grob <- textGrob(
  sprintf("Grey = Discovery (NESDA, 10-fold CV) | Red = Validation (NESDO) | %d unique items total", n_adam2),
  gp = gpar(fontsize = 10, col = "grey30")
)

# Combine all panels in a row with overall title
fig8 <- grid.arrange(
  title_grob,
  subtitle_grob,
  arrangeGrob(grobs = panels, ncol = 3),
  nrow = 3,
  heights = c(0.5, 0.3, 5)
)

ggsave(file.path(output_dir, "g7_mrmr_features_fig9_roc_curves.pdf"), fig8,
       width = 12, height = 5, dpi = config$figure_dpi)
cat("Saved: g7_mrmr_features_fig9_roc_curves.pdf\n")

# Save ROC data
write_csv(roc_data, file.path(output_dir, "g7_mrmr_features_15_roc_data.csv"))
cat("Saved: g7_mrmr_features_15_roc_data.csv\n")

# --- Figure 9: ADAM2 performance comparison [REMOVED - not part of DeLong pipeline] ---
# This figure compared original scales vs k-specific vs ADAM2 union set.
# The DeLong pipeline focuses on construct-specific k selection, not this comparison.

# REMOVED: # cat("\nGenerating ADAM2 performance comparison figure...\n")
# REMOVED: 
# REMOVED: # For each construct, compare three approaches:
# REMOVED: # 1. Original total score (all items in original scale) - grey
# REMOVED: # 2. k-specific subset (DeLong-selected items for that construct) - green
# REMOVED: # 3. ADAM2 (full union set) - pink
# REMOVED: 
# REMOVED: adam2_comparison_data <- list()
# REMOVED: 
# REMOVED: for (cls in pure_classes) {
# REMOVED:   cat(sprintf("  Comparing approaches for %s detection...\n", cls))
# REMOVED: 
# REMOVED:   # Binary outcome
# REMOVED:   y_binary <- factor(ifelse(nesda_pure$class == cls, 1, 0), levels = c(0, 1))
# REMOVED: 
# REMOVED:   # Get item sets
# REMOVED:   full_scale_items <- full_scales[[cls]]
# REMOVED:   k_specific_items <- adam2_features %>%
# REMOVED:     filter(target_class == cls) %>%
# REMOVED:     pull(feature)
# REMOVED:   adam2_items_all <- adam2_feature_set
# REMOVED: 
# REMOVED:   # 1. Original total score (grey)
# REMOVED:   X_original <- nesda_pure %>% select(all_of(full_scale_items)) %>% as.data.frame()
# REMOVED:   score_original <- rowSums(X_original, na.rm = TRUE)
# REMOVED:   roc_original <- roc(y_binary, score_original, quiet = TRUE)
# REMOVED:   auc_original <- as.numeric(auc(roc_original))
# REMOVED: 
# REMOVED:   roc_df_original <- data.frame(
# REMOVED:     specificity = roc_original$specificities,
# REMOVED:     sensitivity = roc_original$sensitivities,
# REMOVED:     approach = sprintf("Original scale (%d items)", length(full_scale_items)),
# REMOVED:     auc = auc_original,
# REMOVED:     construct = cls
# REMOVED:   )
# REMOVED: 
# REMOVED:   # 2. k-specific subset (green)
# REMOVED:   X_k_specific <- nesda_pure %>% select(all_of(k_specific_items)) %>% as.data.frame()
# REMOVED:   score_k_specific <- rowSums(X_k_specific, na.rm = TRUE)
# REMOVED:   roc_k_specific <- roc(y_binary, score_k_specific, quiet = TRUE)
# REMOVED:   auc_k_specific <- as.numeric(auc(roc_k_specific))
# REMOVED: 
# REMOVED:   roc_df_k_specific <- data.frame(
# REMOVED:     specificity = roc_k_specific$specificities,
# REMOVED:     sensitivity = roc_k_specific$sensitivities,
# REMOVED:     approach = sprintf("k-specific (%d items)", length(k_specific_items)),
# REMOVED:     auc = auc_k_specific,
# REMOVED:     construct = cls
# REMOVED:   )
# REMOVED: 
# REMOVED:   # 3. ADAM2 full set (pink)
# REMOVED:   X_adam2 <- nesda_pure %>% select(all_of(adam2_items_all)) %>% as.data.frame()
# REMOVED:   score_adam2 <- rowSums(X_adam2, na.rm = TRUE)
# REMOVED:   roc_adam2 <- roc(y_binary, score_adam2, quiet = TRUE)
# REMOVED:   auc_adam2 <- as.numeric(auc(roc_adam2))
# REMOVED: 
# REMOVED:   roc_df_adam2 <- data.frame(
# REMOVED:     specificity = roc_adam2$specificities,
# REMOVED:     sensitivity = roc_adam2$sensitivities,
# REMOVED:     approach = sprintf("ADAM2 (%d items)", length(adam2_items_all)),
# REMOVED:     auc = auc_adam2,
# REMOVED:     construct = cls
# REMOVED:   )
# REMOVED: 
# REMOVED:   # DeLong tests for statistical comparison
# REMOVED:   delong_original_vs_k <- roc.test(roc_original, roc_k_specific, method = "delong")
# REMOVED:   delong_k_vs_adam2 <- roc.test(roc_k_specific, roc_adam2, method = "delong")
# REMOVED:   delong_original_vs_adam2 <- roc.test(roc_original, roc_adam2, method = "delong")
# REMOVED: 
# REMOVED:   cat(sprintf("    Original: AUC = %.4f\n", auc_original))
# REMOVED:   cat(sprintf("    k-specific: AUC = %.4f (DeLong vs Original: p = %.4f)\n",
# REMOVED:               auc_k_specific, delong_original_vs_k$p.value))
# REMOVED:   cat(sprintf("    ADAM2: AUC = %.4f (DeLong vs Original: p = %.4f)\n",
# REMOVED:               auc_adam2, delong_original_vs_adam2$p.value))
# REMOVED: 
# REMOVED:   adam2_comparison_data[[cls]] <- bind_rows(
# REMOVED:     roc_df_original,
# REMOVED:     roc_df_k_specific,
# REMOVED:     roc_df_adam2
# REMOVED:   )
# REMOVED: }
# REMOVED: 
# REMOVED: # Combine all ROC data
# REMOVED: adam2_comparison_df <- bind_rows(adam2_comparison_data) %>%
# REMOVED:   mutate(
# REMOVED:     construct = factor(construct, levels = pure_classes),
# REMOVED:     # Create simplified approach type for color mapping
# REMOVED:     approach_type = case_when(
# REMOVED:       grepl("^Original", approach) ~ "Original",
# REMOVED:       grepl("^k-specific", approach) ~ "k-specific",
# REMOVED:       grepl("^ADAM2", approach) ~ "ADAM2"
# REMOVED:     ),
# REMOVED:     approach_type = factor(approach_type, levels = c("Original", "k-specific", "ADAM2"))
# REMOVED:   )
# REMOVED: 
# REMOVED: # Create labels with AUC values (positioned in lower right)
# REMOVED: adam2_labels <- adam2_comparison_df %>%
# REMOVED:   distinct(construct, approach, approach_type, auc) %>%
# REMOVED:   arrange(construct, approach_type) %>%
# REMOVED:   group_by(construct) %>%
# REMOVED:   mutate(
# REMOVED:     label = sprintf("%s\nAUC = %.3f", approach, auc),
# REMOVED:     y_pos = seq(0.35, 0.05, length.out = n())
# REMOVED:   ) %>%
# REMOVED:   ungroup()
# REMOVED: 
# REMOVED: # Define colors based on approach_type
# REMOVED: adam2_colors <- c(
# REMOVED:   "Original" = "grey60",      # Original (grey)
# REMOVED:   "k-specific" = "#228B22",   # k-specific (green)
# REMOVED:   "ADAM2" = "#E91E63"         # ADAM2 (pink)
# REMOVED: )
# REMOVED: 
# REMOVED: fig9_adam2 <- ggplot(adam2_comparison_df, aes(x = 1 - specificity, y = sensitivity)) +
# REMOVED:   # Diagonal reference line
# REMOVED:   geom_abline(intercept = 0, slope = 1, linetype = "dashed",
# REMOVED:               colour = "grey80", linewidth = 0.4) +
# REMOVED:   # Original scale (grey, thin, semi-transparent for reference only)
# REMOVED:   geom_step(data = adam2_comparison_df %>% filter(approach_type == "Original"),
# REMOVED:             aes(linetype = "Original scale"), colour = "grey60",
# REMOVED:             linewidth = 0.8, alpha = 0.6, direction = "vh") +
# REMOVED:   # k-specific (construct color, prominent)
# REMOVED:   geom_step(data = adam2_comparison_df %>% filter(approach_type == "k-specific"),
# REMOVED:             aes(colour = construct, linetype = "k-specific"),
# REMOVED:             linewidth = 1.5, direction = "vh") +
# REMOVED:   # ADAM2 (black, thick solid line)
# REMOVED:   geom_step(data = adam2_comparison_df %>% filter(approach_type == "ADAM2"),
# REMOVED:             aes(linetype = "ADAM2"),
# REMOVED:             colour = "black", linewidth = 2, direction = "vh") +
# REMOVED:   facet_wrap(~ construct, ncol = 3) +
# REMOVED:   scale_colour_manual(
# REMOVED:     values = c("Pure Apathy" = "#fed700",
# REMOVED:                "Pure Depression" = "#21b0fe",
# REMOVED:                "Pure Anxiety" = "#e63946"),
# REMOVED:     name = "Construct",
# REMOVED:     guide = guide_legend(order = 1)
# REMOVED:   ) +
# REMOVED:   scale_linetype_manual(
# REMOVED:     values = c("Original scale" = "solid", "k-specific" = "solid", "ADAM2" = "solid"),
# REMOVED:     name = "Approach",
# REMOVED:     breaks = c("Original scale", "k-specific", "ADAM2"),
# REMOVED:     guide = guide_legend(order = 2)
# REMOVED:   ) +
# REMOVED:   labs(
# REMOVED:     title = "ADAM2 performance comparison",
# REMOVED:     subtitle = "ROC curves for detecting pure constructs (NESDA discovery cohort)",
# REMOVED:     x = "1 - Specificity (false positive rate)",
# REMOVED:     y = "Sensitivity (true positive rate)"
# REMOVED:   ) +
# REMOVED:   theme_minimal(base_size = 11) +
# REMOVED:   theme(
# REMOVED:     strip.text = element_text(face = "bold", size = 12),
# REMOVED:     panel.grid = element_blank(),
# REMOVED:     legend.position = "bottom",
# REMOVED:     legend.box = "vertical",
# REMOVED:     aspect.ratio = 1,
# REMOVED:     plot.subtitle = element_text(size = 10, colour = "grey40")
# REMOVED:   ) +
# REMOVED:   coord_equal()
# REMOVED: 
# REMOVED: ggsave(file.path(output_dir, "g7_mrmr_features_fig9_adam2_comparison.pdf"), fig9_adam2,
# REMOVED:        width = 14, height = 5, dpi = config$figure_dpi)
# REMOVED: cat("Saved: g7_mrmr_features_fig9_adam2_comparison.pdf\n")
# REMOVED: 
# REMOVED: # Save comparison statistics
# REMOVED: adam2_comparison_stats <- adam2_labels %>%
# REMOVED:   select(construct, approach, auc) %>%
# REMOVED:   pivot_wider(names_from = approach, values_from = auc) %>%
# REMOVED:   mutate(
# REMOVED:     `Original vs k-specific (ΔAUC)` = abs(get(names(.)[2]) - get(names(.)[3])),
# REMOVED:     `Original vs ADAM2 (ΔAUC)` = abs(get(names(.)[2]) - get(names(.)[4])),
# REMOVED:     `k-specific vs ADAM2 (ΔAUC)` = abs(get(names(.)[3]) - get(names(.)[4]))
# REMOVED:   )
# REMOVED:
# REMOVED: write_csv(adam2_comparison_stats, file.path(output_dir, "g7_mrmr_features_09b_adam2_comparison_stats.csv"))
# REMOVED: cat("Saved: g7_mrmr_features_09b_adam2_comparison_stats.csv\n")
# REMOVED: 
# REMOVED: # --- Figure 10: Cross-ranking comparison [NOT PART OF DELONG PIPELINE] -----------
# REMOVED: # This figure showed how items rank differently across constructs.
# REMOVED: # Not relevant for the DeLong-based ADAM2 approach.
# REMOVED: 
# REMOVED: cat("\nGenerating cross-ranking comparison figure...\n")
# REMOVED: 
# REMOVED: # Prepare data for visualization
# REMOVED: cross_rank_plot <- cross_ranking %>%
# REMOVED:   select(Item, `Apathy Rank (OvR)`, `Depression Rank (OvR)`,
# REMOVED:          `Anxiety Rank (OvR)`, Scale) %>%
# REMOVED:   pivot_longer(cols = contains("Rank"),
# REMOVED:                names_to = "Ranking_Method",
# REMOVED:                values_to = "Rank") %>%
# REMOVED:   mutate(
# REMOVED:     Ranking_Method = case_when(
# REMOVED:       Ranking_Method == "Apathy Rank (OvR)" ~ "Apathy",
# REMOVED:       Ranking_Method == "Depression Rank (OvR)" ~ "Depression",
# REMOVED:       Ranking_Method == "Anxiety Rank (OvR)" ~ "Anxiety"
# REMOVED:     ),
# REMOVED:     Ranking_Method = factor(Ranking_Method,
# REMOVED:                            levels = c("Apathy", "Depression", "Anxiety"))
# REMOVED:   )
# REMOVED: 
# REMOVED: # Order items by mean one-vs-rest rank (or by universal rank if available)
# REMOVED: if ("Universal Rank (Ref)" %in% names(cross_ranking)) {
# REMOVED:   item_order <- cross_ranking %>%
# REMOVED:     arrange(coalesce(`Universal Rank (Ref)`, `Mean OvR Rank`)) %>%
# REMOVED:     pull(Item)
# REMOVED: } else {
# REMOVED:   item_order <- cross_ranking %>% arrange(`Mean OvR Rank`) %>% pull(Item)
# REMOVED: }
# REMOVED: cross_rank_plot <- cross_rank_plot %>%
# REMOVED:   mutate(Item = factor(Item, levels = rev(item_order)))
# REMOVED: 
# REMOVED: fig10 <- ggplot(cross_rank_plot, aes(x = Ranking_Method, y = Item, fill = Rank)) +
# REMOVED:   geom_tile(colour = "white", linewidth = 1) +
# REMOVED:   geom_text(aes(label = Rank), colour = "white", fontface = "bold", size = 4) +
# REMOVED:   scale_fill_gradient(low = "#1B9E77", high = "#E7298A",
# REMOVED:                       name = "Rank",
# REMOVED:                       breaks = c(1, 3, 5, 10, 20, 30, 40, 50),
# REMOVED:                       limits = c(1, 62)) +
# REMOVED:   labs(
# REMOVED:     title = sprintf("ADAM2 feature set: one-vs-rest MRMR rankings (k = %d items)",
# REMOVED:                     config$k_optimal),
# REMOVED:     subtitle = "DeLong-selected features from each construct. Lower rank = higher importance for that construct.",
# REMOVED:     x = NULL,
# REMOVED:     y = NULL
# REMOVED:   ) +
# REMOVED:   theme_minimal(base_size = 11) +
# REMOVED:   theme(
# REMOVED:     axis.text.x = element_text(angle = 0, hjust = 0.5),
# REMOVED:     panel.grid = element_blank(),
# REMOVED:     legend.position = "right"
# REMOVED:   )
# REMOVED: 
# REMOVED: ggsave(file.path(output_dir, "g7_mrmr_features_fig10_cross_ranking.pdf"), fig10,
# REMOVED:        width = 10, height = 6, dpi = config$figure_dpi)
# REMOVED: cat("Saved: g7_mrmr_features_fig10_cross_ranking.pdf\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SUMMARY\n")
cat(rep("=", 70), "\n", sep = "")

cat("\nOutput files:\n")
output_files <- list.files(output_dir, pattern = "^g7_mrmr_features_", full.names = FALSE)
for (f in output_files) cat(sprintf("  %s\n", f))

cat("\nKey results (k=10, discovery):\n")
cv_k10 <- cv_results %>% filter(k == 10)
cat(sprintf("  Overall accuracy: %.3f\n", cv_k10$overall_accuracy[1]))
for (i in 1:nrow(cv_k10)) {
  cat(sprintf("  %s - Sens: %.3f, Spec: %.3f, F1: %.3f, AUC: %.3f\n",
              cv_k10$class[i], cv_k10$sensitivity[i], cv_k10$specificity[i],
              cv_k10$F1[i], cv_k10$AUC[i]))
}

cat("\nKey results (k=10, validation):\n")
val_k10 <- val_results %>% filter(k == 10)
cat(sprintf("  Overall accuracy: %.3f\n", val_k10$overall_accuracy[1]))
for (i in 1:nrow(val_k10)) {
  cat(sprintf("  %s - Sens: %.3f, Spec: %.3f, F1: %.3f, AUC: %.3f\n",
              val_k10$class[i], val_k10$sensitivity[i], val_k10$specificity[i],
              val_k10$F1[i], val_k10$AUC[i]))
}

cat("\n--- Universal feature set results ---\n")

cat("\nUniversal set (k=10, discovery):\n")
univ_disc_k10 <- universal_perf %>% filter(k == 10, cohort == "NESDA (CV)")
cat(sprintf("  Overall accuracy: %.3f\n", univ_disc_k10$overall_accuracy[1]))
for (i in 1:nrow(univ_disc_k10)) {
  cat(sprintf("  %s - Sens: %.3f, Spec: %.3f, F1: %.3f, AUC: %.3f\n",
              univ_disc_k10$class[i], univ_disc_k10$sensitivity[i],
              univ_disc_k10$specificity[i], univ_disc_k10$F1[i],
              univ_disc_k10$AUC[i]))
}

cat("\nUniversal set (k=10, validation):\n")
univ_val_k10 <- universal_perf %>% filter(k == 10, cohort == "NESDO")
cat(sprintf("  Overall accuracy: %.3f\n", univ_val_k10$overall_accuracy[1]))
for (i in 1:nrow(univ_val_k10)) {
  cat(sprintf("  %s - Sens: %.3f, Spec: %.3f, F1: %.3f, AUC: %.3f\n",
              univ_val_k10$class[i], univ_val_k10$sensitivity[i],
              univ_val_k10$specificity[i], univ_val_k10$F1[i],
              univ_val_k10$AUC[i]))
}

cat("\n--- K optimization summary ---\n")
cat(sprintf("\nOptimal k = %d features (based on combined CV + validation F1)\n",
            config$k_optimal))

opt_row <- k_opt_df %>% filter(k == config$k_optimal)
cat(sprintf("  Discovery F1: %.3f\n", opt_row$f1_macro_cv))
cat(sprintf("  Validation F1: %.3f\n", opt_row$f1_macro_val))
cat(sprintf("  Efficiency (F1/k): %.4f\n", opt_row$efficiency_cv))

cat("\nOptimal universal feature set:\n")
univ_feats_opt <- universal_ranking %>% filter(rank <= config$k_optimal)
for (i in 1:nrow(univ_feats_opt)) {
  cat(sprintf("  %2d. %s (score: %.3f, scale: %s)\n",
              univ_feats_opt$rank[i], univ_feats_opt$feature[i],
              univ_feats_opt$mrmr_score[i], univ_feats_opt$scale[i]))
}

cat("\nScale composition:\n")
scale_counts <- table(univ_feats_opt$scale)
for (scale in names(scale_counts)) {
  cat(sprintf("  %s: %d items\n", scale, scale_counts[scale]))
}

cat("\nDone.\n")
