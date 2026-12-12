# ==============================================================================
# g3_psychomotor_stab2.R
# Apathy vs Psychomotor Retardation - Feeling Slowed Down
# ==============================================================================
#
# Purpose: DAP 25-43 Consideration (iii)
# "Apathy may overlap with psychomotor retardation (IDS items 23, 24)"
# Focus: IDS23 "Feeling Slowed Down" (aids21) against apathy/depression factors
#
# Variables in the 6x6 correlation matrix:
#   1. IDS23: Feeling Slowed Down  (aids21)
#   2. F6: SAS Indifference & Inertia (AS09-AS14)
#   3. F8: SAS Cognitive Apathy      (AS01, AS02, AS06)
#   4. F9: SAS Behavioural Apathy  (AS04, AS05, AS07)
#   5. F1: IDS Low Mood            (full F1 MINUS IDS21 to avoid circularity)
#   6. F4: IDS+SAS Fatigue         (AS03, AS08, IDS04, IDS18, IDS28)
#
# Output files:
#   - outputs/g3_psychomotor_01_zero_order_correlations.csv
#   - outputs/g3_psychomotor_02_partial_correlations.csv
#   - outputs/g3_psychomotor_fig1_zero_order_matrix.pdf
#   - outputs/g3_psychomotor_fig2_partial_matrix.pdf
#   - outputs/g3_psychomotor_fig3_slowdown_scatter.pdf
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "ppcor", "patchwork")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

select <- dplyr::select

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

config <- list(figure_dpi = 300)

# Colour palette
scale_colours <- list(
  Apathy = "#228B22",
  IDS    = "#4169E1"
)

# ==============================================================================
# ITEM-TO-VARIABLE MAPPING
# ==============================================================================
#
# Raw variable names in data: aids01..aids28, AAss01..AAss14
# CFA standardized names:     IDS01..IDS28,  AS01..AS14
# Mapping: aids[n] -> IDS[n], AAss[n] -> AS[n]  (1:1 numeric correspondence)
#
# IDS item numbering note:
#   aids21 = IDS21 in CFA = "IDS item 23: Feeling Slowed Down"
#   (IDS-SR items 9 and 12 are combined, shifting the count)

# ==============================================================================
# FACTOR DEFINITIONS (from c2 10-factor oblimin EFA)
# ==============================================================================

# Full F1 items (IDS Low Mood & Anhedonia):
# IDS05, IDS06, IDS07, IDS08, IDS10, IDS13, IDS14, IDS15, IDS16, IDS17,
# IDS19, IDS21, IDS22, IDS25, IDS27
#
# For this analysis, IDS21 (Feeling Slowed Down) is REMOVED from F1
# to avoid circularity - it is the target variable we correlate against.

factor_items <- list(
  F6_Emotional  = paste0("AS", sprintf("%02d", c(9, 10, 11, 12, 13, 14))),
  F8_Cognitive  = paste0("AS", sprintf("%02d", c(1, 2, 6))),
  F9_Behavioural = paste0("AS", sprintf("%02d", c(4, 5, 7))),
  F1_LowMood    = paste0("IDS", sprintf("%02d", c(5, 6, 7, 8, 10, 13, 14, 15, 16, 17, 19, 22, 25, 27))),
  F4_Fatigue    = c(paste0("AS", sprintf("%02d", c(3, 8))),
                    paste0("IDS", sprintf("%02d", c(4, 18, 28))))
)

factor_labels <- c(
  IDS21_SlowDown = "IDS23: Feeling\nSlowed Down",
  F6_Emotional   = "F6: Indifference\n& Inertia",
  F8_Cognitive   = "F8: Cognitive",
  F9_Behavioural = "F9: Behavioural\nApathy",
  F1_LowMood     = "F1: Low Mood\n(excl. IDS23)",
  F4_Fatigue     = "F4: Fatigue"
)

# Short labels for scatter plot titles
factor_labels_short <- c(
  F6_Emotional   = "F6: Indifference & Inertia",
  F8_Cognitive   = "F8: Cognitive Apathy",
  F9_Behavioural = "F9: Behavioural Apathy",
  F1_LowMood     = "F1: Low Mood (excl. IDS23)",
  F4_Fatigue     = "F4: Fatigue"
)

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

clean_var <- function(x) ifelse(x < 0, NA, x)

find_var <- function(df, patterns) {
  for (p in patterns) {
    matches <- grep(p, names(df), ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) return(matches[1])
  }
  return(NULL)
}

sig_stars <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )
}

residualize <- function(x, z_df) {
  df <- cbind(y = x, z_df)
  residuals(lm(y ~ ., data = df))
}

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("APATHY vs PSYCHOMOTOR RETARDATION - FEELING SLOWED DOWN\n")
cat(rep("=", 70), "\n", sep = "")

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
cat("\nBaseline:", nrow(baseline), "participants\n")

# ==============================================================================
# IDENTIFY CONTROL VARIABLES
# ==============================================================================

cat("\n--- Identifying control variables ---\n")

var_gebdat <- find_var(baseline, c("^Gebdat$"))
if (!is.null(var_gebdat)) {
  baseline$age_computed <- as.numeric(
    difftime(as.Date("2008-06-01"), as.Date(baseline[[var_gebdat]]), units = "days")
  ) / 365.25
  cat("  Age: computed from Gebdat (reference: 2008-06-01)\n")
}

var_mmse <- find_var(baseline, c("^ammsescal$", "^Ammsescal$"))
var_edu  <- find_var(baseline, c("^Opleidin$", "^Opleiding$", "^opleiding$", "^opleid"))

cat("  MMSE:", ifelse(!is.null(var_mmse), var_mmse, "NOT FOUND"), "\n")
cat("  Education:", ifelse(!is.null(var_edu), var_edu, "NOT FOUND"), "\n")

# ==============================================================================
# RENAME RAW ITEMS TO STANDARDIZED NAMES
# ==============================================================================

cat("\n--- Standardizing variable names ---\n")

# Apathy items: AAss01..AAss14 -> AS01..AS14
apathy_old <- paste0("AAss", sprintf("%02d", 1:14))
apathy_new <- paste0("AS", sprintf("%02d", 1:14))

# IDS items: aids01..aids28 -> IDS01..IDS28
ids_old <- paste0("aids", sprintf("%02d", 1:28))
ids_new <- paste0("IDS", sprintf("%02d", 1:28))

item_data <- baseline %>%
  select(any_of(c(apathy_old, ids_old))) %>%
  mutate(across(everything(), ~ifelse(. < 0, NA, .)))

# Rename
for (i in seq_along(apathy_old)) {
  if (apathy_old[i] %in% names(item_data))
    names(item_data)[names(item_data) == apathy_old[i]] <- apathy_new[i]
}
for (i in seq_along(ids_old)) {
  if (ids_old[i] %in% names(item_data))
    names(item_data)[names(item_data) == ids_old[i]] <- ids_new[i]
}

cat("  Apathy items found:", sum(apathy_new %in% names(item_data)), "/ 14\n")
cat("  IDS items found:", sum(ids_new %in% names(item_data)), "/ 28\n")

# ==============================================================================
# COMPUTE FACTOR SCORES (mean of items)
# ==============================================================================

cat("\n--- Computing factor scores ---\n")

for (f_name in names(factor_items)) {
  items <- factor_items[[f_name]]
  avail <- items[items %in% names(item_data)]
  if (length(avail) > 0) {
    item_data[[f_name]] <- rowMeans(item_data[, avail, drop = FALSE], na.rm = TRUE)
    cat(sprintf("  %s: %d/%d items, M = %.2f, SD = %.2f\n",
                f_name, length(avail), length(items),
                mean(item_data[[f_name]], na.rm = TRUE),
                sd(item_data[[f_name]], na.rm = TRUE)))
  } else {
    cat(sprintf("  %s: NO ITEMS FOUND\n", f_name))
  }
}

# IDS21 = Feeling Slowed Down (the target psychomotor item)
if ("IDS21" %in% names(item_data)) {
  item_data$IDS21_SlowDown <- item_data$IDS21
  cat(sprintf("  IDS21 (Feeling Slowed Down): M = %.2f, SD = %.2f\n",
              mean(item_data$IDS21_SlowDown, na.rm = TRUE),
              sd(item_data$IDS21_SlowDown, na.rm = TRUE)))
} else {
  stop("IDS21 (Feeling Slowed Down) not found in data!")
}

# ==============================================================================
# BUILD ANALYSIS DATASET
# ==============================================================================

cat("\n--- Building analysis dataset ---\n")

analysis_vars <- c("IDS21_SlowDown", "F6_Emotional", "F8_Cognitive",
                    "F9_Behavioural", "F1_LowMood", "F4_Fatigue")

analysis_data <- item_data %>% select(all_of(analysis_vars))

# Add control variables
control_vars <- c()
if ("age_computed" %in% names(baseline)) {
  analysis_data$age <- baseline$age_computed
  control_vars <- c(control_vars, "age")
}
if (!is.null(var_mmse)) {
  analysis_data$mmse <- clean_var(baseline[[var_mmse]])
  control_vars <- c(control_vars, "mmse")
}
if (!is.null(var_edu)) {
  analysis_data$education <- clean_var(baseline[[var_edu]])
  control_vars <- c(control_vars, "education")
}

cat("  Control variables:", paste(control_vars, collapse = ", "), "\n")

# Complete cases
complete_data <- analysis_data %>% filter(complete.cases(.))
cat(sprintf("  Complete cases: %d / %d (%.1f%%)\n",
            nrow(complete_data), nrow(analysis_data),
            100 * nrow(complete_data) / nrow(analysis_data)))

N <- nrow(complete_data)

# ==============================================================================
# ZERO-ORDER SPEARMAN CORRELATIONS (6x6)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("ZERO-ORDER SPEARMAN CORRELATIONS\n")
cat(rep("=", 70), "\n", sep = "")

n_vars <- length(analysis_vars)
rho_matrix <- matrix(NA, n_vars, n_vars,
                     dimnames = list(analysis_vars, analysis_vars))
p_matrix <- matrix(NA, n_vars, n_vars,
                   dimnames = list(analysis_vars, analysis_vars))

for (i in 1:n_vars) {
  for (j in 1:n_vars) {
    if (i == j) {
      rho_matrix[i, j] <- 1.0
      p_matrix[i, j] <- 0.0
    } else if (j > i) {
      test <- cor.test(complete_data[[analysis_vars[i]]],
                       complete_data[[analysis_vars[j]]],
                       method = "spearman")
      rho_matrix[i, j] <- test$estimate
      rho_matrix[j, i] <- test$estimate
      p_matrix[i, j] <- test$p.value
      p_matrix[j, i] <- test$p.value
    }
  }
}

# FDR correction on unique pairs
upper_idx <- which(upper.tri(p_matrix), arr.ind = TRUE)
p_raw <- p_matrix[upper.tri(p_matrix)]
p_fdr <- p.adjust(p_raw, method = "fdr")
p_fdr_matrix <- p_matrix
for (k in seq_along(p_fdr)) {
  i <- upper_idx[k, 1]
  j <- upper_idx[k, 2]
  p_fdr_matrix[i, j] <- p_fdr[k]
  p_fdr_matrix[j, i] <- p_fdr[k]
}

# Print
cat("\nSpearman rho (FDR-corrected p):\n")
for (i in 1:(n_vars - 1)) {
  for (j in (i + 1):n_vars) {
    cat(sprintf("  %s x %s: rho = %.3f, p_fdr = %.4f %s\n",
                analysis_vars[i], analysis_vars[j],
                rho_matrix[i, j], p_fdr_matrix[i, j],
                sig_stars(p_fdr_matrix[i, j])))
  }
}

# Save zero-order correlations as long-format CSV
zero_order_df <- tibble()
for (i in 1:(n_vars - 1)) {
  for (j in (i + 1):n_vars) {
    zero_order_df <- bind_rows(zero_order_df, tibble(
      Var1 = analysis_vars[i],
      Var2 = analysis_vars[j],
      rho = round(rho_matrix[i, j], 4),
      p_raw = round(p_matrix[i, j], 6),
      p_fdr = round(p_fdr_matrix[i, j], 6),
      sig = sig_stars(p_fdr_matrix[i, j]),
      N = N
    ))
  }
}
write_csv(zero_order_df, file.path(output_dir, "g3_psychomotor_01_zero_order_correlations.csv"))
cat("\nSaved:", file.path(output_dir, "g3_psychomotor_01_zero_order_correlations.csv"), "\n")

# ==============================================================================
# PARTIAL SPEARMAN CORRELATIONS (6x6, controlling for age, education, MMSE)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("PARTIAL SPEARMAN CORRELATIONS\n")
cat("Controlling for:", paste(control_vars, collapse = ", "), "\n")
cat(rep("=", 70), "\n", sep = "")

z_matrix <- as.data.frame(complete_data[, control_vars])

# Compute full partial correlation matrix using ppcor::pcor
pcor_input <- as.data.frame(complete_data[, c(analysis_vars, control_vars)])

pcor_result <- tryCatch({
  ppcor::pcor(pcor_input[, analysis_vars], pcor_input[, control_vars], method = "spearman")
}, error = function(e) {
  cat("  pcor() failed, falling back to pairwise pcor.test().\n")
  NULL
})

# Build partial correlation and p-value matrices
if (!is.null(pcor_result)) {
  partial_rho <- pcor_result$estimate
  partial_p   <- pcor_result$p.value
  rownames(partial_rho) <- colnames(partial_rho) <- analysis_vars
  rownames(partial_p)   <- colnames(partial_p)   <- analysis_vars
} else {
  # Fallback: pairwise pcor.test
  partial_rho <- matrix(NA, n_vars, n_vars,
                        dimnames = list(analysis_vars, analysis_vars))
  partial_p   <- matrix(NA, n_vars, n_vars,
                        dimnames = list(analysis_vars, analysis_vars))
  for (i in 1:n_vars) {
    partial_rho[i, i] <- 1.0
    partial_p[i, i] <- 0.0
    for (j in 1:n_vars) {
      if (j > i) {
        res <- ppcor::pcor.test(
          complete_data[[analysis_vars[i]]],
          complete_data[[analysis_vars[j]]],
          z_matrix, method = "spearman"
        )
        partial_rho[i, j] <- partial_rho[j, i] <- res$estimate
        partial_p[i, j]   <- partial_p[j, i]   <- res$p.value
      }
    }
  }
}

# FDR correction
upper_p_partial <- partial_p[upper.tri(partial_p)]
upper_p_fdr_partial <- p.adjust(upper_p_partial, method = "fdr")
partial_p_fdr <- partial_p
upper_idx2 <- which(upper.tri(partial_p), arr.ind = TRUE)
for (k in seq_along(upper_p_fdr_partial)) {
  i <- upper_idx2[k, 1]
  j <- upper_idx2[k, 2]
  partial_p_fdr[i, j] <- upper_p_fdr_partial[k]
  partial_p_fdr[j, i] <- upper_p_fdr_partial[k]
}

# Print
cat("\nPartial Spearman rho (FDR-corrected p):\n")
for (i in 1:(n_vars - 1)) {
  for (j in (i + 1):n_vars) {
    cat(sprintf("  %s x %s: rho = %.3f, p_fdr = %.4f %s\n",
                analysis_vars[i], analysis_vars[j],
                partial_rho[i, j], partial_p_fdr[i, j],
                sig_stars(partial_p_fdr[i, j])))
  }
}

# Save partial correlations
partial_df <- tibble()
for (i in 1:(n_vars - 1)) {
  for (j in (i + 1):n_vars) {
    # Find matching zero-order
    zo_match <- zero_order_df %>%
      filter(Var1 == analysis_vars[i], Var2 == analysis_vars[j])
    rho_zo <- if (nrow(zo_match) > 0) zo_match$rho else NA

    pr_val <- partial_rho[i, j]
    pp_val <- partial_p[i, j]
    ppf_val <- partial_p_fdr[i, j]

    partial_df <- bind_rows(partial_df, tibble(
      Var1 = analysis_vars[i],
      Var2 = analysis_vars[j],
      partial_rho = round(pr_val, 4),
      p_raw = round(pp_val, 6),
      p_fdr = round(ppf_val, 6),
      sig = sig_stars(ppf_val),
      rho_zero_order = rho_zo,
      rho_change = round(pr_val - rho_zo, 4),
      N = N,
      controls = paste(control_vars, collapse = ", ")
    ))
  }
}
write_csv(partial_df, file.path(output_dir, "g3_psychomotor_02_partial_correlations.csv"))
cat("\nSaved:", file.path(output_dir, "g3_psychomotor_02_partial_correlations.csv"), "\n")

# ==============================================================================
# FIGURE 1: ZERO-ORDER CORRELATION HEATMAP
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("GENERATING FIGURES\n")
cat(rep("=", 70), "\n", sep = "")

# Prepare long-format data for heatmap (lower triangle + diagonal)
heatmap_data <- tibble()
for (i in 1:n_vars) {
  for (j in 1:n_vars) {
    if (j <= i) {
      is_diag <- (i == j)
      stars <- if (is_diag) "" else sig_stars(p_fdr_matrix[i, j])
      label <- if (is_diag) "" else sprintf("%.2f%s", rho_matrix[i, j], stars)
      heatmap_data <- bind_rows(heatmap_data, tibble(
        Var1 = factor(analysis_vars[i], levels = analysis_vars),
        Var2 = factor(analysis_vars[j], levels = analysis_vars),
        rho = if (is_diag) NA_real_ else rho_matrix[i, j],
        label = label,
        is_diagonal = is_diag
      ))
    }
  }
}

# Diagonal cross-hatch: one row per diagonal cell with the factor name
diag_cells <- tibble(var = factor(analysis_vars, levels = analysis_vars))

# Display labels for axis
display_labels <- factor_labels[analysis_vars]

fig1 <- ggplot(heatmap_data, aes(x = Var2, y = Var1)) +
  geom_tile(aes(fill = rho), color = "white", linewidth = 0.5) +
  geom_point(data = diag_cells, aes(x = var, y = var),
             inherit.aes = FALSE, shape = 4, size = 12, stroke = 0.6,
             color = "gray50") +
  geom_text(aes(label = label), size = 3.8, color = "black") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Spearman\nrho", na.value = "gray95") +
  scale_x_discrete(labels = display_labels, position = "bottom") +
  scale_y_discrete(labels = display_labels, limits = rev) +
  labs(
    title = "Zero-order Spearman correlations",
    subtitle = sprintf("N = %d | * p < .05, ** p < .01, *** p < .001 (FDR-corrected)", N)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    legend.position = "right"
  ) +
  coord_fixed()

ggsave(file.path(output_dir, "g3_psychomotor_fig1_zero_order_matrix.pdf"),
       plot = fig1, width = 6, height = 6, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "g3_psychomotor_fig1_zero_order_matrix.png"), "\n")

# ==============================================================================
# FIGURE 2: PARTIAL CORRELATION HEATMAPS (two panels)
# Panel A: 6x6 controlling for age, MMSE, education
# Panel B: 4x4 (IDS23 x F6/F8/F9) also controlling for F1 + F4
# ==============================================================================

# --- Panel A: existing 6x6 partial correlations ---

heatmap_partial <- tibble()
for (i in 1:n_vars) {
  for (j in 1:n_vars) {
    if (j <= i) {
      is_diag <- (i == j)
      stars <- if (is_diag) "" else sig_stars(partial_p_fdr[i, j])
      label <- if (is_diag) "" else sprintf("%.2f%s", partial_rho[i, j], stars)
      heatmap_partial <- bind_rows(heatmap_partial, tibble(
        Var1 = factor(analysis_vars[i], levels = analysis_vars),
        Var2 = factor(analysis_vars[j], levels = analysis_vars),
        rho = if (is_diag) NA_real_ else partial_rho[i, j],
        label = label
      ))
    }
  }
}

fig2a <- ggplot(heatmap_partial, aes(x = Var2, y = Var1)) +
  geom_tile(aes(fill = rho), color = "white", linewidth = 0.5) +
  geom_point(data = diag_cells, aes(x = var, y = var),
             inherit.aes = FALSE, shape = 4, size = 12, stroke = 0.6,
             color = "gray50") +
  geom_text(aes(label = label), size = 3.8, color = "black") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Partial\nrho", na.value = "gray95") +
  scale_x_discrete(labels = display_labels, position = "bottom") +
  scale_y_discrete(labels = display_labels, limits = rev) +
  labs(
    title = "A. Controlling for demographics",
    subtitle = paste(control_vars, collapse = ", ")
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9, color = "gray40"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    legend.position = "none"
  ) +
  coord_fixed()

# --- Panel B: 4x4 additionally controlling for F1 + F4 ---

cat("\n--- Extended partial correlations (also controlling for F1 + F4) ---\n")

apathy_vars_b <- c("IDS21_SlowDown", "F6_Emotional", "F8_Cognitive", "F9_Behavioural")
n_vars_b <- length(apathy_vars_b)

# Control matrix: demographics + F1 + F4
z_matrix_ext <- as.data.frame(
  complete_data[, c(control_vars, "F1_LowMood", "F4_Fatigue")]
)
extended_controls <- c(control_vars, "F1_LowMood", "F4_Fatigue")

partial_rho_b <- matrix(NA, n_vars_b, n_vars_b,
                        dimnames = list(apathy_vars_b, apathy_vars_b))
partial_p_b   <- matrix(NA, n_vars_b, n_vars_b,
                        dimnames = list(apathy_vars_b, apathy_vars_b))

for (i in 1:n_vars_b) {
  partial_rho_b[i, i] <- 1.0
  partial_p_b[i, i] <- 0.0
  for (j in 1:n_vars_b) {
    if (j > i) {
      res <- ppcor::pcor.test(
        complete_data[[apathy_vars_b[i]]],
        complete_data[[apathy_vars_b[j]]],
        z_matrix_ext, method = "spearman"
      )
      partial_rho_b[i, j] <- partial_rho_b[j, i] <- res$estimate
      partial_p_b[i, j]   <- partial_p_b[j, i]   <- res$p.value
    }
  }
}

# FDR correction
upper_p_b <- partial_p_b[upper.tri(partial_p_b)]
upper_p_fdr_b <- p.adjust(upper_p_b, method = "fdr")
partial_p_fdr_b <- partial_p_b
upper_idx_b <- which(upper.tri(partial_p_b), arr.ind = TRUE)
for (k in seq_along(upper_p_fdr_b)) {
  i <- upper_idx_b[k, 1]
  j <- upper_idx_b[k, 2]
  partial_p_fdr_b[i, j] <- upper_p_fdr_b[k]
  partial_p_fdr_b[j, i] <- upper_p_fdr_b[k]
}

cat("\nPartial Spearman rho (also controlling for F1 + F4, FDR-corrected):\n")
for (i in 1:(n_vars_b - 1)) {
  for (j in (i + 1):n_vars_b) {
    cat(sprintf("  %s x %s: rho = %.3f, p_fdr = %.4f %s\n",
                apathy_vars_b[i], apathy_vars_b[j],
                partial_rho_b[i, j], partial_p_fdr_b[i, j],
                sig_stars(partial_p_fdr_b[i, j])))
  }
}

# Save extended partial correlations to CSV
extended_df <- tibble()
for (i in 1:(n_vars_b - 1)) {
  for (j in (i + 1):n_vars_b) {
    # Find matching basic partial rho
    i_full <- which(analysis_vars == apathy_vars_b[i])
    j_full <- which(analysis_vars == apathy_vars_b[j])
    rho_basic <- partial_rho[i_full, j_full]

    pr_val <- partial_rho_b[i, j]
    ppf_val <- partial_p_fdr_b[i, j]

    extended_df <- bind_rows(extended_df, tibble(
      Var1 = apathy_vars_b[i],
      Var2 = apathy_vars_b[j],
      partial_rho_demographics = round(rho_basic, 4),
      partial_rho_plus_F1_F4 = round(pr_val, 4),
      rho_change = round(pr_val - rho_basic, 4),
      p_fdr = round(ppf_val, 6),
      sig = sig_stars(ppf_val),
      N = N,
      controls = paste(extended_controls, collapse = ", ")
    ))
  }
}
write_csv(extended_df, file.path(output_dir, "g3_psychomotor_03_extended_partial_correlations.csv"))
cat("\nSaved:", file.path(output_dir, "g3_psychomotor_03_extended_partial_correlations.csv"), "\n")

# Build heatmap data for panel B
display_labels_b <- factor_labels[apathy_vars_b]
diag_cells_b <- tibble(var = factor(apathy_vars_b, levels = apathy_vars_b))

heatmap_ext <- tibble()
for (i in 1:n_vars_b) {
  for (j in 1:n_vars_b) {
    if (j <= i) {
      is_diag <- (i == j)
      stars <- if (is_diag) "" else sig_stars(partial_p_fdr_b[i, j])
      label <- if (is_diag) "" else sprintf("%.2f%s", partial_rho_b[i, j], stars)
      heatmap_ext <- bind_rows(heatmap_ext, tibble(
        Var1 = factor(apathy_vars_b[i], levels = apathy_vars_b),
        Var2 = factor(apathy_vars_b[j], levels = apathy_vars_b),
        rho = if (is_diag) NA_real_ else partial_rho_b[i, j],
        label = label
      ))
    }
  }
}

fig2b <- ggplot(heatmap_ext, aes(x = Var2, y = Var1)) +
  geom_tile(aes(fill = rho), color = "white", linewidth = 0.5) +
  geom_point(data = diag_cells_b, aes(x = var, y = var),
             inherit.aes = FALSE, shape = 4, size = 14, stroke = 0.6,
             color = "gray50") +
  geom_text(aes(label = label), size = 4.2, color = "black") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Partial\nSpearman\nrho", na.value = "gray95") +
  scale_x_discrete(labels = display_labels_b, position = "bottom") +
  scale_y_discrete(labels = display_labels_b, limits = rev) +
  labs(
    title = "B. Also controlling for F1 + F4",
    subtitle = paste(extended_controls, collapse = ", ")
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9, color = "gray40"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    legend.position = "right"
  ) +
  coord_fixed()

# Combine panels
fig2 <- fig2a + fig2b +
  plot_annotation(
    title = "Partial Spearman correlations",
    subtitle = sprintf("N = %d | * p < .05, ** p < .01, *** p < .001 (FDR-corrected)", N),
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "gray40")
    )
  )

ggsave(file.path(output_dir, "g3_psychomotor_fig2_partial_matrix.pdf"),
       plot = fig2, width = 11, height = 6, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "g3_psychomotor_fig2_partial_matrix.png"), "\n")

# ==============================================================================
# FIGURE 3: SCATTER PLOTS - IDS23 (FEELING SLOWED DOWN) vs 5 FACTORS
# ==============================================================================

scatter_factors <- c("F6_Emotional", "F8_Cognitive", "F9_Behavioural",
                     "F1_LowMood", "F4_Fatigue")

plot_list <- list()

for (f_name in scatter_factors) {
  # Residualize both variables on controls
  x_resid <- residualize(complete_data[[f_name]], z_matrix)
  y_resid <- residualize(complete_data[["IDS21_SlowDown"]], z_matrix)

  plot_df <- tibble(factor_resid = x_resid, slowdown_resid = y_resid)

  # Get partial rho for annotation
  i_idx <- which(analysis_vars == "IDS21_SlowDown")
  j_idx <- which(analysis_vars == f_name)
  pr <- partial_rho[i_idx, j_idx]
  pp <- partial_p_fdr[i_idx, j_idx]

  annot_label <- sprintf("Partial rho = %.2f%s\n(p %s)",
                          pr, sig_stars(pp),
                          ifelse(pp < 0.001, "< .001", sprintf("= %.3f", pp)))

  # Colour: green for apathy factors, blue for IDS factors
  plot_color <- if (grepl("^F[689]", f_name)) scale_colours$Apathy else scale_colours$IDS

  p <- ggplot(plot_df, aes(x = factor_resid, y = slowdown_resid)) +
    geom_point(alpha = 0.25, size = 1.2, color = plot_color) +
    geom_smooth(method = "lm", se = TRUE, color = plot_color,
                fill = plot_color, alpha = 0.15, linewidth = 1) +
    annotate("label", x = Inf, y = Inf, label = annot_label,
             hjust = 1.1, vjust = 1.3, size = 3, fill = "white",
             linewidth = 0.3) +
    labs(
      title = factor_labels_short[f_name],
      x = paste0(factor_labels_short[f_name], " (residualized)"),
      y = "IDS23: feeling slowed down\n(residualized)"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 10),
      axis.title = element_text(size = 8),
      plot.background = element_rect(fill = "white", color = NA),
      aspect.ratio = 1
    )

  plot_list[[f_name]] <- p
}

# Layout: 3 apathy factors on top row, 2 depression factors on bottom
# Use patchwork layout
combined_scatter <- (plot_list[["F6_Emotional"]] +
                     plot_list[["F8_Cognitive"]] +
                     plot_list[["F9_Behavioural"]]) /
                    (plot_list[["F1_LowMood"]] +
                     plot_list[["F4_Fatigue"]] +
                     plot_spacer()) +
  plot_annotation(
    title = "IDS23 feeling slowed down vs apathy and depression factors",
    subtitle = sprintf(
      "Partial Spearman correlations controlling for %s | N = %d",
      paste(control_vars, collapse = ", "), N
    ),
    caption = "Both axes residualized on control variables for visualization\nF1 excludes IDS23 (Feeling Slowed Down) to avoid circularity",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "gray40"),
      plot.caption = element_text(size = 8, color = "gray50")
    )
  )

ggsave(file.path(output_dir, "g3_psychomotor_fig3_slowdown_scatter.pdf"),
       plot = combined_scatter, width = 12, height = 8,
       units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "g3_psychomotor_fig3_slowdown_scatter.png"), "\n")
