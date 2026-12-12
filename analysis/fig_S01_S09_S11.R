# ==============================================================================
# fig_S01_S09_S11.R
# Supplementary Figures S1, S9 and S11 (new supplement numbering)
# ==============================================================================
#
# Redraws three supplementary figures in the shared figure style (bold
# lowercase panel letters only, no titles, sentence case, British English,
# official IDS-SR item numbers, construct names as in the revised manuscript):
#
#   S1  (was S7): IDS-SR item 19 (general interest) vs item 21 (capacity for
#       pleasure): zero-order (a) and partial (b) Spearman correlations with
#       apathy measures, pooled NESDO baseline + NESDA Wave E.
#       Data: outputs/g8_anhedonia_ids19_vs_ids21_01_ids19_vs_ids21.csv
#   S9  (was S5): cross-cohort prediction of apathy from depression and anxiety
#       items (a k-sweep, b ROC, c predicted vs observed, d calibration).
#       Recomputed exactly as g7_cross_cohort_prediction_sfig5.R (same data,
#       seed and model sequence); k-sweep from
#       outputs/extra/extra_prediction_03_mrmr_k_sweep.csv.
#   S11: four-variable CLPM (N = 292, robust ML), all cross-lagged
#       paths, baseline -> 2 years (a) and 2 -> 6 years (b).
#       Data: outputs/g4_clpm_4variable_01_full_clpm_cross_lagged.csv
#
# Outputs: outputs/figures/
#   FigS01_item19_vs_item21.pdf / FigS01_item19_vs_item21_data.csv
#   FigS09_cross_cohort_prediction.pdf / FigS09_cross_cohort_prediction_*.csv
#   FigS11_four_variable_clpm.pdf / FigS11_four_variable_clpm_data.csv
#   display_item_map.csv (rows for S1, S9, S11)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(pROC)
  library(patchwork)
})

OUT_DIR <- "outputs/figures"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Palette (as fig_S07.R)
COL_ANXIETY    <- "#E07A5F"
COL_APATHY     <- "#F2C14E"
COL_DEPRESSION <- "#5B8FC9"
COL_ANHEDONIA  <- "#C8557F"
COL_GREY       <- "grey60"
COL_NEGATIVE   <- "#4575b4"   # heatmap fills as the Figure 2 loadings: blue negative -> white -> red positive
COL_POSITIVE   <- "#d73027"
COL_SERIES_1   <- "#264653"   # two-series contrasts
COL_SERIES_2   <- "#E09F3E"

# Cell-number colour on a diverging heatmap: rebuilds the cell fill exactly as
# scale_fill_gradient2() does (Lab interpolation, values clamped to the limits)
# and returns white text where it contrasts better with the fill than black.
heat_text_colour <- function(v, limits, low = "#4575b4", high = "#d73027") {
  pal <- scales::div_gradient_pal(low, "white", high, "Lab")
  x <- scales::rescale_mid(pmin(pmax(v, limits[1]), limits[2]), to = c(0, 1), from = limits, mid = 0)
  rgb <- grDevices::col2rgb(pal(x)) / 255
  lin <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  lum <- 0.2126 * lin[1, ] + 0.7152 * lin[2, ] + 0.0722 * lin[3, ]
  ifelse(!is.na(lum) & (1.05 / (lum + 0.05)) > ((lum + 0.05) / 0.05), "white", "black")
}

read_required <- function(path) {
  if (!file.exists(path)) stop("required file not found: ", path, call. = FALSE)
  read_csv(path, show_col_types = FALSE)
}

theme_paper <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text = element_text(colour = "black", size = base_size - 1),
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.title = element_blank(),
      plot.tag = element_text(face = "bold", size = base_size + 3),
      plot.tag.position = c(0, 1)
    )
}

# ==============================================================================
# S1: item 19 vs item 21
# ==============================================================================

MEASURE_LABELS <- c(
  "SAS total" = "SAS total",
  "F6 Indifference & inertia" = "Indifference & inertia (F6)",
  "F8 Cognitive apathy" = "Cognitive apathy (F8)",
  "F9 Behavioural apathy" = "Behavioural apathy (F9)",
  "Pedersen: Cognitive" = "Pedersen: cognitive",
  "Pedersen: Behavioural" = "Pedersen: behavioural",
  "Pedersen: Indifference" = "Pedersen: indifference",
  "Pedersen: Motivation" = "Pedersen: motivation",
  "Pedersen: Insight" = "Pedersen: insight"
)
ITEM_LABELS <- c("Item 19 (general interest)", "Item 21 (capacity for pleasure)")

s1_raw <- read_required("outputs/g8_anhedonia_ids19_vs_ids21_01_ids19_vs_ids21.csv") %>%
  filter(cohort == "Pooled")
missing_measures <- setdiff(names(MEASURE_LABELS), s1_raw$apathy_metric)
if (length(missing_measures)) stop("S1: measures missing from data: ", paste(missing_measures, collapse = ", "))

s1 <- s1_raw %>%
  transmute(measure = factor(MEASURE_LABELS[apathy_metric], levels = rev(MEASURE_LABELS)),
            n, steiger_z, steiger_fdr,
            zero_19 = r_apathy_IDS19, zero_21 = r_apathy_IDS21,
            partial_19 = partial_IDS19_given_IDS21, partial_21 = partial_IDS21_given_IDS19) %>%
  pivot_longer(c(zero_19, zero_21, partial_19, partial_21), names_to = "key", values_to = "rho") %>%
  mutate(type = if_else(startsWith(key, "zero"), "zero", "partial"),
         item = factor(if_else(endsWith(key, "19"), ITEM_LABELS[1], ITEM_LABELS[2]), levels = ITEM_LABELS),
         # Steiger test of item 19 vs item 21 (zero-order); mark the stronger item
         stronger = case_when(steiger_fdr < 0.05 & steiger_z > 0 & endsWith(key, "19") ~ "*",
                              steiger_fdr < 0.05 & steiger_z < 0 & endsWith(key, "21") ~ "*",
                              TRUE ~ ""),
         label = sprintf("%.2f%s", rho, if_else(type == "zero", stronger, "")),
         face = if_else(type == "zero" & stronger == "*", "bold", "plain"))   # bold = significantly stronger item

write_csv(s1, file.path(OUT_DIR, "FigS01_item19_vs_item21_data.csv"))

s1_panel <- function(df, tag) {
  ggplot(df, aes(item, measure, fill = rho)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = label, fontface = face, colour = I(heat_text_colour(rho, c(-0.6, 0.6)))), size = 3.5) +
    scale_fill_gradient2(low = COL_NEGATIVE, mid = "white", high = COL_POSITIVE, midpoint = 0,
                         limits = c(-0.6, 0.6), name = "Spearman ρ") +
    scale_x_discrete(labels = function(x) str_wrap(x, 14), position = "bottom", expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, tag = tag) +
    theme_paper(10) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          legend.title = element_text(size = 9), plot.margin = margin(4, 6, 4, 4),
          plot.tag.location = "margin", plot.tag.position = "topleft")   # letter above the tiles
}
s1_a <- s1_panel(filter(s1, type == "zero"), "a")
s1_b <- s1_panel(filter(s1, type == "partial"), "b") +
  theme(axis.text.y = element_blank(), plot.margin = margin(4, 6, 4, 18))
fig_s1 <- (s1_a | s1_b) + plot_layout(guides = "collect")
ggsave(file.path(OUT_DIR, "FigS01_item19_vs_item21.pdf"), fig_s1, width = 6.2, height = 3.9, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS01_item19_vs_item21.png"), fig_s1, width = 6.2, height = 3.9, dpi = 300, bg = "white")

# ==============================================================================
# S9: cross-cohort prediction (recomputed as in g7_cross_cohort_prediction_sfig5.R)
# ==============================================================================

clean_var <- function(x) ifelse(is.numeric(x) & x < 0, NA_real_, as.numeric(x))
SEED <- 42
SAS_CUTOFF <- 14
OPTIMAL_K <- 5

nesdo_bl <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv")
nesda_e  <- read_required("../data_cleaned/nesda/b1_05_wave_E_6year.csv")

ids_nums <- c(1:8, 10:28)
ids_dst <- paste0("IDS", sprintf("%02d", ids_nums))
bai_dst <- paste0("BAI", sprintf("%02d", 1:21))
common_features <- c(ids_dst, bai_dst)

prepare_cohort <- function(df, ids_src, bai_src, sas_col) {
  out <- df %>% select(pident, all_of(ids_src), all_of(bai_src), all_of(sas_col))
  names(out)[match(ids_src, names(out))] <- ids_dst
  names(out)[match(bai_src, names(out))] <- bai_dst
  out %>%
    mutate(across(all_of(common_features), clean_var),
           sas_total = clean_var(.data[[sas_col]]),
           clinical_apathy = as.integer(sas_total >= SAS_CUTOFF)) %>%
    select(all_of(c(common_features, "sas_total", "clinical_apathy"))) %>%
    drop_na()
}

train_data <- prepare_cohort(nesdo_bl, paste0("aids", sprintf("%02d", ids_nums)),
                             paste0("ABai", sprintf("%02d", 1:21)), "aAssscal")
val_data <- prepare_cohort(nesda_e, paste0("eids", sprintf("%02d", ids_nums)),
                           paste0("ebai", sprintf("%02d", 1:21)), "eassscal")

rankings <- read_required("outputs/extra/extra_prediction_02_mrmr_rankings.csv")
top_k <- rankings %>% arrange(Median_Rank) %>% head(OPTIMAL_K) %>% pull(Feature)

set.seed(SEED)
X_train <- as.matrix(train_data[, common_features]); X_val <- as.matrix(val_data[, common_features])
X_train_k <- as.matrix(train_data[, top_k]);          X_val_k <- as.matrix(val_data[, top_k])

cv_full_log <- cv.glmnet(X_train, train_data$clinical_apathy, family = "binomial", alpha = 0.5,
                         nfolds = 10, type.measure = "auc")
pred_full <- predict(cv_full_log, newx = X_val, s = "lambda.min", type = "response")[, 1]
roc_full <- roc(val_data$clinical_apathy, pred_full, quiet = TRUE)
cv_k_log <- cv.glmnet(X_train_k, train_data$clinical_apathy, family = "binomial", alpha = 0.5,
                      nfolds = 10, type.measure = "auc")
pred_k <- predict(cv_k_log, newx = X_val_k, s = "lambda.min", type = "response")[, 1]
roc_k <- roc(val_data$clinical_apathy, pred_k, quiet = TRUE)
cv_full_lin <- cv.glmnet(X_train, train_data$sas_total, family = "gaussian", alpha = 0.5, nfolds = 10)
pred_train_lin <- predict(cv_full_lin, newx = X_train, s = "lambda.min")[, 1]
pred_val_lin   <- predict(cv_full_lin, newx = X_val, s = "lambda.min")[, 1]

r2 <- function(obs, pred) 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
s9_stats <- tibble(
  auc_all = as.numeric(auc(roc_full)), auc_top_k = as.numeric(auc(roc_k)), k = OPTIMAL_K,
  n_features = length(common_features), top_k_features = paste(top_k, collapse = ", "),
  nesdo_n = nrow(train_data), nesdo_r = cor(train_data$sas_total, pred_train_lin),
  nesdo_r2 = r2(train_data$sas_total, pred_train_lin),
  nesda_n = nrow(val_data), nesda_r = cor(val_data$sas_total, pred_val_lin),
  nesda_r2 = r2(val_data$sas_total, pred_val_lin)
)
write_csv(s9_stats, file.path(OUT_DIR, "FigS09_cross_cohort_prediction_stats.csv"))

# Compact square panels with text large enough to read when the page is scaled down
s9_theme <- theme_paper(10) +
  theme(aspect.ratio = 1, legend.text = element_text(size = 8.5), legend.key.size = unit(0.4, "cm"),
        legend.background = element_blank(), plot.margin = margin(4, 8, 4, 4))
COL_TRAIN <- COL_SERIES_1      # NESDO (training)
COL_VALID <- COL_SERIES_2      # NESDA (validation)

k_long <- read_required("outputs/extra/extra_prediction_03_mrmr_k_sweep.csv") %>%
  filter(!is.na(Val_AUC)) %>%
  pivot_longer(c(Val_AUC, Val_R2), names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric, Val_AUC = "AUC (clinical apathy)", Val_R2 = "R² (SAS total)"))
write_csv(k_long, file.path(OUT_DIR, "FigS09_cross_cohort_prediction_k_sweep.csv"))

s9_a <- ggplot(k_long, aes(k, value, colour = metric)) +
  geom_vline(xintercept = OPTIMAL_K, linetype = "dashed", colour = COL_GREY, linewidth = 0.4) +
  geom_line(linewidth = 0.7) + geom_point(size = 1) +
  annotate("text", x = OPTIMAL_K + 1.5, y = 0.03, label = paste0("k = ", OPTIMAL_K), hjust = 0, size = 3.5) +
  scale_colour_manual(values = c("AUC (clinical apathy)" = COL_TRAIN, "R² (SAS total)" = COL_VALID)) +
  scale_y_continuous(limits = c(0, 0.85), breaks = seq(0, 0.8, 0.2)) +
  labs(x = "Number of selected features (k)", y = "External validation", tag = "a") +
  s9_theme + theme(legend.position = c(0.62, 0.5))

roc_df <- bind_rows(
  tibble(fpr = 1 - roc_full$specificities, tpr = roc_full$sensitivities,
         model = sprintf("All %d items (AUC = %.2f)", length(common_features), auc(roc_full))),
  tibble(fpr = 1 - roc_k$specificities, tpr = roc_k$sensitivities,
         model = sprintf("Top %d items (AUC = %.2f)", OPTIMAL_K, auc(roc_k)))
) %>% arrange(model, fpr, tpr) %>% mutate(model = factor(model, levels = unique(model)))
write_csv(roc_df, file.path(OUT_DIR, "FigS09_cross_cohort_prediction_roc.csv"))

s9_b <- ggplot(roc_df, aes(fpr, tpr, colour = model)) +
  geom_abline(linetype = "dashed", colour = COL_GREY, linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = c(COL_TRAIN, COL_VALID)) +
  labs(x = "False positive rate", y = "True positive rate", tag = "b") +
  s9_theme + theme(legend.position = c(0.6, 0.16))

scatter <- tibble(
  observed = c(train_data$sas_total, val_data$sas_total),
  predicted = c(pred_train_lin, pred_val_lin),
  cohort = factor(rep(c("NESDO (training)", "NESDA (validation)"), c(nrow(train_data), nrow(val_data))),
                  levels = c("NESDO (training)", "NESDA (validation)"))
)
write_csv(scatter, file.path(OUT_DIR, "FigS09_cross_cohort_prediction_scatter.csv"))
ann <- with(s9_stats, sprintf("NESDO: r = %.2f, R² = %.2f (n = %d)\nNESDA: r = %.2f, R² = %.2f (n = %s)",
                              nesdo_r, nesdo_r2, nesdo_n, nesda_r, nesda_r2, format(nesda_n, big.mark = ",")))

s9_c <- ggplot(scatter, aes(observed, predicted, colour = cohort)) +
  geom_abline(linetype = "dashed", colour = COL_GREY, linewidth = 0.3) +
  geom_point(alpha = 0.25, size = 0.8, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.7, alpha = 0.15) +
  annotate("text", x = 1, y = 34, label = ann, hjust = 0, vjust = 1, size = 3.2, colour = "grey20", lineheight = 1.1) +
  scale_colour_manual(values = c("NESDO (training)" = COL_TRAIN, "NESDA (validation)" = COL_VALID)) +
  coord_cartesian(xlim = c(0, 35), ylim = c(0, 35)) +
  labs(x = "Observed SAS total", y = "Predicted SAS total", tag = "c") +
  s9_theme + theme(legend.position = c(0.7, 0.14))

cal <- tibble(prob = pred_full, actual = val_data$clinical_apathy) %>%
  mutate(bin = ntile(prob, 10)) %>%
  group_by(bin) %>%
  summarise(mean_predicted = mean(prob), mean_observed = mean(actual), n = n(),
            se = sqrt(mean_observed * (1 - mean_observed) / n), .groups = "drop")
write_csv(cal, file.path(OUT_DIR, "FigS09_cross_cohort_prediction_calibration.csv"))

s9_d <- ggplot(cal, aes(mean_predicted, mean_observed)) +
  geom_abline(linetype = "dashed", colour = COL_GREY, linewidth = 0.3) +
  geom_errorbar(aes(ymin = pmax(0, mean_observed - 1.96 * se), ymax = pmin(1, mean_observed + 1.96 * se)),
                width = 0.02, colour = "grey50", linewidth = 0.4) +
  geom_point(size = 2.5, colour = COL_TRAIN) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted probability", y = "Observed prevalence", tag = "d") +
  s9_theme

fig_s9 <- (s9_a | s9_b) / (s9_c | s9_d)
ggsave(file.path(OUT_DIR, "FigS09_cross_cohort_prediction.pdf"), fig_s9, width = 6.6, height = 6.6, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS09_cross_cohort_prediction.png"), fig_s9, width = 6.6, height = 6.6, dpi = 300, bg = "white")

# ==============================================================================
# S11: four-variable CLPM heatmaps
# ==============================================================================

VAR_LABELS <- c(Apathy = "Apathy", Anhedonia = "Capacity for pleasure", Sadness = "Depressed mood", Anxiety = "Anxiety")
SHORT_LABELS <- c("Apathy" = "Apathy", "Capacity for pleasure" = "Pleasure", "Depressed mood" = "Mood", "Anxiety" = "Anxiety")   # compact axis labels; spelled out in the caption

s11 <- read_required("outputs/g4_clpm_4variable_01_full_clpm_cross_lagged.csv") %>%
  mutate(period = str_replace_all(period, " ", ""))
if (!all(c("T1->T2", "T2->T3") %in% s11$period)) stop("S11: unexpected period labels")
s11 <- s11 %>%
  mutate(from = factor(VAR_LABELS[from_var], levels = rev(VAR_LABELS)),
         to = factor(VAR_LABELS[to_var], levels = VAR_LABELS),
         interval = if_else(period == "T1->T2", "Baseline → 2 years", "2 → 6 years"),
         sig = fdr < 0.05,
         label = sprintf("%.2f%s", std_beta, if_else(sig, "*", "")))
write_csv(s11, file.path(OUT_DIR, "FigS11_four_variable_clpm_data.csv"))

s11_panel <- function(df, tag) {
  ggplot(df, aes(to, from, fill = std_beta)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = label, fontface = if_else(sig, "bold", "plain"),
                  colour = I(heat_text_colour(std_beta, c(-0.3, 0.3)))), size = 2.8) +
    scale_fill_gradient2(low = COL_NEGATIVE, mid = "white", high = COL_POSITIVE, midpoint = 0,
                         limits = c(-0.3, 0.3), name = "β") +
    scale_x_discrete(labels = SHORT_LABELS, drop = FALSE, position = "top") +
    scale_y_discrete(labels = SHORT_LABELS, drop = FALSE) +
    coord_equal() +
    labs(x = "Later wave", y = "Earlier wave", tag = tag) +
    theme_paper(9) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.title = element_text(size = 9),
          legend.key.height = unit(0.5, "cm"), legend.key.width = unit(0.3, "cm"),
          plot.tag.location = "plot")
}
s11_a <- s11_panel(filter(s11, period == "T1->T2"), "a")
s11_b <- s11_panel(filter(s11, period == "T2->T3"), "b") + theme(axis.text.y = element_blank(), axis.title.y = element_blank())
fig_s11 <- (s11_a | s11_b) + plot_layout(guides = "collect")
ggsave(file.path(OUT_DIR, "FigS11_four_variable_clpm.pdf"), fig_s11, width = 5.6, height = 2.7, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS11_four_variable_clpm.png"), fig_s11, width = 5.6, height = 2.7, dpi = 300, bg = "white")

# ==============================================================================
# Display-item map
# ==============================================================================

map_file <- file.path(OUT_DIR, "display_item_map.csv")
new_rows <- tibble(
  new_item = c("Supplementary Figure S1", "Supplementary Figure S9", "Supplementary Figure S11"),
  file = c("FigS01_item19_vs_item21.pdf", "FigS09_cross_cohort_prediction.pdf", "FigS11_four_variable_clpm.pdf"),
  old_item = c("Supplementary Figure S7", "Supplementary Figure S5", "Supplementary Figure S6"),
  script = "fig_S01_S09_S11.R",
  data_source = c("outputs/g8_anhedonia_ids19_vs_ids21_01_ids19_vs_ids21.csv (pooled)",
                  "recomputed as g7_cross_cohort_prediction_sfig5.R; outputs/extra/extra_prediction_02_mrmr_rankings.csv, _03_mrmr_k_sweep.csv",
                  "outputs/g4_clpm_4variable_01_full_clpm_cross_lagged.csv"),
  notes = c("a zero-order, b partial (controlling for the other item); * = item stronger by Steiger test (FDR < 0.05)",
            sprintf("AUC all %d items = %.2f, top %d = %.2f; NESDO r = %.2f (n = %d); NESDA r = %.2f (n = %d)",
                    s9_stats$n_features, s9_stats$auc_all, OPTIMAL_K, s9_stats$auc_top_k,
                    s9_stats$nesdo_r, s9_stats$nesdo_n, s9_stats$nesda_r, s9_stats$nesda_n),
            "N = 292 with all three waves; robust ML; bold/* = FDR < 0.05")
)
map <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else
  tibble(new_item = character(), file = character(), old_item = character(),
         script = character(), data_source = character(), notes = character())
map <- map %>% filter(!new_item %in% new_rows$new_item) %>% bind_rows(new_rows)
write_csv(map, map_file)

print(s9_stats, width = Inf)
cat("\nS11 key paths:\n")
print(s11 %>% filter((from_var == "Sadness" & to_var == "Anhedonia") | (from_var == "Apathy" & to_var == "Anhedonia")) %>%
        select(from_var, to_var, period, std_beta, fdr))
cat("\nDone:", file.path(OUT_DIR, c("FigS01_item19_vs_item21.pdf", "FigS09_cross_cohort_prediction.pdf",
                                     "FigS11_four_variable_clpm.pdf")), sep = "\n")
