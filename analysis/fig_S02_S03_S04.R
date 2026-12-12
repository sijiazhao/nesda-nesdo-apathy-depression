# ==============================================================================
# fig_S02_S03_S04.R
# Supplementary Figures S2, S4 and S5
# ==============================================================================
#
# Supplementary Figure S2 (was S1; supports Figure 1)
#   a  Running mean SAS total across age by current depression (IDS-SR >= 14),
#      with the SAME data build and grouping as revised Figure 1a
#      (fig_1.R): 5-year sliding window (+/-2.5 years,
#      0.5-year steps, >= 10 per window), band = +/-1 SE; dashed line = SAS
#      cut-off (14). The old S1A used a different grouping (IDS-SR >= 26).
#   b  Odds ratios (95% CI) from the cohort- and sex-adjusted logistic model of
#      clinical apathy (SAS >= 14), read from
#      outputs/g9_05_02_logistic_models.csv (model C1_cohort_sex);
#      same predictors and labels as revised Figure 1b.
#   c, d  NESDO MMSE sensitivity models (linear: unstandardised b; logistic: OR),
#      refitted exactly as model_nesdo_mmse / model_nesdo_log_mmse in
#      g1_clinical_apathy_fig1_tab2_fig3.R (N = 465), the models reported in the text.
#   Open points: 95% CI includes the null.
#
# Supplementary Figure S3 (was S2; briefly S4)
#   Parallel analysis of the 62 items in NESDO baseline (fa.parallel, ML factor
#   extraction, 1,000 simulated datasets, set.seed(42)), as in
#   g2_efa_fig2_sfig2_sfig3_stab1.R. psych's fa.sim is the MEAN simulated
#   eigenvalue (not a 95th percentile), and that is what is plotted.
#
# Supplementary Figure S4 (was S3; briefly S5)
#   Inter-factor correlations (oblimin) of the 10-factor EFA, lower triangle,
#   labelled with the published factor numbers F1-F10. The EFA is refitted
#   (deterministic ML) to obtain Phi with the psych factor names (ML*); these are
#   mapped to F1-F10 with the dominant-factor mapping used for revised Figure 2a
#   (fig_2_S05_S06.R) and compared with the saved
#   outputs/g2_efa_03_efa_factor_correlations.csv (labelled by position).
#
# Style: panel titles are the bold letter only; single-panel figures have no
# title; sentence case; British English; colours from COLOR_SCHEME.md.
#
# Outputs (outputs/figures/):
#   FigS02_figure1_supporting_analyses.pdf (+ _panel_[a-d]_data.csv)
#   FigS03_scree_plot.pdf (+ .csv)
#   FigS04_factor_correlations.pdf (+ .csv)
#   display_item_map.csv (rows for Supplementary Figures S2, S4, S5)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(psych)
  library(GPArotation)
})

OUT <- "outputs/figures"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
out <- function(name) file.path(OUT, name)

COL <- c(Apathy = "#F2C14E", Depression = "#5B8FC9", Anxiety = "#E07A5F")   # shared palette (fig_S07.R)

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
DEP2_COL <- c("No depression" = "grey45", "Depression" = COL[["Depression"]])

clean <- function(x) ifelse(!is.na(x) & x < 0, NA_real_, x)

read_required <- function(path) {
  if (!file.exists(path)) stop("required file not found: ", path)
  read_csv(path, show_col_types = FALSE, guess_max = 5000)
}

base_theme <- theme_classic(base_size = 9) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    plot.title.position = "plot",
    axis.text = element_text(colour = "black"),
    legend.position = "bottom",
    legend.title = element_blank()
  )

TERM_LABELS <- c(
  IDS_sev                            = "Depression severity (IDS-SR)",
  BAI_sev                            = "Anxiety severity (BAI)",
  Age                                = "Age",
  Edu_z                              = "Education",
  Female                             = "Female sex",
  CohortNESDO                        = "Cohort (NESDO vs NESDA)",
  Med_groupSSRI                      = "SSRI",
  `Med_groupNon-SSRI antidepressant` = "Non-SSRI antidepressant",
  Med_groupBenzodiazepine            = "Benzodiazepine",
  MMSE                               = "MMSE"
)

forest_panel <- function(df, xvar, null_value, xlab, letter, log_x = FALSE) {
  p <- ggplot(df, aes(.data[[xvar]], label)) +
    geom_vline(xintercept = null_value, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), orientation = "y", width = 0.25,
                  colour = "grey25", linewidth = 0.5) +
    geom_point(aes(fill = excludes_null), shape = 21, size = 2.2, colour = "grey15") +
    scale_fill_manual(values = c(`TRUE` = "grey15", `FALSE` = "white"), guide = "none") +
    labs(title = letter, x = xlab, y = NULL) +
    base_theme
  if (log_x) p <- p + scale_x_log10()
  p
}

# ==============================================================================
# Supplementary Figure S2
# ==============================================================================

# ---- (a) data build identical to revised Figure 1a ---------------------------
build_pooled_fig1 <- function() {
  nesda_e <- read_required("../data_cleaned/nesda/b1_05_wave_E_6year.csv")
  nesda_a <- read_required("../data_cleaned/nesda/b1_01_wave_A_baseline.csv")
  nesdo_a <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv")
  nesda <- nesda_e %>%
    left_join(nesda_a %>% select(pident, Age), by = "pident") %>%
    transmute(Cohort = "NESDA", Apathy = clean(eassscal), Age = Age + 6, IDS_sev = clean(eidssev))
  nesdo <- nesdo_a %>%
    transmute(Cohort = "NESDO", Apathy = clean(aAssscal),
              Age = as.numeric(difftime(Amat_dat, Gebdat, units = "days")) / 365.25,
              IDS_sev = clean(aidssev)) %>%
    mutate(Age = ifelse(Age < 50 | Age > 100, NA_real_, Age))
  bind_rows(nesda, nesdo) %>% filter(!is.na(Apathy), !is.na(Age))
}

WINDOW_HALF <- 2.5
AGE_STEP <- 0.5
MIN_PER_WINDOW <- 10

running_mean <- function(dat, age_grid) {
  map_dfr(age_grid, function(a) {
    win <- filter(dat, Age >= a - WINDOW_HALF, Age <= a + WINDOW_HALF)
    map_dfr(levels(dat$Depression), function(grp) {
      d <- filter(win, Depression == grp)
      if (nrow(d) < MIN_PER_WINDOW) return(NULL)
      m <- mean(d$Apathy); se <- sd(d$Apathy) / sqrt(nrow(d))
      tibble(Age = a, Group = grp, N = nrow(d), Mean = m, Mean_lo = m - se, Mean_hi = m + se)
    })
  })
}

pooled <- build_pooled_fig1()
stopifnot(nrow(pooled) == 2482)
dep2 <- pooled %>%
  filter(!is.na(IDS_sev)) %>%
  mutate(Depression = factor(ifelse(IDS_sev >= 1, "Depression", "No depression"),
                             levels = c("No depression", "Depression")))
n_group <- count(dep2, Depression) %>% deframe()
stopifnot(n_group[["Depression"]] == 1200, n_group[["No depression"]] == 1274)
age_grid <- seq(ceiling(min(pooled$Age)), floor(max(pooled$Age)), by = AGE_STEP)
s2a <- running_mean(dep2, age_grid)
write_csv(s2a, out("FigS02_panel_a_data.csv"))

group_labels <- c(
  "No depression" = sprintf("No depression (n = %s)", format(n_group[["No depression"]], big.mark = ",")),
  "Depression"    = sprintf("Depression (n = %s)", format(n_group[["Depression"]], big.mark = ","))
)
panel_a <- ggplot(s2a, aes(Age, colour = Group, fill = Group)) +
  geom_hline(yintercept = 14, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_ribbon(aes(ymin = Mean_lo, ymax = Mean_hi), alpha = 0.18, colour = NA) +
  geom_line(aes(y = Mean), linewidth = 0.7) +
  scale_colour_manual(values = DEP2_COL, labels = group_labels, breaks = names(DEP2_COL)) +
  scale_fill_manual(values = DEP2_COL, labels = group_labels, breaks = names(DEP2_COL)) +
  scale_x_continuous(breaks = seq(30, 90, 10)) +
  labs(title = "a", x = "Age (years)", y = "Mean SAS total score") +
  base_theme +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1), legend.key.size = unit(0.35, "cm"),
        legend.background = element_blank())

# ---- (b) cohort- and sex-adjusted logistic model -----------------------------
s2b <- read_required("outputs/g9_05_02_logistic_models.csv") %>%
  filter(model == "C1_cohort_sex", term %in% names(TERM_LABELS))
if (nrow(s2b) != 9) stop("expected 9 terms for model C1_cohort_sex, found ", nrow(s2b))
s2b <- s2b %>%
  transmute(term, label = factor(TERM_LABELS[term], levels = rev(TERM_LABELS)), n,
            or, ci_lo = or_ci_lo, ci_hi = or_ci_hi, p,
            excludes_null = ci_lo > 1 | ci_hi < 1)
write_csv(s2b, out("FigS02_panel_b_data.csv"))
panel_b <- forest_panel(s2b, "or", 1, "Odds ratio (95% CI)", "b", log_x = TRUE)

# ---- (c, d) NESDO MMSE sensitivity: models and sample exactly as in the main-text
# script g1_clinical_apathy_fig1_tab2_fig3.R (model_nesdo_mmse, model_nesdo_log_mmse;
# NESDO regression sample with MMSE, N = 465). The data build below is identical to
# g1 lines 54-178 / 427-441 (as verified in g9_05_cohort_models.R).
build_pooled_g1 <- function() {
  nesda_e <- read_required("../data_cleaned/nesda/b1_05_wave_E_6year.csv")
  nesda_a <- read_required("../data_cleaned/nesda/b1_01_wave_A_baseline.csv")
  nesdo_a <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv")
  nesda <- nesda_e %>%
    left_join(nesda_a %>% select(pident, Age, aeducat), by = "pident") %>%
    transmute(pident, Cohort = "NESDA", Apathy = clean(eassscal), Age = Age + 6,
              IDS_sev = clean(eidssev), BAI_sev = clean(ebaisev),
              AD_use = ifelse(eantidepressant_fr >= 1, 1L, 0L),
              SSRI_use = as.integer(essri), Benzo_use = as.integer(ebenzo),
              Edu_raw = as.numeric(aeducat))
  nesdo <- nesdo_a %>%
    transmute(pident, Cohort = "NESDO", Apathy = clean(aAssscal),
              Age = as.numeric(difftime(Amat_dat, Gebdat, units = "days")) / 365.25,
              IDS_sev = clean(aidssev), BAI_sev = clean(abaisev),
              AD_use = ifelse(antidepressant_fr >= 1, 1L, 0L),
              SSRI_use = as.integer(SSRI), Benzo_use = ifelse(benzo >= 1, 1L, 0L),
              Edu_raw = as.numeric(Opleidin)) %>%
    mutate(Age = ifelse(Age < 50 | Age > 100, NA_real_, Age))
  bind_rows(nesda, nesdo) %>%
    filter(!is.na(Apathy), !is.na(Age)) %>%
    group_by(Cohort) %>%
    mutate(Edu_z = (Edu_raw - mean(Edu_raw, na.rm = TRUE)) / sd(Edu_raw, na.rm = TRUE)) %>%
    ungroup() %>%
    filter(!is.na(IDS_sev), !is.na(AD_use), !is.na(SSRI_use), !is.na(Benzo_use),
           !is.na(BAI_sev), !is.na(Edu_z)) %>%
    mutate(Apathy_clin = as.integer(Apathy >= 14),
           Med_group = case_when(
             Benzo_use >= 1               ~ "Benzodiazepine",
             SSRI_use == 1                ~ "SSRI",
             AD_use == 1 & SSRI_use == 0  ~ "Non-SSRI antidepressant",
             AD_use == 0 & Benzo_use == 0 ~ "No medication"),
           Med_group = factor(Med_group, levels = c("No medication", "SSRI",
                                                    "Non-SSRI antidepressant", "Benzodiazepine")))
}

nesdo_mmse <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv") %>%
  transmute(pident, MMSE = ifelse(ammsescal < 0, NA_real_, ammsescal))
nesdo_reg <- build_pooled_g1() %>%
  filter(Cohort == "NESDO") %>%
  left_join(nesdo_mmse, by = "pident") %>%
  filter(!is.na(MMSE))
cat("NESDO MMSE sensitivity N =", nrow(nesdo_reg), "
")
if (nrow(nesdo_reg) != 465) stop("expected the g1 NESDO MMSE sample (N = 465), got ", nrow(nesdo_reg))

mmse_terms <- c("IDS_sev", "BAI_sev", "Age", "Edu_z", "Med_groupSSRI",
                "Med_groupNon-SSRI antidepressant", "Med_groupBenzodiazepine", "MMSE")
m_lin <- lm(Apathy ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z + MMSE, data = nesdo_reg)
m_log <- glm(Apathy_clin ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z + MMSE,
             data = nesdo_reg, family = binomial)

s2c <- {
  co <- summary(m_lin)$coefficients; ci <- confint(m_lin)
  tibble(term = mmse_terms, n = nobs(m_lin), b = co[mmse_terms, "Estimate"],
         ci_lo = ci[mmse_terms, 1], ci_hi = ci[mmse_terms, 2], p = co[mmse_terms, "Pr(>|t|)"])
} %>% mutate(label = factor(TERM_LABELS[term], levels = rev(TERM_LABELS[mmse_terms])),
             excludes_null = ci_lo > 0 | ci_hi < 0)
s2d <- {
  co <- summary(m_log)$coefficients
  ci <- tryCatch(suppressMessages(confint(m_log)), error = function(e) confint.default(m_log))
  tibble(term = mmse_terms, n = nobs(m_log), or = exp(co[mmse_terms, "Estimate"]),
         ci_lo = exp(ci[mmse_terms, 1]), ci_hi = exp(ci[mmse_terms, 2]), p = co[mmse_terms, "Pr(>|z|)"])
} %>% mutate(label = factor(TERM_LABELS[term], levels = rev(TERM_LABELS[mmse_terms])),
             excludes_null = ci_lo > 1 | ci_hi < 1)
write_csv(s2c, out("FigS02_panel_c_data.csv"))
write_csv(s2d, out("FigS02_panel_d_data.csv"))

# verification against the values reported in the manuscript (MMSE term, N = 465)
mmse_c <- s2c %>% filter(term == "MMSE")
mmse_d <- s2d %>% filter(term == "MMSE")
cat(sprintf("MMSE linear b = %.2f (p = %.3f); logistic OR = %.2f (p = %.3f); N = %d
",
            mmse_c$b, mmse_c$p, mmse_d$or, mmse_d$p, mmse_c$n))
if (abs(round(mmse_c$b, 2) - (-0.08)) > 0.005 || abs(round(mmse_c$p, 3) - 0.530) > 0.002 ||
    abs(round(mmse_d$or, 2) - 1.01) > 0.005 || abs(round(mmse_d$p, 3) - 0.889) > 0.002) {
  stop("panels c-d do not reproduce the manuscript MMSE results (b = -0.08, p = 0.530; OR = 1.01, p = 0.889)")
}

panel_c <- forest_panel(s2c, "b", 0, "Unstandardised b (95% CI)", "c")
panel_d <- forest_panel(s2d, "or", 1, "Odds ratio (95% CI)", "d", log_x = TRUE)

# a (age on the x-axis) spans the full width; the three coefficient panels share the row
# below, so a's y-axis is no longer aligned to (and pushed out by) b's long labels
fig_s2 <- wrap_elements(full = panel_a) / (panel_b | panel_c | panel_d) + plot_layout(heights = c(1, 1.1))
ggsave(out("FigS02_figure1_supporting_analyses.pdf"), fig_s2, width = 8.5, height = 6.6, device = cairo_pdf)
ggsave(out("FigS02_figure1_supporting_analyses.png"), fig_s2, width = 8.5, height = 6.6, dpi = 300, bg = "white")
cat("Saved Supplementary Figure S2\n")

# ==============================================================================
# EFA data (as g2_efa_fig2_sfig2_sfig3_stab1.R)
# ==============================================================================

baseline <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv")
efa_items <- c(paste0("AAss", sprintf("%02d", 1:14)),
               paste0("ABai", sprintf("%02d", 1:21)),
               c(paste0("aids", sprintf("%02d", 1:8)), paste0("aids", 10:28)))
efa_items <- efa_items[efa_items %in% names(baseline)]
stopifnot(length(efa_items) == 62)
efa_data <- baseline %>% select(all_of(efa_items)) %>% mutate(across(everything(), ~ ifelse(. < 0, NA, .)))

# ==============================================================================
# Supplementary Figure S3: parallel analysis
# ==============================================================================

set.seed(42)
pa <- fa.parallel(efa_data, fa = "fa", n.iter = 1000, show.legend = FALSE, plot = FALSE)
stopifnot(pa$nfact == 10)
s4 <- tibble(factor = seq_along(pa$fa.values), observed = pa$fa.values, simulated = pa$fa.sim)
write_csv(s4, out("FigS03_scree_plot.csv"))
s4_long <- s4 %>%
  pivot_longer(c(observed, simulated), names_to = "series", values_to = "eigenvalue") %>%
  mutate(series = factor(series, levels = c("observed", "simulated"),
                         labels = c("Observed eigenvalues", "Simulated eigenvalues (mean of 1,000 datasets)")))
fig_s4 <- ggplot(s4_long, aes(factor, eigenvalue, colour = series, linetype = series)) +
  geom_vline(xintercept = pa$nfact + 0.5, linetype = "dotted", colour = "grey55", linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  geom_point(data = filter(s4_long, series == "Observed eigenvalues"), size = 0.9) +
  scale_colour_manual(values = c("grey15", "grey60")) +
  scale_linetype_manual(values = c("solid", "dashed")) +
  scale_x_continuous(breaks = c(1, seq(10, 60, 10))) +
  labs(x = "Factor number", y = "Eigenvalue") +
  base_theme +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
        legend.justification = c(1, 1), legend.background = element_blank(),
        legend.text = element_text(size = 7), legend.key.width = unit(0.6, "cm"))
ggsave(out("FigS03_scree_plot.pdf"), fig_s4, width = 3.8, height = 2.7, device = cairo_pdf)   # compact
ggsave(out("FigS03_scree_plot.png"), fig_s4, width = 3.8, height = 2.7, dpi = 300, bg = "white")
cat("Saved Supplementary Figure S3 (factors retained:", pa$nfact, ")\n")

# ==============================================================================
# Supplementary Figure S4: inter-factor correlations with published numbering
# ==============================================================================

efa <- fa(efa_data, nfactors = 10, rotate = "oblimin", fm = "ml")
phi <- efa$Phi
psych_names <- colnames(unclass(efa$loadings))
dimnames(phi) <- list(psych_names, psych_names)

loadings_saved <- read_required("outputs/g2_efa_02_efa_loadings.csv")
ml_cols <- paste0("ML", 1:10)
ml_to_f <- loadings_saved %>%
  mutate(argmax = ml_cols[apply(abs(as.matrix(across(all_of(ml_cols)))), 1, which.max)]) %>%
  distinct(argmax, dominant_factor)
if (nrow(ml_to_f) != 10 || anyDuplicated(ml_to_f$argmax) || anyDuplicated(ml_to_f$dominant_factor)) {
  stop("ML -> F mapping is not one-to-one")
}
ML_TO_F <- setNames(paste0("F", ml_to_f$dominant_factor), ml_to_f$argmax)
cat("Factor mapping (ML -> F):", paste(names(ML_TO_F), ML_TO_F, sep = "->", collapse = ", "), "\n")

# refitted loadings must match the saved ones (same solution)
refit_loadings <- unclass(efa$loadings)[efa_items, ml_cols]
saved_loadings <- loadings_saved %>% select(item, all_of(ml_cols)) %>% column_to_rownames("item") %>% as.matrix()
max_diff <- max(abs(refit_loadings - saved_loadings[efa_items, ]))
cat("Max |refit - saved| loading:", round(max_diff, 4), "\n")
if (max_diff > 0.002) stop("refitted EFA does not reproduce the saved loadings")

f_order <- paste0("F", 1:10)
ml_for_f <- setNames(names(ML_TO_F), ML_TO_F)[f_order]
phi_f <- phi[ml_for_f, ml_for_f]
dimnames(phi_f) <- list(f_order, f_order)

saved_phi <- read_required("outputs/g2_efa_03_efa_factor_correlations.csv") %>%
  column_to_rownames("Factor") %>% as.matrix()
diff_saved <- max(abs(round(phi_f, 3) - saved_phi[f_order, f_order]))
cat("Max |corrected Phi - saved (position-labelled) Phi|:", diff_saved, "\n")
old_s3_correct <- diff_saved < 0.002
cat("Old Supplementary Figure S3 labels correct:", old_s3_correct, "\n")

FACTOR_NAMES <- c(
  F1 = "F1 Depressed mood & anhedonia", F2 = "F2 Fear", F3 = "F3 Tremor", F4 = "F4 Fatigue",
  F5 = "F5 Autonomic arousal", F6 = "F6 Indifference & inertia", F7 = "F7 Dizziness",
  F8 = "F8 Cognitive apathy", F9 = "F9 Behavioural apathy", F10 = "F10 Sleep/somatic"
)
s5 <- as_tibble(phi_f, rownames = "row") %>%
  pivot_longer(-row, names_to = "col", values_to = "r") %>%
  mutate(i = match(row, f_order), j = match(col, f_order)) %>%
  filter(i > j) %>%
  mutate(row_label = factor(FACTOR_NAMES[row], levels = rev(FACTOR_NAMES)),
         col_label = factor(FACTOR_NAMES[col], levels = FACTOR_NAMES))
write_csv(s5 %>% select(row, col, r), out("FigS04_factor_correlations.csv"))

fig_s5 <- ggplot(s5, aes(col_label, row_label, fill = r)) +
  geom_tile(colour = "black", linewidth = 0.4) +   # black grid
  geom_text(aes(label = sprintf("%.2f", r), colour = I(heat_text_colour(r, c(-0.5, 0.5)))), size = 3.3) +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027", midpoint = 0,   # negative / positive
                       limits = c(-0.5, 0.5), breaks = seq(-0.5, 0.5, 0.25), oob = scales::squish,
                       name = "r") +   # all factor correlations lie within -0.5 to 0.5
  labs(x = NULL, y = NULL) +
  base_theme +
  theme(axis.text = element_text(size = 10), axis.text.x = element_text(angle = 40, hjust = 1),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", legend.title = element_text(size = 11),
        legend.text = element_text(size = 9.5), legend.key.height = unit(1.1, "cm"))
ggsave(out("FigS04_factor_correlations.pdf"), fig_s5, width = 7, height = 5.6, device = cairo_pdf)
ggsave(out("FigS04_factor_correlations.png"), fig_s5, width = 7, height = 5.6, dpi = 300, bg = "white")
cat("Saved Supplementary Figure S5\n")

# ==============================================================================
# Display-item map
# ==============================================================================

map_file <- out("display_item_map.csv")
new_rows <- tibble(
  new_item = c("Supplementary Figure S2", "Supplementary Figure S3", "Supplementary Figure S4"),
  file = c("FigS02_figure1_supporting_analyses.pdf", "FigS03_scree_plot.pdf", "FigS04_factor_correlations.pdf"),
  old_item = c("Supplementary Figure S1", "Supplementary Figure S2", "Supplementary Figure S3"),
  script = "fig_S02_S03_S04.R",
  data_source = c(
    "pooled data as Fig 1a (a); outputs/g9_05_02_logistic_models.csv C1_cohort_sex (b); NESDO MMSE models refitted as g1_clinical_apathy_fig1_tab2_fig3.R model_nesdo_mmse / model_nesdo_log_mmse, N = 465 (c-d)",
    "fa.parallel on NESDO baseline 62 items (1,000 iterations, seed 42)",
    "EFA refitted (ML, oblimin); Phi mapped ML -> F1-F10 via outputs/g2_efa_02_efa_loadings.csv"),
  notes = c(
    sprintf("a: running mean SAS by IDS-SR >= 14 (n = %d / %d); b: cohort- and sex-adjusted ORs; c-d: NESDO N = %d",
            n_group[["Depression"]], n_group[["No depression"]], nrow(nesdo_reg)),
    "simulated line = mean simulated eigenvalue (psych fa.sim); 10 factors retained",
    sprintf("old S3 labels %s", if (old_s3_correct) "already matched F1-F10" else "were scrambled; corrected"))
)
map <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else
  tibble(new_item = character(), file = character(), old_item = character(),
         script = character(), data_source = character(), notes = character())
map <- map %>% filter(!new_item %in% new_rows$new_item) %>% bind_rows(new_rows)
write_csv(map, map_file)
cat("Display-item map updated\n")
