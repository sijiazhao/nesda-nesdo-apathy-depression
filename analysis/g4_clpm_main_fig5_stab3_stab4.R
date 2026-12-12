# ==============================================================================
# g4_clpm_main_fig5_stab3_stab4.R
# ==============================================================================
#
# Longitudinal analysis using two approaches:
#
# PART A: SEM-Based Models (lavaan)
#   A1: Latent Growth Curve Model (LGCM) - trajectory modeling
#   A2: Cross-Lagged Panel Model (CLPM) - bidirectional effects
#   A3: Parallel Process Model - trajectory correlations
#
# PART B: OLS with Cluster-Robust SEs (estimatr)
#   B1: Growth Model - with time interactions
#   B2: Between vs Within Person - trait vs state effects
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "lavaan", "estimatr", "broom", "patchwork")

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
  time_points = c(0, 2, 6),
  figure_dpi = 300
)

# ==============================================================================
# LOAD AND PREPARE DATA
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("LONGITUDINAL GROWTH ANALYSIS\n")
cat(rep("=", 70), "\n", sep = "")

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
wave_m <- read_csv("../data_cleaned/nesdo/b1_02_wave_M_2year.csv", show_col_types = FALSE)
wave_e <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv", show_col_types = FALSE)

clean_var <- function(x) ifelse(x < 0, NA, x)

# Item definitions
# Anxiety uses BAI fear/worry items (F2) rather than BAI total, because BAI
# somatic items (tremor, dizziness, autonomic) overlap with medical conditions
# common in older adults and would inflate anxiety-apathy associations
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

# -----------------------------------------------------------------------------
# Wide format for SEM (Part A)
# -----------------------------------------------------------------------------

sem_data <- baseline %>%
  transmute(
    pident = pident,
    apathy_t1 = clean_var(aAssscal),
    anxiety_t1 = compute_scale(baseline, bai_fear_items),
    anhedonia_t1 = compute_scale(baseline, ids_anhedonia_items),
    sadness_t1 = compute_scale(baseline, ids_sadness_items),
    mmse = clean_var(ammsescal)
  ) %>%
  inner_join(
    wave_m %>% transmute(
      pident = pident,
      apathy_t2 = clean_var(massscal),
      anxiety_t2 = compute_scale(wave_m, tolower(gsub("^A", "m", bai_fear_items))),
      anhedonia_t2 = compute_scale(wave_m, gsub("^a", "m", ids_anhedonia_items)),
      sadness_t2 = compute_scale(wave_m, gsub("^a", "m", ids_sadness_items))
    ),
    by = "pident"
  ) %>%
  inner_join(
    wave_e %>% transmute(
      pident = pident,
      apathy_t3 = clean_var(eassscal),
      anxiety_t3 = compute_scale(wave_e, tolower(gsub("^A", "e", bai_fear_items))),
      anhedonia_t3 = compute_scale(wave_e, gsub("^a", "e", ids_anhedonia_items)),
      sadness_t3 = compute_scale(wave_e, gsub("^a", "e", ids_sadness_items))
    ),
    by = "pident"
  )

sem_data_z <- sem_data %>% mutate(across(-pident, ~scale(.)[,1]))

cat("\nSEM data (all 3 waves):", nrow(sem_data), "participants\n")

# -----------------------------------------------------------------------------
# Long format for Mixed Models (Part B)
# -----------------------------------------------------------------------------

data_t1 <- baseline %>%
  transmute(
    pident = pident, time = 0,
    apathy = clean_var(aAssscal),
    anxiety = compute_scale(baseline, bai_fear_items),
    anhedonia = compute_scale(baseline, ids_anhedonia_items),
    sadness = compute_scale(baseline, ids_sadness_items),
    mmse = clean_var(ammsescal),
    whodas = clean_var(ast32)
  )

data_t2 <- wave_m %>%
  transmute(
    pident = pident, time = 2,
    apathy = clean_var(massscal),
    anxiety = compute_scale(wave_m, tolower(gsub("^A", "m", bai_fear_items))),
    anhedonia = compute_scale(wave_m, gsub("^a", "m", ids_anhedonia_items)),
    sadness = compute_scale(wave_m, gsub("^a", "m", ids_sadness_items))
  ) %>%
  left_join(data_t1 %>% select(pident, mmse, whodas), by = "pident")

data_t3 <- wave_e %>%
  transmute(
    pident = pident, time = 6,
    apathy = clean_var(eassscal),
    anxiety = compute_scale(wave_e, tolower(gsub("^A", "e", bai_fear_items))),
    anhedonia = compute_scale(wave_e, gsub("^a", "e", ids_anhedonia_items)),
    sadness = compute_scale(wave_e, gsub("^a", "e", ids_sadness_items))
  ) %>%
  left_join(data_t1 %>% select(pident, mmse, whodas), by = "pident")

long_data <- bind_rows(data_t1, data_t2, data_t3) %>%
  arrange(pident, time) %>%
  left_join(data_t1 %>% select(pident, anxiety_bl = anxiety, anhedonia_bl = anhedonia,
                                sadness_bl = sadness, apathy_bl = apathy), by = "pident")

# Filter to those with >= 2 timepoints
valid_persons <- long_data %>% filter(!is.na(apathy)) %>%
  group_by(pident) %>% summarise(n = n()) %>% filter(n >= 2) %>% pull(pident)
long_data <- long_data %>% filter(pident %in% valid_persons)

# Standardize
long_data <- long_data %>%
  mutate(
    anxiety_bl_z = scale(anxiety_bl)[,1],
    anhedonia_bl_z = scale(anhedonia_bl)[,1],
    sadness_bl_z = scale(sadness_bl)[,1],
    mmse_z = scale(mmse)[,1],
    whodas_z = scale(whodas)[,1]
  )

cat("Mixed model data:", length(valid_persons), "participants,", nrow(long_data), "observations\n")

# ##############################################################################
# PART A: SEM-BASED MODELS (lavaan)
# ##############################################################################

cat("\n")
cat(rep("#", 70), "\n", sep = "")
cat("PART A: SEM-BASED MODELS (lavaan)\n")
cat(rep("#", 70), "\n", sep = "")

# ==============================================================================
# A1: LATENT GROWTH CURVE MODEL
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("A1: LATENT GROWTH CURVE MODEL\n")
cat("Question: Do baseline symptoms predict apathy TRAJECTORY?\n")
cat(rep("=", 70), "\n", sep = "")

lgcm_conditional <- '
  # Latent growth factors
  intercept =~ 1*apathy_t1 + 1*apathy_t2 + 1*apathy_t3
  slope =~ 0*apathy_t1 + 2*apathy_t2 + 6*apathy_t3

  # Predictors of growth factors
  intercept ~ anxiety_t1 + anhedonia_t1 + sadness_t1 + mmse
  slope ~ anxiety_t1 + anhedonia_t1 + sadness_t1 + mmse

  # Residual variances
  apathy_t1 ~~ r*apathy_t1
  apathy_t2 ~~ r*apathy_t2
  apathy_t3 ~~ r*apathy_t3
'

fit_lgcm <- sem(lgcm_conditional, data = sem_data_z, missing = "fiml")

cat("\nFit indices:\n")
print(round(fitMeasures(fit_lgcm, c("cfi", "tli", "rmsea", "srmr")), 3))

cat("\nPredictors of Apathy SLOPE (rate of change):\n")
slope_pred <- parameterEstimates(fit_lgcm) %>%
  filter(lhs == "slope" & op == "~") %>%
  mutate(sig = case_when(pvalue < 0.001 ~ "***", pvalue < 0.01 ~ "**",
                         pvalue < 0.05 ~ "*", pvalue < 0.1 ~ ".", TRUE ~ ""))
print(slope_pred %>% select(rhs, est, se, pvalue, sig) %>%
        mutate(across(where(is.numeric), ~round(., 3))))

lgcm_results <- parameterEstimates(fit_lgcm) %>%
  filter(lhs %in% c("intercept", "slope") & op == "~") %>%
  mutate(sig = case_when(pvalue < 0.001 ~ "***", pvalue < 0.01 ~ "**",
                         pvalue < 0.05 ~ "*", TRUE ~ "")) %>%
  select(Factor = lhs, Predictor = rhs, Beta = est, SE = se, p = pvalue, sig)

write_csv(lgcm_results, file.path(output_dir, "g4_clpm_main_01_sem_lgcm_results.csv"))
cat("\nSaved:", file.path(output_dir, "g4_clpm_main_01_sem_lgcm_results.csv"), "\n")

# ==============================================================================
# A2: CROSS-LAGGED PANEL MODEL
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("A2: CROSS-LAGGED PANEL MODEL\n")
cat("Question: Do symptoms predict later apathy, or vice versa?\n")
cat(rep("=", 70), "\n", sep = "")

# CLPM for Anxiety
clpm_anxiety <- '
  apathy_t2 ~ a1*apathy_t1 + c1*anxiety_t1
  apathy_t3 ~ a2*apathy_t2 + c2*anxiety_t2
  anxiety_t2 ~ b1*anxiety_t1 + d1*apathy_t1
  anxiety_t3 ~ b2*anxiety_t2 + d2*apathy_t2
  apathy_t1 ~~ anxiety_t1
  apathy_t2 ~~ anxiety_t2
  apathy_t3 ~~ anxiety_t3
'
fit_clpm_anx <- sem(clpm_anxiety, data = sem_data_z, missing = "fiml")

# CLPM for Anhedonia
clpm_anhedonia <- '
  apathy_t2 ~ a1*apathy_t1 + c1*anhedonia_t1
  apathy_t3 ~ a2*apathy_t2 + c2*anhedonia_t2
  anhedonia_t2 ~ b1*anhedonia_t1 + d1*apathy_t1
  anhedonia_t3 ~ b2*anhedonia_t2 + d2*apathy_t2
  apathy_t1 ~~ anhedonia_t1
  apathy_t2 ~~ anhedonia_t2
  apathy_t3 ~~ anhedonia_t3
'
fit_clpm_anhed <- sem(clpm_anhedonia, data = sem_data_z, missing = "fiml")

# CLPM for Low mood
clpm_sadness <- '
  apathy_t2 ~ a1*apathy_t1 + c1*sadness_t1
  apathy_t3 ~ a2*apathy_t2 + c2*sadness_t2
  sadness_t2 ~ b1*sadness_t1 + d1*apathy_t1
  sadness_t3 ~ b2*sadness_t2 + d2*apathy_t2
  apathy_t1 ~~ sadness_t1
  apathy_t2 ~~ sadness_t2
  apathy_t3 ~~ sadness_t3
'
fit_clpm_sad <- sem(clpm_sadness, data = sem_data_z, missing = "fiml")

extract_clpm <- function(fit, model_name) {
  parameterEstimates(fit) %>%
    filter(op == "~" & label %in% c("c1", "c2", "d1", "d2")) %>%
    mutate(
      Model = model_name,
      sig = case_when(pvalue < 0.001 ~ "***", pvalue < 0.01 ~ "**",
                      pvalue < 0.05 ~ "*", TRUE ~ ""),
      Direction = ifelse(label %in% c("c1", "c2"), "Symptom→Apathy", "Apathy→Symptom"),
      Period = ifelse(label %in% c("c1", "d1"), "Baseline → 2yr", "2yr → 6yr")
    ) %>%
    select(Model, Direction, Period, Beta = est, SE = se, p = pvalue, sig)
}

clpm_results <- bind_rows(
  extract_clpm(fit_clpm_anhed, "Anhedonia"),
  extract_clpm(fit_clpm_sad, "Low mood"),
  extract_clpm(fit_clpm_anx, "Anxiety")
)

cat("\nCross-Lagged Results:\n")
print(clpm_results %>% mutate(across(where(is.numeric), ~round(., 3))))

write_csv(clpm_results, file.path(output_dir, "g4_clpm_main_02_sem_clpm_results.csv"))
cat("\nSaved:", file.path(output_dir, "g4_clpm_main_02_sem_clpm_results.csv"), "\n")

# ##############################################################################
# PART B: OLS WITH CLUSTER-ROBUST SEs (estimatr)
# ##############################################################################

cat("\n")
cat(rep("#", 70), "\n", sep = "")
cat("PART B: OLS WITH CLUSTER-ROBUST SEs (estimatr)\n")
cat(rep("#", 70), "\n", sep = "")

# ==============================================================================
# B1: CONDITIONAL GROWTH MODEL
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("B1: CONDITIONAL GROWTH MODEL\n")
cat("Question: Do baseline symptoms predict WHO gets worse over time?\n")
cat(rep("=", 70), "\n", sep = "")

m_growth <- lm_robust(apathy ~ time + anxiety_bl_z + anhedonia_bl_z + sadness_bl_z + mmse_z + whodas_z +
                        time:anxiety_bl_z + time:anhedonia_bl_z + time:sadness_bl_z,
                      data = long_data, clusters = pident, se_type = "CR2")

growth_coefs <- tidy(m_growth) %>%
  mutate(sig = case_when(p.value < 0.001 ~ "***", p.value < 0.01 ~ "**",
                         p.value < 0.05 ~ "*", p.value < 0.1 ~ ".", TRUE ~ ""))

cat("\nSlope predictors (time interactions):\n")
print(growth_coefs %>% filter(grepl("time:", term)) %>%
        select(term, estimate, std.error, p.value, sig) %>%
        mutate(across(where(is.numeric), ~round(., 4))))

write_csv(growth_coefs, file.path(output_dir, "g4_clpm_main_03_mixed_growth_results.csv"))
cat("\nSaved:", file.path(output_dir, "g4_clpm_main_03_mixed_growth_results.csv"), "\n")

# ==============================================================================
# B2: BETWEEN vs WITHIN PERSON EFFECTS
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("B2: BETWEEN vs WITHIN PERSON EFFECTS\n")
cat("Question: Are effects trait-like or state-like?\n")
cat(rep("=", 70), "\n", sep = "")

long_data <- long_data %>%
  group_by(pident) %>%
  mutate(
    anxiety_pm = mean(anxiety, na.rm = TRUE),
    anhedonia_pm = mean(anhedonia, na.rm = TRUE),
    sadness_pm = mean(sadness, na.rm = TRUE),
    anxiety_dev = anxiety - anxiety_pm,
    anhedonia_dev = anhedonia - anhedonia_pm,
    sadness_dev = sadness - sadness_pm
  ) %>%
  ungroup() %>%
  mutate(
    anxiety_pm_z = scale(anxiety_pm)[,1],
    anhedonia_pm_z = scale(anhedonia_pm)[,1],
    sadness_pm_z = scale(sadness_pm)[,1]
  )

m_bw <- lm_robust(apathy ~ time +
                    anxiety_pm_z + anhedonia_pm_z + sadness_pm_z +
                    anxiety_dev + anhedonia_dev + sadness_dev +
                    mmse_z + whodas_z,
                  data = long_data, clusters = pident, se_type = "CR2")

bw_coefs <- tidy(m_bw) %>%
  mutate(
    sig = case_when(p.value < 0.001 ~ "***", p.value < 0.01 ~ "**",
                    p.value < 0.05 ~ "*", TRUE ~ ""),
    Effect_Type = case_when(
      grepl("_pm_", term) ~ "Between-Person",
      grepl("_dev", term) ~ "Within-Person",
      TRUE ~ "Control"
    )
  )

cat("\nBetween vs Within Person Effects:\n")
print(bw_coefs %>% filter(grepl("anxiety|anhedonia|sadness", term)) %>%
        select(term, Effect_Type, estimate, p.value, sig) %>%
        mutate(across(where(is.numeric), ~round(., 4))))

write_csv(bw_coefs, file.path(output_dir, "g4_clpm_main_04_mixed_between_within_results.csv"))
cat("\nSaved:", file.path(output_dir, "g4_clpm_main_04_mixed_between_within_results.csv"), "\n")

# ==============================================================================
# FIGURES
# ==============================================================================

cat("\n=== Generating Figures ===\n")

# Figure 1: Individual trajectories
set.seed(42)
sample_ids <- sample(unique(long_data$pident), min(50, length(unique(long_data$pident))))

mean_traj <- long_data %>%
  group_by(time) %>%
  summarise(mean_apathy = mean(apathy, na.rm = TRUE),
            se = sd(apathy, na.rm = TRUE) / sqrt(sum(!is.na(apathy))), .groups = "drop")

fig1 <- ggplot() +
  geom_line(data = long_data %>% filter(pident %in% sample_ids),
            aes(x = time, y = apathy, group = pident), alpha = 0.3, color = "gray50") +
  geom_ribbon(data = mean_traj, aes(x = time, ymin = mean_apathy - 1.96*se,
                                     ymax = mean_apathy + 1.96*se), alpha = 0.3, fill = "#228B22") +
  geom_line(data = mean_traj, aes(x = time, y = mean_apathy), linewidth = 2, color = "#228B22") +
  geom_point(data = mean_traj, aes(x = time, y = mean_apathy), size = 4, color = "#228B22") +
  geom_hline(yintercept = 14, linetype = "dashed", color = "red") +
  scale_x_continuous(breaks = c(0, 2, 6), labels = c("Baseline", "2-Year", "6-Year")) +
  labs(title = "Individual apathy trajectories over 6 years",
       subtitle = sprintf("N = %d (50 random shown)", length(unique(long_data$pident))),
       x = "Time (years)", y = "Apathy score") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        plot.background = element_rect(fill = "white", color = NA))

ggsave(file.path(output_dir, "g4_clpm_main_fig1_trajectories.pdf"), fig1,
       width = 9, height = 6, dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "g4_clpm_main_fig1_trajectories.png"), "\n")

# Figure 2: CLPM results
clpm_plot_data <- clpm_results %>%
  mutate(Model = factor(Model, levels = c("Anhedonia", "Low mood", "Anxiety")),
         Direction = factor(Direction, levels = c("Symptom→Apathy", "Apathy→Symptom")),
         Period = factor(Period, levels = c("Baseline → 2yr", "2yr → 6yr")))

fig2 <- clpm_plot_data %>%
  ggplot(aes(x = Period, y = Beta, fill = Direction)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = ifelse(sig == "", "n.s.", sig), y = Beta + 0.012),
            position = position_dodge(width = 0.8), size = 3.5, vjust = 0) +
  facet_wrap(~Model) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(values = c("Symptom→Apathy" = "#DC143C", "Apathy→Symptom" = "#4169E1"),
                    breaks = c("Symptom→Apathy", "Apathy→Symptom")) +
  labs(title = "Does apathy follow from symptoms, or do symptoms follow from apathy?",
       x = NULL, y = "Standardised \u03b2", fill = NULL) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 13),
    axis.text = element_text(size = 11, colour = "black"),
    axis.title.y = element_text(size = 12),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    panel.border = element_blank(),
    strip.background = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(5, 10, 5, 5)
  )

ggsave(file.path(output_dir, "g4_clpm_main_fig2_crosslagged.pdf"), fig2,
       width = 8, height = 3.5, dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "g4_clpm_main_fig2_crosslagged.png"), "\n")

# Figure 3: Between vs Within effects
fig3_data <- bw_coefs %>%
  filter(grepl("anxiety|anhedonia|sadness", term)) %>%
  mutate(Symptom = factor(case_when(
    grepl("anhedonia", term) ~ "Anhedonia",
    grepl("sadness", term) ~ "Low mood",
    grepl("anxiety", term) ~ "Anxiety"
  ), levels = c("Anhedonia", "Low mood", "Anxiety")))

fig3_data <- fig3_data %>%
  mutate(Effect_Type = factor(Effect_Type, levels = c("Between-Person", "Within-Person")),
         sig_label = ifelse(sig == "", "n.s.", sig))

fig3_data <- fig3_data %>%
  mutate(ci_hi = estimate + 1.96*std.error)

# Compute dodged x positions manually so labels sit above each bar's own CI
dodge_width <- 0.7
fig3_data <- fig3_data %>%
  mutate(x_num = as.numeric(Symptom),
         x_dodge = x_num + ifelse(Effect_Type == "Between-Person",
                                   -dodge_width/4, dodge_width/4),
         label_y = ci_hi + 0.18)

fig3 <- ggplot(fig3_data, aes(x = Symptom, y = estimate, fill = Effect_Type)) +
  geom_bar(stat = "identity", position = position_dodge(width = dodge_width), width = 0.45) +
  geom_errorbar(aes(ymin = estimate - 1.96*std.error, ymax = ci_hi),
                position = position_dodge(width = dodge_width), width = 0.12) +
  geom_text(aes(x = x_dodge, y = label_y, label = sig_label,
                fontface = ifelse(sig_label == "n.s.", "plain", "bold")),
            size = 3.5, vjust = 0) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = c("Between-Person" = "#DC143C", "Within-Person" = "#4169E1"),
                    labels = c("Between-person (stable trait)", "Within-person (state fluctuation)")) +
  labs(title = "Is apathy linked to who you are, or to how you feel right now?",
       subtitle = "Decomposing symptom effects into stable traits vs temporal fluctuations",
       x = NULL, y = "Effect on apathy", fill = NULL) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, colour = "grey30"),
    axis.text = element_text(size = 11, colour = "black"),
    axis.title.y = element_text(size = 12),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    strip.background = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(5, 10, 5, 5)
  )

ggsave(file.path(output_dir, "g4_clpm_main_fig3_between_within.pdf"), fig3,
       width = 6, height = 3.5, dpi = config$figure_dpi)
cat(sprintf("  Figure size: %.1f x %.1f inches\n", 5.5, 4.5))
cat("Saved:", file.path(output_dir, "g4_clpm_main_fig3_between_within.png"), "\n")
