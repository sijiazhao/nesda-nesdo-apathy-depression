# ==============================================================================
# g3_medication.R
# NESDA + NESDO pooled
# Medication effects on apathy - descriptive + regression models
# ==============================================================================
#
# Purpose: Examine relationships between psychotropic medication use
# (antidepressants, SSRIs, benzodiazepines) and apathy, controlling for
# age, education, depression severity, and anxiety severity.
#
# Depends on:
#   g0_pooled_sample.R -> data/p01_pooled_nesda_nesdo.csv
#   b1 baseline CSVs for education covariates
#
# Outputs:
#   g3_medication_01_medication_descriptives.csv
#   g3_medication_02_regression_results.csv
#   g3_medication_03_interaction_results.csv
#   g3_medication_fig1_apathy_by_depression_and_AD.png  (panels A+B)
#   g3_medication_fig2_apathy_by_benzodiazepine.png
#   g3_medication_fig3_medication_forest_plot.png
#
# ==============================================================================

library(tidyverse)
library(patchwork)
library(car)  # for VIF

dir.create("outputs", showWarnings = FALSE)

# ==============================================================================
# SECTION 1: LOAD DATA AND MERGE COVARIATES
# ==============================================================================

cat("Loading pooled data from c3...\n")

pooled <- read_csv("data/p01_pooled_nesda_nesdo.csv", show_col_types = FALSE)

cat(sprintf("Pooled sample: %d participants\n", nrow(pooled)))
cat(sprintf("  NESDA: %d | NESDO: %d\n",
            sum(pooled$Cohort == "NESDA"), sum(pooled$Cohort == "NESDO")))

# --- Merge education covariates ---------------------------------------------

# NESDA baseline: aeducat (ordinal 1–9)
nesda_base <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv",
                        show_col_types = FALSE) %>%
  select(pident, aeducat, Sexe)

# NESDO baseline: Opleidin (ordinal 1–11), ammsescal (MMSE total)
nesdo_base <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                        show_col_types = FALSE) %>%
  select(pident, Opleidin, ammsescal)

# Merge onto pooled
pooled <- pooled %>%
  left_join(nesda_base, by = "pident") %>%
  left_join(nesdo_base, by = "pident")

# Harmonize education: z-score within each cohort
# (different ordinal scales, but higher = more education in both)
pooled <- pooled %>%
  mutate(
    Edu_raw = case_when(
      Cohort == "NESDA" ~ as.numeric(aeducat),
      Cohort == "NESDO" ~ as.numeric(Opleidin)
    )
  ) %>%
  group_by(Cohort) %>%
  mutate(Edu_z = (Edu_raw - mean(Edu_raw, na.rm = TRUE)) /
                  sd(Edu_raw, na.rm = TRUE)) %>%
  ungroup()

# Clinical apathy binary outcome (SAS >= 14)
pooled <- pooled %>%
  mutate(Apathy_clin = as.integer(Apathy >= 14))

cat(sprintf("Education available: NESDA %d/%d, NESDO %d/%d\n",
            sum(!is.na(pooled$Edu_z) & pooled$Cohort == "NESDA"),
            sum(pooled$Cohort == "NESDA"),
            sum(!is.na(pooled$Edu_z) & pooled$Cohort == "NESDO"),
            sum(pooled$Cohort == "NESDO")))

# ==============================================================================
# SECTION 2: DESCRIPTIVE - MEDICATION PREVALENCE
# ==============================================================================

cat("\n=== Section 2: Medication descriptives ===\n")

# Classify depression x antidepressant groups
pooled_med <- pooled %>%
  filter(!is.na(AD_use), !is.na(SSRI_use), !is.na(IDS_sev)) %>%
  mutate(
    Med_type = case_when(
      AD_use == 0              ~ "No AD",
      SSRI_use == 1            ~ "SSRI",
      AD_use == 1 & SSRI_use == 0 ~ "Non-SSRI AD"
    ),
    Med_type = factor(Med_type, levels = c("No AD", "SSRI", "Non-SSRI AD")),
    Dep_AD = case_when(
      IDS_sev == 0             ~ "No depression",
      AD_use == 0              ~ "Depression, no AD",
      SSRI_use == 1            ~ "Depression, SSRI",
      AD_use == 1 & SSRI_use == 0 ~ "Depression, non-SSRI AD"
    ),
    Dep_AD = factor(Dep_AD,
                    levels = c("No depression", "Depression, no AD",
                               "Depression, SSRI", "Depression, non-SSRI AD")),
    Benzo_group = factor(
      ifelse(Benzo_use >= 1, "Benzodiazepine", "No benzodiazepine"),
      levels = c("No benzodiazepine", "Benzodiazepine")
    )
  )

cat("Depression x antidepressant groups:\n")
print(table(pooled_med$Dep_AD, pooled_med$Cohort, useNA = "ifany"))
cat("\nBenzodiazepine use:\n")
print(table(pooled_med$Benzo_group, pooled_med$Cohort, useNA = "ifany"))

# Descriptives table: prevalence by cohort, age decade, depression status
med_descriptives <- pooled_med %>%
  mutate(Age_decade = paste0(floor(Age / 10) * 10, "s")) %>%
  group_by(Cohort, Age_decade) %>%
  summarise(
    N = n(),
    N_AD = sum(AD_use == 1),
    Pct_AD = round(100 * mean(AD_use == 1), 1),
    N_SSRI = sum(SSRI_use == 1),
    Pct_SSRI = round(100 * mean(SSRI_use == 1), 1),
    N_Benzo = sum(Benzo_use >= 1),
    Pct_Benzo = round(100 * mean(Benzo_use >= 1), 1),
    Mean_Apathy = round(mean(Apathy), 2),
    Mean_Apathy_AD = round(mean(Apathy[AD_use == 1]), 2),
    Mean_Apathy_noAD = round(mean(Apathy[AD_use == 0]), 2),
    .groups = "drop"
  )

write_csv(med_descriptives, "outputs/g3_medication_01_medication_descriptives.csv")
cat("\nSaved: outputs/g3_medication_01_medication_descriptives.csv\n")

# ==============================================================================
# SECTION 3: FIGURES - RUNNING MEAN/PREVALENCE BY MEDICATION STATUS
# ==============================================================================

cat("\n=== Section 3: Medication figures ===\n")

# --- Shared parameters -------------------------------------------------------

window_half <- 2.5
age_grid <- seq(ceiling(min(pooled_med$Age)), floor(max(pooled_med$Age)), by = 0.5)
age_step <- 0.5

shared_x <- scale_x_continuous(breaks = seq(20, 100, 10))
shared_theme <- theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "grey40", size = 10),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  )

# --- Helper functions --------------------------------------------------------

running_prev_by <- function(data, group_var, group_levels) {
  map_dfr(age_grid, function(a) {
    in_window <- data %>%
      filter(Age >= a - window_half, Age <= a + window_half)
    map_dfr(group_levels, function(grp) {
      d <- in_window %>% filter(.data[[group_var]] == grp)
      if (nrow(d) < 10) return(NULL)
      n_apathy <- sum(d$Apathy >= 14)
      p <- n_apathy / nrow(d)
      se <- sqrt(p * (1 - p) / nrow(d))
      tibble(
        Age = a, Group = grp, N = nrow(d), N_Apathy = n_apathy,
        Prevalence = 100 * p, SE = 100 * se,
        Prev_lo = max(0, 100 * (p - se)), Prev_hi = min(100, 100 * (p + se))
      )
    })
  })
}

running_mean_by <- function(data, group_var, group_levels) {
  map_dfr(age_grid, function(a) {
    in_window <- data %>%
      filter(Age >= a - window_half, Age <= a + window_half)
    map_dfr(group_levels, function(grp) {
      d <- in_window %>% filter(.data[[group_var]] == grp)
      if (nrow(d) < 10) return(NULL)
      tibble(
        Age = a, Group = grp, N = nrow(d),
        Mean = mean(d$Apathy), SEM = sd(d$Apathy) / sqrt(nrow(d)),
        Mean_lo = Mean - SEM, Mean_hi = Mean + SEM
      )
    })
  })
}

insert_gaps <- function(data) {
  data <- data %>%
    group_by(Group) %>% arrange(Age) %>%
    mutate(gap = Age - lag(Age, default = first(Age) - age_step) > age_step * 1.5,
           segment = cumsum(gap)) %>%
    ungroup()
  gap_rows <- data %>% filter(gap) %>%
    mutate(Age = Age - age_step * 0.5, across(where(is.numeric) & !c(Age), ~ NA_real_))
  bind_rows(data, gap_rows) %>% arrange(Group, Age)
}

# --- Figure 1: Depression x AD status (panels A + B) -------------------------

running_dep_ad_mean <- running_mean_by(pooled_med, "Dep_AD",
                                        levels(pooled_med$Dep_AD)) %>%
  insert_gaps()

running_dep_ad_prev <- running_prev_by(pooled_med, "Dep_AD",
                                        levels(pooled_med$Dep_AD)) %>%
  insert_gaps()

dep_ad_colors <- c(
  "No depression"           = "#27AE60",
  "Depression, no AD"       = "#F39C12",
  "Depression, SSRI"        = "#3498DB",
  "Depression, non-SSRI AD" = "#E74C3C"
)

dep_ad_ns <- pooled_med %>% count(Dep_AD) %>% deframe()
dep_ad_labels <- setNames(
  paste0(names(dep_ad_colors), " (n=",
         format(dep_ad_ns[names(dep_ad_colors)], big.mark = ","), ")"),
  names(dep_ad_colors)
)

# Panel A: Mean by depression x AD
panel_a <- ggplot(running_dep_ad_mean, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Mean_lo, ymax = Mean_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Mean), linewidth = 0.9) +
  geom_hline(yintercept = 14, linetype = "dashed", color = "#E74C3C", linewidth = 0.4) +
  scale_color_manual(values = dep_ad_colors, labels = dep_ad_labels) +
  scale_fill_manual(values = dep_ad_colors, labels = dep_ad_labels) +
  shared_x +
  labs(
    title = "A. Mean apathy score by depression and antidepressant status",
    subtitle = "5-year sliding window (\u00b12.5 yr) | Band = \u00b11 SEM | Dashed = clinical cutoff",
    x = NULL, y = "Mean SAS total score",
    color = NULL, fill = NULL
  ) +
  shared_theme +
  guides(color = guide_legend(nrow = 2, byrow = TRUE),
         fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.position = "top",
        legend.text = element_text(size = 9),
        legend.key.width = unit(0.8, "cm"))

# Panel B: Prevalence by depression x AD
panel_b <- ggplot(running_dep_ad_prev, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Prev_lo, ymax = Prev_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Prevalence), linewidth = 0.9) +
  scale_color_manual(values = dep_ad_colors, labels = dep_ad_labels) +
  scale_fill_manual(values = dep_ad_colors, labels = dep_ad_labels) +
  shared_x +
  scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(x, "%")) +
  labs(
    title = "B. Apathy prevalence by depression and antidepressant status",
    subtitle = "Clinical apathy = SAS \u2265 14 | 5-year sliding window | Band = \u00b11 SE",
    x = "Age (years)", y = "Prevalence of clinical apathy",
    color = NULL, fill = NULL
  ) +
  shared_theme +
  guides(color = guide_legend(nrow = 2, byrow = TRUE),
         fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.position = "top",
        legend.text = element_text(size = 9),
        legend.key.width = unit(0.8, "cm"))

fig1 <- panel_a / panel_b +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA)))

ggsave("outputs/g3_medication_fig1_apathy_by_depression_and_AD.pdf", fig1,
       width = 7, height = 9, dpi = 300)
cat("Saved: outputs/g3_medication_fig1_apathy_by_depression_and_AD.pdf\n")

# --- Figure 2: Benzodiazepine use -------------------------------------------

running_benzo_prev <- running_prev_by(pooled_med, "Benzo_group",
                                       levels(pooled_med$Benzo_group)) %>%
  insert_gaps()

benzo_colors <- c("No benzodiazepine" = "#27AE60", "Benzodiazepine" = "#8E44AD")
benzo_ns <- pooled_med %>% count(Benzo_group) %>% deframe()
benzo_labels <- setNames(
  paste0(names(benzo_colors), " (n=",
         format(benzo_ns[names(benzo_colors)], big.mark = ","), ")"),
  names(benzo_colors)
)

fig2 <- ggplot(running_benzo_prev, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Prev_lo, ymax = Prev_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Prevalence), linewidth = 0.9) +
  scale_color_manual(values = benzo_colors, labels = benzo_labels) +
  scale_fill_manual(values = benzo_colors, labels = benzo_labels) +
  shared_x +
  scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(x, "%")) +
  labs(
    title = "Apathy prevalence by benzodiazepine use",
    subtitle = "Clinical apathy = SAS \u2265 14 | 5-year sliding window | Band = \u00b11 SE",
    x = "Age (years)", y = "Prevalence of clinical apathy",
    color = NULL, fill = NULL
  ) +
  shared_theme +
  theme(legend.position = "top",
        legend.text = element_text(size = 10),
        legend.key.width = unit(0.8, "cm"))

ggsave("outputs/g3_medication_fig2_apathy_by_benzodiazepine.pdf", fig2,
       width = 7, height = 5, dpi = 300)
cat("Saved: outputs/g3_medication_fig2_apathy_by_benzodiazepine.pdf\n")

# ==============================================================================
# SECTION 4: REGRESSION MODELS
# ==============================================================================

cat("\n=== Section 4: Regression models ===\n")

# Prepare analysis dataset with complete covariates
pooled_reg <- pooled_med %>%
  filter(!is.na(Edu_z), !is.na(BAI_sev))

cat(sprintf("Regression sample (complete covariates): %d\n", nrow(pooled_reg)))
cat(sprintf("  NESDA: %d | NESDO: %d\n",
            sum(pooled_reg$Cohort == "NESDA"), sum(pooled_reg$Cohort == "NESDO")))

# Helper: extract tidy model results
tidy_lm <- function(model, model_name) {
  s <- summary(model)
  ci <- confint(model)
  coefs <- coef(s)
  tibble(
    Model    = model_name,
    Term     = rownames(coefs),
    Beta     = round(coefs[, "Estimate"], 4),
    SE       = round(coefs[, "Std. Error"], 4),
    CI_lo    = round(ci[, 1], 4),
    CI_hi    = round(ci[, 2], 4),
    t_value  = round(coefs[, "t value"], 3),
    p_value  = coefs[, "Pr(>|t|)"],
    R2       = round(s$r.squared, 4),
    Adj_R2   = round(s$adj.r.squared, 4),
    N        = nobs(model)
  )
}

tidy_glm <- function(model, model_name) {
  s <- summary(model)
  ci <- tryCatch(confint(model), error = function(e) confint.default(model))
  coefs <- coef(s)
  tibble(
    Model    = model_name,
    Term     = rownames(coefs),
    Beta     = round(coefs[, "Estimate"], 4),
    SE       = round(coefs[, "Std. Error"], 4),
    CI_lo    = round(ci[, 1], 4),
    CI_hi    = round(ci[, 2], 4),
    z_value  = round(coefs[, "z value"], 3),
    p_value  = coefs[, "Pr(>|z|)"],
    OR       = round(exp(coefs[, "Estimate"]), 3),
    OR_lo    = round(exp(ci[, 1]), 3),
    OR_hi    = round(exp(ci[, 2]), 3),
    N        = nobs(model)
  )
}

# --- Model 1a: Apathy ~ AD_use + covariates (pooled, OLS) -------------------

cat("\n--- Model 1a: Apathy ~ AD_use (OLS, pooled) ---\n")
m1a <- lm(Apathy ~ AD_use + Age + Edu_z + IDS_sev + BAI_sev + Cohort,
           data = pooled_reg)
cat(sprintf("R² = %.3f, Adj R² = %.3f\n", summary(m1a)$r.squared,
            summary(m1a)$adj.r.squared))
print(summary(m1a)$coefficients)

# --- Model 1b: Clinical apathy ~ AD_use (logistic, pooled) ------------------

cat("\n--- Model 1b: Clinical apathy ~ AD_use (logistic, pooled) ---\n")
m1b <- glm(Apathy_clin ~ AD_use + Age + Edu_z + IDS_sev + BAI_sev + Cohort,
            data = pooled_reg, family = binomial)
print(summary(m1b)$coefficients)

# --- Model 2: Apathy ~ Med_type (No AD / SSRI / Non-SSRI AD) ----------------

cat("\n--- Model 2: Apathy ~ Med_type (OLS, pooled) ---\n")
m2 <- lm(Apathy ~ Med_type + Age + Edu_z + IDS_sev + BAI_sev + Cohort,
          data = pooled_reg)
cat(sprintf("R² = %.3f, Adj R² = %.3f\n", summary(m2)$r.squared,
            summary(m2)$adj.r.squared))
print(summary(m2)$coefficients)

# --- Model 3: Apathy ~ Benzo_use + AD_use + covariates ----------------------

cat("\n--- Model 3: Apathy ~ Benzo_use (OLS, pooled) ---\n")
m3 <- lm(Apathy ~ Benzo_use + AD_use + Age + Edu_z + IDS_sev + BAI_sev + Cohort,
          data = pooled_reg)
cat(sprintf("R² = %.3f, Adj R² = %.3f\n", summary(m3)$r.squared,
            summary(m3)$adj.r.squared))
print(summary(m3)$coefficients)

# --- Model 4: AD × Depression interaction ------------------------------------

cat("\n--- Model 4: AD_use x IDS_sev interaction (OLS, pooled) ---\n")
m4 <- lm(Apathy ~ AD_use * IDS_sev + Age + Edu_z + BAI_sev + Cohort,
          data = pooled_reg)
cat(sprintf("R² = %.3f, Adj R² = %.3f\n", summary(m4)$r.squared,
            summary(m4)$adj.r.squared))
print(summary(m4)$coefficients)

# --- Model 5a: NESDA-only (with Sex) ----------------------------------------

cat("\n--- Model 5a: AD_use (NESDA-only, with Sex) ---\n")
nesda_reg <- pooled_reg %>%
  filter(Cohort == "NESDA", !is.na(Sexe))

m5a <- lm(Apathy ~ AD_use + Age + Edu_z + IDS_sev + BAI_sev + Sexe,
           data = nesda_reg)
cat(sprintf("N = %d, R² = %.3f, Adj R² = %.3f\n", nrow(nesda_reg),
            summary(m5a)$r.squared, summary(m5a)$adj.r.squared))
print(summary(m5a)$coefficients)

# --- Model 5b: NESDO-only (with MMSE) ---------------------------------------

cat("\n--- Model 5b: AD_use (NESDO-only, with MMSE) ---\n")
nesdo_reg <- pooled_reg %>%
  filter(Cohort == "NESDO") %>%
  mutate(MMSE = as.numeric(ammsescal)) %>%
  filter(!is.na(MMSE))

if (nrow(nesdo_reg) >= 30) {
  m5b <- lm(Apathy ~ AD_use + Age + Edu_z + IDS_sev + BAI_sev + MMSE,
             data = nesdo_reg)
  cat(sprintf("N = %d, R² = %.3f, Adj R² = %.3f\n", nrow(nesdo_reg),
              summary(m5b)$r.squared, summary(m5b)$adj.r.squared))
  print(summary(m5b)$coefficients)
} else {
  cat(sprintf("NESDO sample too small for Model 5b (N = %d)\n", nrow(nesdo_reg)))
  m5b <- NULL
}

# ==============================================================================
# SECTION 4b: MODEL DIAGNOSTICS (VIF + RESIDUAL CHECKS)
# ==============================================================================

cat("\n=== Section 4b: Model diagnostics ===\n")

# VIF checks for multicollinearity
cat("\n--- VIF: Model 1a (AD_use, pooled) ---\n")
vif_m1a <- car::vif(m1a)
print(round(vif_m1a, 2))
if (any(vif_m1a > 5)) cat("  WARNING: VIF > 5 detected\n")

cat("\n--- VIF: Model 2 (Med_type, pooled) ---\n")
vif_m2 <- car::vif(m2)
print(round(vif_m2, 2))

cat("\n--- VIF: Model 4 (Interaction, pooled) ---\n")
vif_m4 <- car::vif(m4)
print(round(vif_m4, 2))

# Residual normality checks (Shapiro-Wilk on subsample for large N)
cat("\n--- Residual normality (Shapiro-Wilk) ---\n")
for (model_info in list(list(m1a, "1a"), list(m2, "2"), list(m3, "3"), list(m4, "4"))) {
  resids <- residuals(model_info[[1]])
  # Shapiro-Wilk has N limit of 5000; subsample if needed
  if (length(resids) > 5000) {
    set.seed(42)
    resids <- sample(resids, 5000)
  }
  sw <- shapiro.test(resids)
  cat(sprintf("  Model %s: W = %.4f, p = %.4f\n", model_info[[2]], sw$statistic, sw$p.value))
}

# ==============================================================================
# SECTION 5: COLLECT RESULTS AND SAVE
# ==============================================================================

cat("\n=== Section 5: Collecting results ===\n")

# --- OLS results table -------------------------------------------------------

ols_results <- bind_rows(
  tidy_lm(m1a, "1a: Apathy ~ AD_use (pooled)"),
  tidy_lm(m2,  "2: Apathy ~ Med_type (pooled)"),
  tidy_lm(m3,  "3: Apathy ~ Benzo_use (pooled)"),
  tidy_lm(m4,  "4: Apathy ~ AD_use x IDS_sev (pooled)"),
  tidy_lm(m5a, "5a: Apathy ~ AD_use (NESDA, + Sex)")
)

if (!is.null(m5b)) {
  ols_results <- bind_rows(ols_results,
                            tidy_lm(m5b, "5b: Apathy ~ AD_use (NESDO, + MMSE)"))
}

# --- Logistic results --------------------------------------------------------

logistic_results <- tidy_glm(m1b, "1b: Clinical apathy ~ AD_use (pooled)")

# --- Combine and save --------------------------------------------------------

# Apply FDR (Benjamini-Hochberg) correction across all OLS tests
ols_results <- ols_results %>%
  mutate(p_fdr = p.adjust(p_value, method = "BH"))

write_csv(ols_results, "outputs/g3_medication_02_regression_results.csv")
cat("Saved: outputs/g3_medication_02_regression_results.csv\n")

# Interaction detail with FDR correction
interaction_detail <- tidy_lm(m4, "4: AD_use x IDS_sev interaction") %>%
  mutate(p_fdr = p.adjust(p_value, method = "BH"))
write_csv(interaction_detail, "outputs/g3_medication_03_interaction_results.csv")
cat("Saved: outputs/g3_medication_03_interaction_results.csv\n")

# ==============================================================================
# SECTION 6: FOREST PLOT OF MEDICATION EFFECTS
# ==============================================================================

cat("\n=== Section 6: Forest plot ===\n")

# Extract AD_use coefficients from key models for forest plot
forest_data <- bind_rows(
  # Model 1a: pooled AD effect
  ols_results %>%
    filter(Model == "1a: Apathy ~ AD_use (pooled)", Term == "AD_use") %>%
    mutate(Label = "AD use (pooled, OLS)"),
  # Model 2: SSRI vs No AD
  ols_results %>%
    filter(Model == "2: Apathy ~ Med_type (pooled)", Term == "Med_typeSSRI") %>%
    mutate(Label = "SSRI vs no AD (pooled)"),
  # Model 2: Non-SSRI AD vs No AD
  ols_results %>%
    filter(Model == "2: Apathy ~ Med_type (pooled)", Term == "Med_typeNon-SSRI AD") %>%
    mutate(Label = "Non-SSRI AD vs no AD (pooled)"),
  # Model 3: Benzo effect
  ols_results %>%
    filter(Model == "3: Apathy ~ Benzo_use (pooled)", Term == "Benzo_use") %>%
    mutate(Label = "Benzodiazepine use (pooled)"),
  # Model 5a: AD use NESDA only
  ols_results %>%
    filter(Model == "5a: Apathy ~ AD_use (NESDA, + Sex)", Term == "AD_use") %>%
    mutate(Label = "AD use (NESDA only)")
)

# Add NESDO if available
if (!is.null(m5b)) {
  forest_data <- bind_rows(
    forest_data,
    ols_results %>%
      filter(Model == "5b: Apathy ~ AD_use (NESDO, + MMSE)", Term == "AD_use") %>%
      mutate(Label = "AD use (NESDO only)")
  )
}

# Reverse order so first row appears at top of plot
forest_data <- forest_data %>%
  mutate(Label = fct_inorder(Label) %>% fct_rev())

fig3 <- ggplot(forest_data, aes(x = Beta, y = Label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_lo, xmax = CI_hi), width = 0.25,
                color = "#2C3E50", linewidth = 0.7, orientation = "y") +
  geom_point(size = 3.5, color = "#2980B9") +
  geom_text(aes(label = sprintf("%.2f [%.2f, %.2f]", Beta, CI_lo, CI_hi)),
            vjust = -0.8, size = 3.5, color = "grey30") +
  labs(
    title = "Adjusted medication effects on apathy score",
    subtitle = "OLS regression coefficients (\u00b195% CI) | Covariates: age, education, IDS, BAI, cohort",
    x = "Beta (SAS points)", y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "grey40", size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    axis.text.y = element_text(size = 11)
  )

ggsave("outputs/g3_medication_fig3_medication_forest_plot.pdf", fig3,
       width = 8, height = 5, dpi = 300)
cat("Saved: outputs/g3_medication_fig3_medication_forest_plot.pdf\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("=== SUMMARY ===\n")
cat(rep("=", 60), "\n", sep = "")

cat("\nMedication analysis sample:", nrow(pooled_med), "participants\n")
cat("  AD users:", sum(pooled_med$AD_use == 1),
    sprintf("(%.1f%%)\n", 100 * mean(pooled_med$AD_use == 1)))
cat("  SSRI users:", sum(pooled_med$SSRI_use == 1),
    sprintf("(%.1f%%)\n", 100 * mean(pooled_med$SSRI_use == 1)))
cat("  Benzo users:", sum(pooled_med$Benzo_use >= 1),
    sprintf("(%.1f%%)\n", 100 * mean(pooled_med$Benzo_use >= 1)))

cat("\nRegression sample (complete covariates):", nrow(pooled_reg), "\n")

cat("\nModel 1a (antidepressant use, adjusted):\n")
ad_coef <- coef(summary(m1a))["AD_use", ]
ad_ci <- confint(m1a)["AD_use", ]
cat(sprintf("  Beta = %.2f [95%% CI: %.2f, %.2f], p = %.4f\n",
            ad_coef["Estimate"], ad_ci[1], ad_ci[2], ad_coef["Pr(>|t|)"]))

cat("\nNote: Sex is only available in NESDA (Model 5a).\n")
cat("MMSE is only available in NESDO (Model 5b).\n")
cat("Education was z-scored within each cohort before pooling.\n")
