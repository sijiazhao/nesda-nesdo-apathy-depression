# ==============================================================================
# g1_clinical_apathy_fig1_tab2_fig3.R
# Combined 4-panel figure for publication (Main Figure 1)
# ==============================================================================
#
# Purpose: Create a single 4-panel Figure 1 showing apathy across age:
#   Panel A - Mean apathy score (running mean +/- SEM), pooled cohorts
#   Panel B - Apathy prevalence by depression status (yes/no)
#   Panel C - Forest plot: logistic regression on clinical apathy (SAS >= 14)
#   Panel D - Forest plot: linear regression on continuous SAS total
#
# Also generates a supplementary figure:
#   Supplementary - Same as Panel B but depression split by medication:
#                   no depression / depression no med / depression on med
#
# Data sources:
#   NESDA Wave E (6-year): eassscal, eidssev, ebaisev, medication vars
#   NESDO Baseline:        aAssscal, aidssev, abaisev, medication vars
#
# Depends on:
#   data_cleaned/nesda/b1_01_wave_A_baseline.csv
#   data_cleaned/nesda/b1_05_wave_E_6year.csv
#   data_cleaned/nesdo/b1_01_wave_A_baseline.csv
#
# Outputs:
#   outputs/g1_clinical_apathy_fig1_apathy_by_depression_and_AD.pdf             (4-panel main figure)
#   outputs/manuscript/fig1_clinical_apathy.pdf        (manuscript copy)
#   outputs/manuscript/fig1_clinical_apathy.pdf        (manuscript PDF)
#   outputs/manuscript/sfig1d_prevalence_by_medication.pdf     (supplementary figure)
#   outputs/g1_clinical_apathy_01_running_mean_data.csv                         (Panel A data)
#   outputs/g1_clinical_apathy_02_prevalence_by_depression_medication.csv       (supplementary data)
#   outputs/g1_clinical_apathy_03_medication_logistic_model.csv                 (Panel C model)
#   outputs/g1_clinical_apathy_04_running_mean_by_depression.csv                (cluster permutation results)
#   outputs/g1_clinical_apathy_05_continuous_linear_model.csv                   (Panel D model)
#   outputs/g1_clinical_apathy_06_statistical_tests.csv                         (statistical tests)
#
# ==============================================================================

library(tidyverse)
library(patchwork)

dir.create("outputs", showWarnings = FALSE)
dir.create("outputs/manuscript", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# LOAD AND PREPARE DATA
# ==============================================================================

cat("Loading data...\n")

clean <- function(x) ifelse(!is.na(x) & x < 0, NA_real_, x)

# --- NESDA -------------------------------------------------------------------

nesda_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",
                     show_col_types = FALSE)
nesda_a <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)

nesda <- nesda_e %>%
  left_join(nesda_a %>% select(pident, Age, aeducat), by = "pident") %>%
  transmute(
    pident    = pident,
    Cohort    = "NESDA",
    Apathy    = clean(eassscal),
    Age       = Age + 6,
    IDS_sev   = clean(eidssev),
    BAI_sev   = clean(ebaisev),
    AD_use    = ifelse(eantidepressant_fr >= 1, 1L, 0L),
    SSRI_use  = as.integer(essri),
    Benzo_use = as.integer(ebenzo),
    Edu_raw   = as.numeric(aeducat)
  )

cat(sprintf("NESDA Wave E: %d rows, %d with apathy score\n",
            nrow(nesda), sum(!is.na(nesda$Apathy))))

# --- NESDO -------------------------------------------------------------------

nesdo_a <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)

nesdo <- nesdo_a %>%
  transmute(
    pident    = pident,
    Cohort    = "NESDO",
    Apathy    = clean(aAssscal),
    Age       = as.numeric(difftime(Amat_dat, Gebdat, units = "days")) / 365.25,
    IDS_sev   = clean(aidssev),
    BAI_sev   = clean(abaisev),
    AD_use    = ifelse(antidepressant_fr >= 1, 1L, 0L),
    SSRI_use  = as.integer(SSRI),
    Benzo_use = ifelse(benzo >= 1, 1L, 0L),
    Edu_raw   = as.numeric(Opleidin)
  )

nesdo <- nesdo %>%
  mutate(Age = ifelse(Age < 50 | Age > 100, NA_real_, Age))

cat(sprintf("NESDO Baseline: %d rows, %d with apathy score, %d with valid age\n",
            nrow(nesdo), sum(!is.na(nesdo$Apathy)), sum(!is.na(nesdo$Age))))

# --- Pool ---------------------------------------------------------------------

pooled <- bind_rows(nesda, nesdo) %>%
  filter(!is.na(Apathy), !is.na(Age))

# Harmonize education: z-score within each cohort (different ordinal scales)
pooled <- pooled %>%
  group_by(Cohort) %>%
  mutate(Edu_z = (Edu_raw - mean(Edu_raw, na.rm = TRUE)) /
                  sd(Edu_raw, na.rm = TRUE)) %>%
  ungroup()

cat(sprintf("\nPooled sample: %d with apathy + age\n", nrow(pooled)))
cat("Age range:", round(min(pooled$Age), 1), "\u2013", round(max(pooled$Age), 1), "\n")

# ==============================================================================
# SHARED PARAMETERS
# ==============================================================================

window_half <- 2.5
age_step <- 0.5
age_grid <- seq(ceiling(min(pooled$Age)), floor(max(pooled$Age)), by = age_step)

# Cohort overlap zone
overlap_min <- max(min(nesda$Age, na.rm = TRUE), min(nesdo$Age, na.rm = TRUE))
overlap_max <- min(max(nesda$Age, na.rm = TRUE), max(nesdo$Age, na.rm = TRUE))

shared_x <- scale_x_continuous(breaks = seq(20, 100, 10))
shared_theme <- theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "grey40", size = 9),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  )

# ==============================================================================
# DEPRESSION GROUP VARIABLES
# ==============================================================================

# 2-way: depression yes/no (for main Panel B)
pooled_dep2 <- pooled %>%
  filter(!is.na(IDS_sev)) %>%
  mutate(
    Depression = ifelse(IDS_sev >= 1, "Depression", "No depression"),
    Depression = factor(Depression, levels = c("No depression", "Depression"))
  )

cat("\nDepression groups (2-way):\n")
print(table(pooled_dep2$Depression, pooled_dep2$Cohort, useNA = "ifany"))

dep2_colors <- c("No depression" = "#27AE60", "Depression" = "#E74C3C")
dep2_ns <- pooled_dep2 %>% count(Depression) %>% deframe()
dep2_labels <- setNames(
  paste0(names(dep2_colors), " (n=",
         format(dep2_ns[names(dep2_colors)], big.mark = ","), ")"),
  names(dep2_colors)
)

# 3-way: depression x medication (for supplementary)
pooled_dep3 <- pooled %>%
  filter(!is.na(IDS_sev), !is.na(AD_use), !is.na(SSRI_use), !is.na(Benzo_use)) %>%
  mutate(
    Any_med = as.integer(AD_use == 1 | Benzo_use >= 1),
    Dep_med = case_when(
      IDS_sev == 0               ~ "No depression",
      IDS_sev >= 1 & Any_med == 0 ~ "Depression, no medication",
      IDS_sev >= 1 & Any_med == 1 ~ "Depression, on medication"
    ),
    Dep_med = factor(Dep_med,
                     levels = c("No depression", "Depression, no medication",
                                "Depression, on medication"))
  )

cat("\nDepression x medication groups (3-way):\n")
print(table(pooled_dep3$Dep_med, pooled_dep3$Cohort, useNA = "ifany"))

# ==============================================================================
# HELPER FUNCTIONS FOR CLUSTER PERMUTATION
# ==============================================================================

# Function: compute z-test for difference in proportions at each age point
compute_age_stats <- function(data, age_grid, g1, g2, grp_var, window_half) {
  map_dfr(age_grid, function(a) {
    in_window <- data %>% filter(Age >= a - window_half, Age <= a + window_half)
    d1 <- in_window %>% filter(.data[[grp_var]] == g1)
    d2 <- in_window %>% filter(.data[[grp_var]] == g2)
    if (nrow(d1) < 10 || nrow(d2) < 10) {
      return(tibble(Age = a, z = NA_real_, p = NA_real_))
    }
    p1 <- mean(d1$Apathy >= 14)
    p2 <- mean(d2$Apathy >= 14)
    n1 <- nrow(d1)
    n2 <- nrow(d2)
    p_pool <- (sum(d1$Apathy >= 14) + sum(d2$Apathy >= 14)) / (n1 + n2)
    se_pool <- sqrt(p_pool * (1 - p_pool) * (1/n1 + 1/n2))
    z <- if (se_pool > 0) (p1 - p2) / se_pool else 0
    p_val <- 2 * pnorm(-abs(z))
    tibble(Age = a, z = z, p = p_val)
  })
}

# Function: extract clusters of consecutive significant points
find_clusters <- function(age_stats, alpha = 0.05) {
  sig <- !is.na(age_stats$p) & age_stats$p < alpha
  if (!any(sig)) return(tibble(start = numeric(), end = numeric(), mass = numeric()))

  runs <- rle(sig)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1

  clusters <- tibble(
    start_idx = starts[runs$values],
    end_idx = ends[runs$values]
  ) %>%
    mutate(
      start = age_stats$Age[start_idx],
      end = age_stats$Age[end_idx],
      mass = map2_dbl(start_idx, end_idx, ~ sum(abs(age_stats$z[.x:.y])))
    )
  clusters
}

n_perm <- 1000
cluster_alpha <- 0.05

# ==============================================================================
# PANEL A: Running mean +/- 1 SEM by depression status (2-way)
# ==============================================================================

cat("\n=== Panel A: Running mean by depression status ===\n")

# Overall running mean (for CSV output)
running <- map_dfr(age_grid, function(a) {
  in_window <- pooled %>% filter(Age >= a - window_half, Age <= a + window_half)
  if (nrow(in_window) < 10) return(NULL)
  tibble(
    Age     = a,
    N       = nrow(in_window),
    Mean    = mean(in_window$Apathy),
    SEM     = sd(in_window$Apathy) / sqrt(nrow(in_window)),
    Mean_lo = Mean - SEM,
    Mean_hi = Mean + SEM
  )
})

# Running mean by depression status (2-way)
running_dep2 <- map_dfr(age_grid, function(a) {
  in_window <- pooled_dep2 %>%
    filter(Age >= a - window_half, Age <= a + window_half)
  map_dfr(levels(pooled_dep2$Depression), function(grp) {
    d <- in_window %>% filter(Depression == grp)
    if (nrow(d) < 10) return(NULL)
    tibble(
      Age     = a,
      Group   = grp,
      N       = nrow(d),
      Mean    = mean(d$Apathy),
      SEM     = sd(d$Apathy) / sqrt(nrow(d)),
      Mean_lo = Mean - SEM,
      Mean_hi = Mean + SEM
    )
  })
})

# Interpolate gaps
running_dep2 <- running_dep2 %>%
  group_by(Group) %>%
  complete(Age = age_grid) %>%
  arrange(Age) %>%
  mutate(
    Mean    = approx(Age[!is.na(Mean)], Mean[!is.na(Mean)], xout = Age, rule = 1)$y,
    Mean_lo = approx(Age[!is.na(Mean_lo)], Mean_lo[!is.na(Mean_lo)], xout = Age, rule = 1)$y,
    Mean_hi = approx(Age[!is.na(Mean_hi)], Mean_hi[!is.na(Mean_hi)], xout = Age, rule = 1)$y
  ) %>%
  filter(!is.na(Mean)) %>%
  ungroup()

cat("Running mean by depression computed over", nrow(running_dep2), "group-age points\n")

panel_a <- ggplot(running_dep2, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Mean_lo, ymax = Mean_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Mean), linewidth = 0.9) +
  geom_hline(yintercept = 14, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  scale_color_manual(values = dep2_colors, labels = dep2_labels) +
  scale_fill_manual(values = dep2_colors, labels = dep2_labels, guide = "none") +
  shared_x +
  labs(
    title = "A. Mean apathy score across the adult lifespan by depression status",
    subtitle = sprintf("NESDA (n = %s) + NESDO (n = %s) | 5-year sliding window (\u00b12.5 yr) | Band = \u00b11 SEM",
                       format(sum(pooled$Cohort == "NESDA"), big.mark = ","),
                       format(sum(pooled$Cohort == "NESDO"), big.mark = ",")),
    x = NULL, y = "Mean SAS total score",
    color = NULL, fill = NULL
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 2))) +
  shared_theme +
  theme(legend.position = "top",
        legend.text = element_text(size = 10),
        legend.key.width = unit(0.8, "cm"))

# ==============================================================================
# PANEL B (MAIN): Prevalence by depression status (2-way)
# ==============================================================================

cat("\n=== Panel B: Prevalence by depression status (2-way) ===\n")

prev_dep2_running <- map_dfr(age_grid, function(a) {
  in_window <- pooled_dep2 %>%
    filter(Age >= a - window_half, Age <= a + window_half)
  map_dfr(levels(pooled_dep2$Depression), function(grp) {
    d <- in_window %>% filter(Depression == grp)
    if (nrow(d) < 10) return(NULL)
    n_apathy <- sum(d$Apathy >= 14)
    p <- n_apathy / nrow(d)
    se <- sqrt(p * (1 - p) / nrow(d))
    tibble(
      Age        = a,
      Group      = grp,
      N          = nrow(d),
      N_Apathy   = n_apathy,
      Prevalence = 100 * p,
      SE         = 100 * se,
      Prev_lo    = max(0, 100 * (p - se)),
      Prev_hi    = min(100, 100 * (p + se))
    )
  })
})

# Interpolate missing age points per group
prev_dep2_running <- prev_dep2_running %>%
  group_by(Group) %>%
  complete(Age = age_grid) %>%
  arrange(Age) %>%
  mutate(
    Prevalence = approx(Age[!is.na(Prevalence)], Prevalence[!is.na(Prevalence)],
                        xout = Age, rule = 1)$y,
    Prev_lo    = approx(Age[!is.na(Prev_lo)], Prev_lo[!is.na(Prev_lo)],
                        xout = Age, rule = 1)$y,
    Prev_hi    = approx(Age[!is.na(Prev_hi)], Prev_hi[!is.na(Prev_hi)],
                        xout = Age, rule = 1)$y
  ) %>%
  filter(!is.na(Prevalence)) %>%
  ungroup()

# --- Cluster permutation for 2-way comparison ---
cat("\n=== Cluster-based permutation testing: depression vs no depression ===\n")

set.seed(42)

obs_stats_2way <- compute_age_stats(pooled_dep2, age_grid,
                                     "Depression", "No depression",
                                     "Depression", window_half)
obs_clusters_2way <- find_clusters(obs_stats_2way, alpha = cluster_alpha)

if (nrow(obs_clusters_2way) > 0) {
  max_null_mass_2way <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    perm_data <- pooled_dep2 %>%
      mutate(Depression = sample(Depression))
    perm_stats <- compute_age_stats(perm_data, age_grid,
                                     "Depression", "No depression",
                                     "Depression", window_half)
    perm_clusters <- find_clusters(perm_stats, alpha = cluster_alpha)
    max_null_mass_2way[i] <- if (nrow(perm_clusters) > 0) max(perm_clusters$mass) else 0
  }
  obs_clusters_2way <- obs_clusters_2way %>%
    mutate(p_cluster = map_dbl(mass, ~ mean(max_null_mass_2way >= .x)))
  cat(sprintf("  Found %d clusters, %d significant (p < 0.05)\n",
              nrow(obs_clusters_2way), sum(obs_clusters_2way$p_cluster < 0.05)))
} else {
  cat("  No clusters found\n")
  obs_clusters_2way <- tibble(start = numeric(), end = numeric(),
                               mass = numeric(), p_cluster = numeric())
}

sig_bar_2way <- obs_clusters_2way %>% filter(p_cluster < 0.05)

# Save 2-way permutation results
write_csv(
  obs_clusters_2way %>% mutate(Comparison = "Depression vs No depression"),
  "outputs/g1_clinical_apathy_04_running_mean_by_depression.csv"
)
cat("Saved: outputs/g1_clinical_apathy_04_running_mean_by_depression.csv\n")

# Build Panel B (no legend - identical to Panel A)
panel_b <- ggplot(prev_dep2_running, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Prev_lo, ymax = Prev_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Prevalence), linewidth = 0.9) +
  {if (nrow(sig_bar_2way) > 0)
    geom_rect(data = sig_bar_2way,
              aes(xmin = start - age_step/2, xmax = end + age_step/2,
                  ymin = -4 - 1.2, ymax = -4 + 1.2,
                  fill = NULL, color = NULL),
              fill = "#8E44AD", alpha = 0.7, inherit.aes = FALSE)
  } +
  {if (nrow(sig_bar_2way) > 0)
    annotate("text", x = min(age_grid) + 1, y = -4 + 2.5,
             label = "Depression vs no depression", hjust = 0, size = 2.5,
             color = "#2C3E50", fontface = "bold")
  } +
  scale_color_manual(values = dep2_colors, labels = dep2_labels) +
  scale_fill_manual(values = dep2_colors, labels = dep2_labels) +
  shared_x +
  scale_y_continuous(labels = function(x) ifelse(x >= 0, paste0(x, "%"), "")) +
  coord_cartesian(ylim = c(-8, max(prev_dep2_running$Prev_hi, na.rm = TRUE) + 5),
                  clip = "off") +
  labs(
    title = "B. Apathy prevalence across age by depression status",
    subtitle = sprintf("Clinical apathy = SAS \u2265 14 | 5-year sliding window | Band = \u00b11 SE | Bars = cluster-corrected p < .05 (%d permutations)",
                       n_perm),
    x = NULL, y = "Prevalence of clinical apathy",
    color = NULL, fill = NULL
  ) +
  shared_theme +
  theme(legend.position = "none",
        plot.margin = margin(5, 10, 5, 10))

# ==============================================================================
# REGRESSION MODELS (shared data prep)
# ==============================================================================

cat("\n=== Regression models ===\n")

pooled_reg <- pooled_dep3 %>%
  filter(!is.na(IDS_sev), !is.na(BAI_sev), !is.na(Edu_z)) %>%
  mutate(
    Apathy_clin = as.integer(Apathy >= 14),
    Med_group = case_when(
      Benzo_use >= 1               ~ "Benzodiazepine",
      SSRI_use == 1                ~ "SSRI",
      AD_use == 1 & SSRI_use == 0  ~ "Non-SSRI antidepressant",
      AD_use == 0 & Benzo_use == 0 ~ "No medication"
    ),
    Med_group = factor(Med_group,
                       levels = c("No medication", "SSRI", "Non-SSRI antidepressant",
                                  "Benzodiazepine"))
  )

cat(sprintf("Regression sample: %d (NESDA: %d, NESDO: %d)\n",
            nrow(pooled_reg),
            sum(pooled_reg$Cohort == "NESDA"),
            sum(pooled_reg$Cohort == "NESDO")))

forest_terms <- c("IDS_sev", "BAI_sev", "Age", "Edu_z",
                   "Med_groupSSRI", "Med_groupNon-SSRI antidepressant", "Med_groupBenzodiazepine")
forest_labels <- c(
  "IDS_sev"                              = "Depression (IDS)",
  "BAI_sev"                              = "Anxiety (BAI)",
  "Age"                                  = "Age",
  "Edu_z"                                = "Education",
  "Med_groupSSRI"                        = "SSRI",
  "Med_groupNon-SSRI antidepressant"     = "Non-SSRI antidep.",
  "Med_groupBenzodiazepine"              = "Benzodiazepine"
)

# ==============================================================================
# PANEL C: Forest plot - linear regression on continuous SAS total
# ==============================================================================

cat("\n=== Panel C: Linear regression - continuous SAS total ===\n")

model_lin <- lm(Apathy ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z,
                data = pooled_reg)

cat(sprintf("N = %d\n", nobs(model_lin)))
print(summary(model_lin)$coefficients)

model_lin_coefs <- summary(model_lin)$coefficients
model_lin_ci <- confint(model_lin)

forest_lin_data <- tibble(
  Term  = forest_terms,
  Label = forest_labels[forest_terms],
  Beta  = model_lin_coefs[forest_terms, "Estimate"],
  CI_lo = model_lin_ci[forest_terms, 1],
  CI_hi = model_lin_ci[forest_terms, 2],
  p_value = model_lin_coefs[forest_terms, "Pr(>|t|)"]
) %>%
  mutate(
    Label = factor(Label, levels = rev(forest_labels)),
    Significant = p_value < 0.05,
    p_label = case_when(
      p_value < 0.001 ~ sprintf("%.2f, p < .001", Beta),
      TRUE            ~ sprintf("%.2f, p = %.3f", Beta, p_value)
    )
  )

cat("\nLinear regression forest plot data:\n")
print(as.data.frame(forest_lin_data %>% select(Label, Beta, CI_lo, CI_hi, p_value)))

model_lin_all <- tibble(
  Term    = rownames(model_lin_coefs),
  Beta    = model_lin_coefs[, "Estimate"],
  SE      = model_lin_coefs[, "Std. Error"],
  CI_lo   = model_lin_ci[, 1],
  CI_hi   = model_lin_ci[, 2],
  t_value = model_lin_coefs[, "t value"],
  p_value = model_lin_coefs[, "Pr(>|t|)"],
  R2      = summary(model_lin)$r.squared,
  Adj_R2  = summary(model_lin)$adj.r.squared
)
write_csv(model_lin_all, "outputs/g1_clinical_apathy_05_continuous_linear_model.csv")
cat("Saved: outputs/g1_clinical_apathy_05_continuous_linear_model.csv\n")

panel_c <- ggplot(forest_lin_data, aes(x = Beta, y = Label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_lo, xmax = CI_hi), width = 0.25,
                color = "#2C3E50", linewidth = 0.7) +
  geom_point(aes(color = Significant), size = 3.5) +
  scale_color_manual(values = c("TRUE" = "#E67E22", "FALSE" = "grey60"), guide = "none") +
  geom_text(aes(label = p_label),
            vjust = -0.8, size = 2.8, color = "grey30") +
  labs(
    title = "C. Predictors of continuous apathy (SAS total)",
    subtitle = sprintf("Linear regression (N = %s) | Ref = no medication | Adj. R\u00b2 = %.3f",
                       format(nobs(model_lin), big.mark = ","),
                       summary(model_lin)$adj.r.squared),
    x = "Unstandardized \u03b2 (95% CI)", y = NULL
  ) +
  shared_theme +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 10))

# ==============================================================================
# PANEL D: Forest plot - logistic regression on clinical apathy (SAS >= 14)
# ==============================================================================

cat("\n=== Panel D: Logistic regression - clinical apathy ===\n")

model_log <- glm(Apathy_clin ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z,
                 data = pooled_reg, family = binomial)

cat(sprintf("N = %d\n", nobs(model_log)))
print(summary(model_log)$coefficients)

model_log_coefs <- summary(model_log)$coefficients
model_log_ci <- tryCatch(confint(model_log), error = function(e) confint.default(model_log))

forest_log_data <- tibble(
  Term  = forest_terms,
  Label = forest_labels[forest_terms],
  OR    = exp(model_log_coefs[forest_terms, "Estimate"]),
  OR_lo = exp(model_log_ci[forest_terms, 1]),
  OR_hi = exp(model_log_ci[forest_terms, 2]),
  p_value = model_log_coefs[forest_terms, "Pr(>|z|)"]
) %>%
  mutate(
    Label = factor(Label, levels = rev(forest_labels)),
    Significant = p_value < 0.05,
    p_label = case_when(
      p_value < 0.001 ~ sprintf("%.2f, p < .001", OR),
      TRUE            ~ sprintf("%.2f, p = %.3f", OR, p_value)
    )
  )

cat("\nLogistic regression forest plot data:\n")
print(as.data.frame(forest_log_data %>% select(Label, OR, OR_lo, OR_hi, p_value)))

model_log_all <- tibble(
  Term    = rownames(model_log_coefs),
  Beta    = model_log_coefs[, "Estimate"],
  SE      = model_log_coefs[, "Std. Error"],
  CI_lo   = model_log_ci[, 1],
  CI_hi   = model_log_ci[, 2],
  OR      = exp(model_log_coefs[, "Estimate"]),
  OR_lo   = exp(model_log_ci[, 1]),
  OR_hi   = exp(model_log_ci[, 2]),
  z_value = model_log_coefs[, "z value"],
  p_value = model_log_coefs[, "Pr(>|z|)"]
)
write_csv(model_log_all, "outputs/g1_clinical_apathy_03_medication_logistic_model.csv")
cat("Saved: outputs/g1_clinical_apathy_03_medication_logistic_model.csv\n")

panel_d <- ggplot(forest_log_data, aes(x = OR, y = Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = OR_lo, xmax = OR_hi), width = 0.25,
                color = "#2C3E50", linewidth = 0.7) +
  geom_point(aes(color = Significant), size = 3.5) +
  scale_color_manual(values = c("TRUE" = "#2980B9", "FALSE" = "grey60"), guide = "none") +
  geom_text(aes(label = p_label),
            vjust = -0.8, size = 2.8, color = "grey30") +
  labs(
    title = "D. Predictors of clinical apathy (SAS \u2265 14)",
    subtitle = sprintf("Logistic regression (N = %s) | Ref = no medication",
                       format(nobs(model_log), big.mark = ",")),
    x = "Odds ratio (95% CI)", y = NULL
  ) +
  shared_theme +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_blank())

# ==============================================================================
# COMBINE MAIN PANELS AND SAVE
# ==============================================================================

cat("\n=== Combining main panels ===\n")

fig1_combined <- panel_a / panel_b / (panel_c + panel_d) +
  plot_layout(heights = c(1, 1.2, 1)) +
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA)))

ggsave("outputs/g1_clinical_apathy_fig1_apathy_by_depression_and_AD.pdf", fig1_combined,
       width = 10, height = 10, dpi = 300)
cat("Saved: outputs/g1_clinical_apathy_fig1_apathy_by_depression_and_AD.pdf\n")

# Copy to manuscript folder as Figure 1
file.copy("outputs/g1_clinical_apathy_fig1_apathy_by_depression_and_AD.pdf",
          "outputs/manuscript/fig1_clinical_apathy.pdf",
          overwrite = TRUE)
cat("Copied to: outputs/manuscript/fig1_clinical_apathy.pdf\n")

# Also save PDF version
ggsave("outputs/manuscript/fig1_clinical_apathy.pdf", fig1_combined,
       width = 10, height = 10, dpi = 300)
cat("Saved: outputs/manuscript/fig1_clinical_apathy.pdf\n")

# ==============================================================================
# SUPPLEMENTARY: NESDO-only regression with MMSE covariate
# ==============================================================================

cat("\n=== Supplementary: NESDO-only regression with MMSE ===\n")

# Load MMSE from NESDO baseline
nesdo_mmse <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                        show_col_types = FALSE) %>%
  transmute(pident = pident, MMSE = ifelse(ammsescal < 0, NA_real_, ammsescal))

nesdo_reg <- pooled_reg %>%
  filter(Cohort == "NESDO") %>%
  left_join(nesdo_mmse, by = "pident") %>%
  filter(!is.na(MMSE))

cat(sprintf("NESDO regression sample with MMSE: %d\n", nrow(nesdo_reg)))
cat(sprintf("MMSE range: %.0f-%.0f, mean: %.1f (SD: %.1f)\n",
            min(nesdo_reg$MMSE, na.rm = TRUE), max(nesdo_reg$MMSE, na.rm = TRUE),
            mean(nesdo_reg$MMSE, na.rm = TRUE), sd(nesdo_reg$MMSE, na.rm = TRUE)))

# --- Model WITHOUT MMSE (for comparison) ---
model_nesdo_no_mmse <- lm(Apathy ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z,
                          data = nesdo_reg)

# --- Model WITH MMSE ---
model_nesdo_mmse <- lm(Apathy ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z + MMSE,
                       data = nesdo_reg)

cat("\nWithout MMSE:\n")
print(summary(model_nesdo_no_mmse)$coefficients)
cat(sprintf("Adj. R\u00b2 = %.3f\n", summary(model_nesdo_no_mmse)$adj.r.squared))
cat("\nWith MMSE:\n")
print(summary(model_nesdo_mmse)$coefficients)
cat(sprintf("Adj. R\u00b2 = %.3f\n", summary(model_nesdo_mmse)$adj.r.squared))

# Forest plot terms - add MMSE
forest_terms_mmse <- c(forest_terms, "MMSE")
forest_labels_mmse <- c(forest_labels, "MMSE" = "MMSE")

# --- Build forest data for BOTH models side by side ---
build_forest <- function(model, model_name, terms, labels) {
  coefs <- summary(model)$coefficients
  ci <- confint(model)
  # Only include terms that exist in this model
  valid <- terms[terms %in% rownames(coefs)]
  tibble(
    Term  = valid,
    Label = labels[valid],
    Beta  = coefs[valid, "Estimate"],
    CI_lo = ci[valid, 1],
    CI_hi = ci[valid, 2],
    p_value = coefs[valid, "Pr(>|t|)"],
    Model = model_name
  ) %>%
    mutate(
      Label = factor(Label, levels = rev(forest_labels_mmse)),
      Significant = p_value < 0.05,
      p_label = case_when(
        p_value < 0.001 ~ sprintf("%.2f, p < .001", Beta),
        TRUE            ~ sprintf("%.2f, p = %.3f", Beta, p_value)
      )
    )
}

forest_no_mmse <- build_forest(model_nesdo_no_mmse, "Without MMSE",
                               forest_terms, forest_labels)
forest_with_mmse <- build_forest(model_nesdo_mmse, "With MMSE",
                                 forest_terms_mmse, forest_labels_mmse)

forest_combined <- bind_rows(forest_no_mmse, forest_with_mmse) %>%
  mutate(Model = factor(Model, levels = c("Without MMSE", "With MMSE")))

supp_mmse_panel_c <- ggplot(forest_combined, aes(x = Beta, y = Label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_lo, xmax = CI_hi, group = Model),
                width = 0.25, linewidth = 0.7, color = "#2C3E50",
                position = position_dodge(width = 0.6)) +
  geom_point(aes(color = Significant, shape = Model), size = 3.5,
             position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c("TRUE" = "#E67E22", "FALSE" = "grey60"), guide = "none") +
  scale_shape_manual(values = c("Without MMSE" = 16, "With MMSE" = 17)) +
  geom_text(aes(label = p_label, group = Model),
            vjust = -0.8, size = 2.5, color = "grey30",
            position = position_dodge(width = 0.6)) +
  labs(
    title = "A. Predictors of continuous apathy (SAS total)",
    subtitle = sprintf("Linear regression (N = %d) | Ref = no medication | Adj. R\u00b2: %.3f (without MMSE), %.3f (with MMSE)",
                       nrow(nesdo_reg),
                       summary(model_nesdo_no_mmse)$adj.r.squared,
                       summary(model_nesdo_mmse)$adj.r.squared),
    x = "Unstandardised \u03b2 (95% CI)", y = NULL,
    shape = NULL
  ) +
  shared_theme +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom")

# --- Logistic regression with MMSE ---
model_nesdo_log_no_mmse <- glm(Apathy_clin ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z,
                                data = nesdo_reg, family = binomial)
model_nesdo_log_mmse <- glm(Apathy_clin ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z + MMSE,
                             data = nesdo_reg, family = binomial)

cat("\nLogistic without MMSE:\n")
print(summary(model_nesdo_log_no_mmse)$coefficients)
cat("\nLogistic with MMSE:\n")
print(summary(model_nesdo_log_mmse)$coefficients)

build_forest_log <- function(model, model_name, terms, labels) {
  coefs <- summary(model)$coefficients
  ci <- tryCatch(confint(model), error = function(e) confint.default(model))
  valid <- terms[terms %in% rownames(coefs)]
  tibble(
    Term  = valid,
    Label = labels[valid],
    OR    = exp(coefs[valid, "Estimate"]),
    OR_lo = exp(ci[valid, 1]),
    OR_hi = exp(ci[valid, 2]),
    p_value = coefs[valid, "Pr(>|z|)"],
    Model = model_name
  ) %>%
    mutate(
      Label = factor(Label, levels = rev(forest_labels_mmse)),
      Significant = p_value < 0.05,
      p_label = case_when(
        p_value < 0.001 ~ sprintf("%.2f, p < .001", OR),
        TRUE            ~ sprintf("%.2f, p = %.3f", OR, p_value)
      )
    )
}

forest_log_no_mmse <- build_forest_log(model_nesdo_log_no_mmse, "Without MMSE",
                                       forest_terms, forest_labels)
forest_log_with_mmse <- build_forest_log(model_nesdo_log_mmse, "With MMSE",
                                         forest_terms_mmse, forest_labels_mmse)

forest_log_combined <- bind_rows(forest_log_no_mmse, forest_log_with_mmse) %>%
  mutate(Model = factor(Model, levels = c("Without MMSE", "With MMSE")))

supp_mmse_panel_d <- ggplot(forest_log_combined, aes(x = OR, y = Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = OR_lo, xmax = OR_hi, group = Model),
                width = 0.25, linewidth = 0.7, color = "#2C3E50",
                position = position_dodge(width = 0.6)) +
  geom_point(aes(color = Significant, shape = Model), size = 3.5,
             position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c("TRUE" = "#2980B9", "FALSE" = "grey60"), guide = "none") +
  scale_shape_manual(values = c("Without MMSE" = 16, "With MMSE" = 17)) +
  geom_text(aes(label = p_label, group = Model),
            vjust = -0.8, size = 2.5, color = "grey30",
            position = position_dodge(width = 0.6)) +
  labs(
    title = "B. Predictors of clinical apathy (SAS \u2265 14)",
    subtitle = sprintf("Logistic regression (N = %d) | Ref = no medication",
                       nrow(nesdo_reg)),
    x = "Odds ratio (95% CI)", y = NULL,
    shape = NULL
  ) +
  shared_theme +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "bottom")

supp_mmse_fig <- supp_mmse_panel_c + supp_mmse_panel_d +
  plot_layout(widths = c(1.2, 1)) +
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA)))

ggsave("outputs/manuscript/sfig1c_nesdo_mmse_regression.pdf", supp_mmse_fig,
       width = 12, height = 5, dpi = 300)
cat("Saved: outputs/manuscript/sfig1c_nesdo_mmse_regression.pdf\n")

# Save model comparison CSV
mmse_comparison <- tibble(
  Model = c("Without MMSE", "With MMSE"),
  N = nrow(nesdo_reg),
  Adj_R2_linear = c(summary(model_nesdo_no_mmse)$adj.r.squared,
                     summary(model_nesdo_mmse)$adj.r.squared),
  AIC_linear = c(AIC(model_nesdo_no_mmse), AIC(model_nesdo_mmse)),
  AIC_logistic = c(AIC(model_nesdo_log_no_mmse), AIC(model_nesdo_log_mmse))
)
write_csv(mmse_comparison, "outputs/g1_clinical_apathy_07_mmse_model_comparison.csv")
cat("Saved: outputs/g1_clinical_apathy_07_mmse_model_comparison.csv\n")

# ==============================================================================
# SUPPLEMENTARY: Prevalence by depression x medication (3-way)
# ==============================================================================

cat("\n=== Supplementary: Apathy by depression x medication status ===\n")

# Running mean by depression x medication (3-way)
running_dep3 <- map_dfr(age_grid, function(a) {
  in_window <- pooled_dep3 %>%
    filter(Age >= a - window_half, Age <= a + window_half)
  map_dfr(levels(pooled_dep3$Dep_med), function(grp) {
    d <- in_window %>% filter(Dep_med == grp)
    if (nrow(d) < 10) return(NULL)
    tibble(
      Age     = a,
      Group   = grp,
      N       = nrow(d),
      Mean    = mean(d$Apathy),
      SEM     = sd(d$Apathy) / sqrt(nrow(d)),
      Mean_lo = Mean - SEM,
      Mean_hi = Mean + SEM
    )
  })
})

running_dep3 <- running_dep3 %>%
  group_by(Group) %>%
  complete(Age = age_grid) %>%
  arrange(Age) %>%
  mutate(
    Mean    = approx(Age[!is.na(Mean)], Mean[!is.na(Mean)], xout = Age, rule = 1)$y,
    Mean_lo = approx(Age[!is.na(Mean_lo)], Mean_lo[!is.na(Mean_lo)], xout = Age, rule = 1)$y,
    Mean_hi = approx(Age[!is.na(Mean_hi)], Mean_hi[!is.na(Mean_hi)], xout = Age, rule = 1)$y
  ) %>%
  filter(!is.na(Mean)) %>%
  ungroup()

prev_dep3_running <- map_dfr(age_grid, function(a) {
  in_window <- pooled_dep3 %>%
    filter(Age >= a - window_half, Age <= a + window_half)
  map_dfr(levels(pooled_dep3$Dep_med), function(grp) {
    d <- in_window %>% filter(Dep_med == grp)
    if (nrow(d) < 10) return(NULL)
    n_apathy <- sum(d$Apathy >= 14)
    p <- n_apathy / nrow(d)
    se <- sqrt(p * (1 - p) / nrow(d))
    tibble(
      Age        = a,
      Group      = grp,
      N          = nrow(d),
      N_Apathy   = n_apathy,
      Prevalence = 100 * p,
      SE         = 100 * se,
      Prev_lo    = max(0, 100 * (p - se)),
      Prev_hi    = min(100, 100 * (p + se))
    )
  })
})

prev_dep3_running <- prev_dep3_running %>%
  group_by(Group) %>%
  complete(Age = age_grid) %>%
  arrange(Age) %>%
  mutate(
    Prevalence = approx(Age[!is.na(Prevalence)], Prevalence[!is.na(Prevalence)],
                        xout = Age, rule = 1)$y,
    Prev_lo    = approx(Age[!is.na(Prev_lo)], Prev_lo[!is.na(Prev_lo)],
                        xout = Age, rule = 1)$y,
    Prev_hi    = approx(Age[!is.na(Prev_hi)], Prev_hi[!is.na(Prev_hi)],
                        xout = Age, rule = 1)$y
  ) %>%
  filter(!is.na(Prevalence)) %>%
  ungroup()

dep3_colors <- c(
  "No depression"              = "#27AE60",
  "Depression, no medication"  = "#F39C12",
  "Depression, on medication"  = "#E74C3C"
)
dep3_ns <- pooled_dep3 %>% count(Dep_med) %>% deframe()
dep3_labels <- setNames(
  paste0(names(dep3_colors), " (n=",
         format(dep3_ns[names(dep3_colors)], big.mark = ","), ")"),
  names(dep3_colors)
)

# Cluster permutation for 3-way pairwise comparisons
cat("\n=== Cluster permutation for supplementary (3-way) ===\n")

# Reuse the Dep_med column name for the compute function
# We need to add a Dep_med-compatible grouping variable
comparisons_3way <- list(
  list(g1 = "Depression, on medication",  g2 = "No depression",              label = "Med vs none"),
  list(g1 = "Depression, no medication",  g2 = "No depression",              label = "No med vs none"),
  list(g1 = "Depression, on medication",  g2 = "Depression, no medication",  label = "Med vs no med")
)

set.seed(42)
sig_bars_3way <- list()

for (comp in comparisons_3way) {
  cat(sprintf("  Testing: %s vs %s...\n", comp$g1, comp$g2))
  pair_data <- pooled_dep3 %>% filter(Dep_med %in% c(comp$g1, comp$g2))
  obs_stats <- compute_age_stats(pair_data, age_grid, comp$g1, comp$g2,
                                  "Dep_med", window_half)
  obs_clusters <- find_clusters(obs_stats, alpha = cluster_alpha)

  if (nrow(obs_clusters) == 0) {
    cat(sprintf("    No clusters found for %s\n", comp$label))
    sig_bars_3way[[comp$label]] <- tibble(start = numeric(), end = numeric(),
                                           mass = numeric(), p_cluster = numeric())
    next
  }

  max_null_mass <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    perm_data <- pair_data %>% mutate(Dep_med = sample(Dep_med))
    perm_stats <- compute_age_stats(perm_data, age_grid, comp$g1, comp$g2,
                                     "Dep_med", window_half)
    perm_clusters <- find_clusters(perm_stats, alpha = cluster_alpha)
    max_null_mass[i] <- if (nrow(perm_clusters) > 0) max(perm_clusters$mass) else 0
  }

  obs_clusters <- obs_clusters %>%
    mutate(p_cluster = map_dbl(mass, ~ mean(max_null_mass >= .x)))
  cat(sprintf("    Found %d clusters, %d significant (p < 0.05)\n",
              nrow(obs_clusters), sum(obs_clusters$p_cluster < 0.05)))
  sig_bars_3way[[comp$label]] <- obs_clusters
}

sig_bar_3way_data <- bind_rows(
  lapply(names(sig_bars_3way), function(lbl) {
    sig_bars_3way[[lbl]] %>%
      filter(p_cluster < 0.05) %>%
      mutate(Comparison = lbl)
  })
)

cat(sprintf("\nTotal significant clusters (3-way): %d\n", nrow(sig_bar_3way_data)))

# Build supplementary 2-panel figure (A: mean SAS, B: prevalence)
comp3_labels <- c("Med vs none", "No med vs none", "Med vs no med")
comp3_colors <- c("Med vs none" = "#E74C3C", "No med vs none" = "#F39C12",
                   "Med vs no med" = "#8E44AD")
sig3_y_positions <- setNames(c(-4, -8, -12), comp3_labels)

# Supplementary Panel A: mean SAS by depression x medication
supp_panel_a <- ggplot(running_dep3, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Mean_lo, ymax = Mean_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Mean), linewidth = 0.9) +
  geom_hline(yintercept = 14, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  scale_color_manual(values = dep3_colors, labels = dep3_labels) +
  scale_fill_manual(values = dep3_colors, labels = dep3_labels) +
  shared_x +
  labs(
    title = "A. Mean apathy score across age by depression and medication status",
    subtitle = sprintf("5-year sliding window (\u00b12.5 yr) | Band = \u00b11 SEM | Dashed line = SAS \u2265 14 cut-off"),
    x = NULL, y = "Mean SAS total score",
    color = NULL, fill = NULL
  ) +
  shared_theme +
  theme(legend.position = "top",
        legend.text = element_text(size = 10),
        legend.key.width = unit(0.8, "cm"))

# Supplementary Panel B: prevalence by depression x medication
supp_panel_b <- ggplot(prev_dep3_running, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Prev_lo, ymax = Prev_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Prevalence), linewidth = 0.9) +
  {if (nrow(sig_bar_3way_data) > 0)
    geom_rect(data = sig_bar_3way_data,
              aes(xmin = start - age_step/2, xmax = end + age_step/2,
                  ymin = sig3_y_positions[Comparison] - 1.2,
                  ymax = sig3_y_positions[Comparison] + 1.2,
                  fill = NULL, color = NULL),
              fill = comp3_colors[sig_bar_3way_data$Comparison],
              alpha = 0.7, inherit.aes = FALSE)
  } +
  annotate("text", x = min(age_grid) + 1, y = sig3_y_positions,
           label = names(sig3_y_positions), hjust = 0, size = 2.5,
           color = comp3_colors[names(sig3_y_positions)], fontface = "bold") +
  scale_color_manual(values = dep3_colors, labels = dep3_labels) +
  scale_fill_manual(values = dep3_colors, labels = dep3_labels) +
  shared_x +
  scale_y_continuous(labels = function(x) ifelse(x >= 0, paste0(x, "%"), "")) +
  coord_cartesian(ylim = c(-15, max(prev_dep3_running$Prev_hi, na.rm = TRUE) + 5),
                  clip = "off") +
  labs(
    title = "B. Apathy prevalence across age by depression and medication status",
    subtitle = sprintf("Clinical apathy = SAS \u2265 14 | 5-year sliding window | Band = \u00b11 SE | Bars = cluster-corrected p < .05 (%d permutations)",
                       n_perm),
    x = "Age (years)", y = "Prevalence of clinical apathy",
    color = NULL, fill = NULL
  ) +
  shared_theme +
  theme(legend.position = "none",
        plot.margin = margin(5, 10, 5, 10))

supp_combined <- supp_panel_a / supp_panel_b +
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA)))

ggsave("outputs/manuscript/sfig1d_prevalence_by_medication.pdf", supp_combined,
       width = 14, height = 12, dpi = 300)
cat("Saved: outputs/manuscript/sfig1d_prevalence_by_medication.pdf\n")

# ==============================================================================
# SAVE SUPPORTING DATA
# ==============================================================================

write_csv(running, "outputs/g1_clinical_apathy_01_running_mean_data.csv")
cat("Saved: outputs/g1_clinical_apathy_01_running_mean_data.csv\n")

write_csv(prev_dep3_running,
          "outputs/g1_clinical_apathy_02_prevalence_by_depression_medication.csv")
cat("Saved: outputs/g1_clinical_apathy_02_prevalence_by_depression_medication.csv\n")

# ==============================================================================
# STATISTICAL TESTS (Table 3)
# ==============================================================================

cat("\n=== Statistical tests for Table 3 ===\n")

# Chi-square: depression x clinical apathy
dep_apathy_table <- table(
  Depression = pooled_dep2$Depression,
  Apathy = pooled_dep2$Apathy >= 14
)
chi_test <- chisq.test(dep_apathy_table)

# Unadjusted OR
dep_apathy_glm0 <- glm(I(Apathy >= 14) ~ Depression,
                         data = pooled_dep2, family = binomial)
or_unadj <- exp(coef(dep_apathy_glm0)["DepressionDepression"])
or_unadj_ci <- exp(confint.default(dep_apathy_glm0)["DepressionDepression", ])

# Age-adjusted OR
dep_apathy_glm1 <- glm(I(Apathy >= 14) ~ Depression + Age,
                         data = pooled_dep2, family = binomial)
or_adj <- exp(coef(dep_apathy_glm1)["DepressionDepression"])
or_adj_ci <- exp(confint.default(dep_apathy_glm1)["DepressionDepression", ])

# Depression x Age interaction
dep_apathy_int <- glm(I(Apathy >= 14) ~ Depression * Age,
                       data = pooled_dep2, family = binomial)
int_coefs <- summary(dep_apathy_int)$coefficients

stat_tests <- tibble(
  Test = c("Chi-square", "Unadjusted OR", "Age-adjusted OR",
           "Interaction: Depression", "Interaction: Age", "Interaction: Depression x Age"),
  Statistic = c(
    sprintf("X2 = %.2f", chi_test$statistic),
    sprintf("OR = %.2f [%.2f, %.2f]", or_unadj, or_unadj_ci[1], or_unadj_ci[2]),
    sprintf("OR = %.2f [%.2f, %.2f]", or_adj, or_adj_ci[1], or_adj_ci[2]),
    sprintf("b = %.3f", int_coefs["DepressionDepression", "Estimate"]),
    sprintf("b = %.4f", int_coefs["Age", "Estimate"]),
    sprintf("b = %.4f", int_coefs["DepressionDepression:Age", "Estimate"])
  ),
  p_value = c(
    chi_test$p.value,
    summary(dep_apathy_glm0)$coefficients["DepressionDepression", "Pr(>|z|)"],
    summary(dep_apathy_glm1)$coefficients["DepressionDepression", "Pr(>|z|)"],
    int_coefs["DepressionDepression", "Pr(>|z|)"],
    int_coefs["Age", "Pr(>|z|)"],
    int_coefs["DepressionDepression:Age", "Pr(>|z|)"]
  )
)

write_csv(stat_tests, "outputs/g1_clinical_apathy_06_statistical_tests.csv")
cat("Saved: outputs/g1_clinical_apathy_06_statistical_tests.csv\n")

# ==============================================================================
# APATHY × DEPRESSION vs APATHY × ANXIETY: SCALE vs FACTOR CORRELATIONS
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("APATHY-DEPRESSION vs APATHY-ANXIETY CORRELATION COMPARISON\n")
cat(rep("=", 70), "\n", sep = "")

# Steiger's z-test for comparing two dependent correlations
# (r_jk vs r_jh where j = apathy, k = depression, h = anxiety)
steiger_z <- function(r_jk, r_jh, r_kh, n) {
  # Meng, Rosenthal & Rubin (1992) formula
  r_bar <- (r_jk + r_jh) / 2
  f <- (1 - r_kh) / (2 * (1 - r_bar^2))
  h <- (1 - f * r_bar^2) / (1 - r_bar^2)
  z_num <- (r_jk - r_jh) * sqrt((n - 3) * (1 + r_kh))
  z_den <- sqrt(2 * (1 - r_jk^2 - r_jh^2 - r_kh^2 + 2 * r_jk * r_jh * r_kh) * h + 0.0001)
  z <- z_num / z_den
  p <- 2 * pnorm(-abs(z))
  list(z = z, p = p)
}

# --- Part 1: Scale-level correlations (both cohorts) -------------------------

cat("\n--- Part 1: Scale-level correlations ---\n")

# Load continuous totals
nesda_scales <- nesda_e %>%
  transmute(
    Cohort = "NESDA",
    SAS = clean(eassscal),
    IDS = clean(eids),
    BAI = clean(ebaiscal)
  )

nesdo_scales <- nesdo_a %>%
  transmute(
    Cohort = "NESDO",
    SAS = clean(aAssscal),
    IDS = clean(aids_total),
    BAI = clean(abaiscal)
  )

scale_data <- bind_rows(nesda_scales, nesdo_scales) %>%
  filter(!is.na(SAS), !is.na(IDS), !is.na(BAI))

scale_results <- list()
for (coh in c("NESDA", "NESDO", "Pooled")) {
  d <- if (coh == "Pooled") scale_data else scale_data %>% filter(Cohort == coh)
  n <- nrow(d)
  r_sas_ids <- cor(d$SAS, d$IDS, use = "complete.obs")
  r_sas_bai <- cor(d$SAS, d$BAI, use = "complete.obs")
  r_ids_bai <- cor(d$IDS, d$BAI, use = "complete.obs")
  st <- steiger_z(r_sas_ids, r_sas_bai, r_ids_bai, n)

  scale_results[[coh]] <- tibble(
    Cohort = coh,
    Level = "Scale totals",
    N = n,
    r_SAS_IDS = r_sas_ids,
    r_SAS_BAI = r_sas_bai,
    r_IDS_BAI = r_ids_bai,
    Difference = r_sas_ids - r_sas_bai,
    Steiger_z = st$z,
    Steiger_p = st$p
  )

  cat(sprintf("  %s (n=%d): r(SAS,IDS) = %.3f, r(SAS,BAI) = %.3f, diff = %.3f, z = %.2f, p = %.4f\n",
              coh, n, r_sas_ids, r_sas_bai, r_sas_ids - r_sas_bai, st$z, st$p))
}

# --- Part 2: Factor-level correlations (NESDO only - has item data) ----------

cat("\n--- Part 2: Factor-level correlations (NESDO only) ---\n")

# Factor definitions (from the EFA)
factor_items <- list(
  F1  = c("IDS05", "IDS06", "IDS07", "IDS08", "IDS10", "IDS13", "IDS14",
           "IDS15", "IDS16", "IDS17", "IDS19", "IDS21", "IDS22", "IDS25", "IDS27"),
  F2  = c("BAI04", "BAI05", "BAI09", "BAI10", "BAI14", "BAI16", "BAI17"),
  F3  = c("BAI01", "BAI03", "BAI08", "BAI12", "BAI13"),
  F4  = c("AS03", "AS08", "IDS04", "IDS18", "IDS28"),
  F5  = c("BAI02", "BAI07", "BAI18", "BAI20", "BAI21"),
  F6  = c("AS09", "AS10", "AS11", "AS12", "AS13", "AS14"),
  F7  = c("BAI06", "BAI11", "BAI15", "BAI19"),
  F8  = c("AS01", "AS02", "AS06"),
  F9  = c("AS04", "AS05", "AS07"),
  F10 = c("IDS01", "IDS02", "IDS03")
)

factor_labels <- c(
  F1  = "F1: IDS low mood",
  F2  = "F2: BAI fear",
  F3  = "F3: BAI tremor",
  F4  = "F4: Fatigue (shared)",
  F5  = "F5: BAI autonomic",
  F6  = "F6: SAS indifference & inertia",
  F7  = "F7: BAI dizziness",
  F8  = "F8: SAS cognitive apathy",
  F9  = "F9: SAS behavioural apathy",
  F10 = "F10: Somatic/sleep (shared)"
)

# Prepare NESDO item data with standard names
nesdo_items <- nesdo_a %>%
  select(pident, matches("^AAss\\d{2}$"), matches("^ABai\\d{2}$"),
         matches("^aids\\d{2}$"))

# Rename to standard names
rename_map <- c()
for (i in 1:14) rename_map[sprintf("AAss%02d", i)] <- sprintf("AS%02d", i)
for (i in 1:21) rename_map[sprintf("ABai%02d", i)] <- sprintf("BAI%02d", i)
ids_nums <- c(1:8, 10:28)
for (i in seq_along(ids_nums)) rename_map[sprintf("aids%02d", ids_nums[i])] <- sprintf("IDS%02d", ids_nums[i])

for (old_name in names(rename_map)) {
  if (old_name %in% names(nesdo_items)) {
    names(nesdo_items)[names(nesdo_items) == old_name] <- rename_map[old_name]
  }
}

# Clean negative values
nesdo_items <- nesdo_items %>%
  mutate(across(-pident, ~ ifelse(. < 0, NA, .)))

# Compute factor scores (mean of items)
factor_scores <- tibble(pident = nesdo_items$pident)
for (f in names(factor_items)) {
  avail <- factor_items[[f]][factor_items[[f]] %in% names(nesdo_items)]
  if (length(avail) > 0) {
    factor_scores[[f]] <- rowMeans(nesdo_items[, avail, drop = FALSE], na.rm = TRUE)
  }
}

# Define factor groups
apathy_factors <- c("F6", "F8", "F9")
depression_factors <- c("F1")
anxiety_factors <- c("F2", "F3", "F5", "F7")
shared_factors <- c("F4", "F10")

# Compute composite scores per domain (mean of factor means)
factor_scores$Apathy_composite <- rowMeans(factor_scores[, apathy_factors], na.rm = TRUE)
factor_scores$Depression_composite <- factor_scores$F1
factor_scores$Anxiety_composite <- rowMeans(factor_scores[, anxiety_factors], na.rm = TRUE)

fs_complete <- factor_scores %>%
  filter(!is.na(Apathy_composite), !is.na(Depression_composite), !is.na(Anxiety_composite))

n_fs <- nrow(fs_complete)
r_ap_dep <- cor(fs_complete$Apathy_composite, fs_complete$Depression_composite, use = "complete.obs")
r_ap_anx <- cor(fs_complete$Apathy_composite, fs_complete$Anxiety_composite, use = "complete.obs")
r_dep_anx <- cor(fs_complete$Depression_composite, fs_complete$Anxiety_composite, use = "complete.obs")
st_factor <- steiger_z(r_ap_dep, r_ap_anx, r_dep_anx, n_fs)

cat(sprintf("  Factor composites (n=%d):\n", n_fs))
cat(sprintf("    r(Apathy, Depression F1) = %.3f\n", r_ap_dep))
cat(sprintf("    r(Apathy, Anxiety F2+F3+F5+F7) = %.3f\n", r_ap_anx))
cat(sprintf("    Difference = %.3f, Steiger z = %.2f, p = %.4f\n",
            r_ap_dep - r_ap_anx, st_factor$z, st_factor$p))

# Individual factor correlations with each apathy factor
cat("\n  Individual factor-pair correlations:\n")
factor_pair_results <- list()
for (ap_f in apathy_factors) {
  for (other_f in c(depression_factors, anxiety_factors, shared_factors)) {
    if (ap_f %in% names(fs_complete) && other_f %in% names(fs_complete)) {
      r <- cor(fs_complete[[ap_f]], fs_complete[[other_f]], use = "complete.obs")
      domain <- case_when(
        other_f %in% depression_factors ~ "Depression",
        other_f %in% anxiety_factors    ~ "Anxiety",
        TRUE                            ~ "Shared"
      )
      factor_pair_results[[paste(ap_f, other_f, sep = "_")]] <- tibble(
        Apathy_factor = paste0(ap_f, ": ", factor_labels[ap_f]),
        Other_factor = paste0(other_f, ": ", factor_labels[other_f]),
        Domain = domain,
        r = r,
        N = n_fs
      )
    }
  }
}
factor_pair_df <- bind_rows(factor_pair_results)
cat(sprintf("  %d factor pairs computed\n", nrow(factor_pair_df)))

# --- Compile all results into a single table --------------------------------

comparison_table <- bind_rows(
  bind_rows(scale_results),
  tibble(
    Cohort = "NESDO",
    Level = "Factor composites",
    N = n_fs,
    r_SAS_IDS = r_ap_dep,
    r_SAS_BAI = r_ap_anx,
    r_IDS_BAI = r_dep_anx,
    Difference = r_ap_dep - r_ap_anx,
    Steiger_z = st_factor$z,
    Steiger_p = st_factor$p
  )
)

write_csv(comparison_table, "outputs/g1_clinical_apathy_08_scale_vs_factor_correlations.csv")
cat("\nSaved: outputs/g1_clinical_apathy_08_scale_vs_factor_correlations.csv\n")

write_csv(factor_pair_df, "outputs/g1_clinical_apathy_09_factor_pair_correlations.csv")
cat("Saved: outputs/g1_clinical_apathy_09_factor_pair_correlations.csv\n")

# --- Visualization: comparison figure ----------------------------------------

cat("\n--- Creating comparison figure ---\n")

# --- Panel A: Spearman rho bar chart (Pedersen 5-domain × IDS/BAI) -----------

# Pedersen et al. (2012) SAS 5-domain classification
pedersen_domains <- list(
  Indifference = c(10, 13),
  Cognitive   = c(1, 2, 6, 11),
  Behavioural = c(4, 5, 8, 9),
  Motivation  = c(7, 12),
  Insight     = c(3, 14)
)

# Helper: compute Pedersen subscale scores from item data
compute_pedersen_scores <- function(df, prefix) {
  scores <- tibble(.rows = nrow(df))
  for (dom in names(pedersen_domains)) {
    items <- sprintf("%s%02d", prefix, pedersen_domains[[dom]])
    avail <- items[items %in% names(df)]
    if (length(avail) > 0) {
      item_data <- df[, avail, drop = FALSE] %>%
        mutate(across(everything(), ~ ifelse(as.numeric(.) < 0, NA, as.numeric(.))))
      scores[[dom]] <- rowMeans(item_data, na.rm = TRUE)
    }
  }
  scores
}

# Compute Pedersen scores for NESDO
nesdo_ped <- compute_pedersen_scores(nesdo_a, "AAss")
nesdo_corr <- bind_cols(nesdo_ped, nesdo_a %>% transmute(
  pident = pident,
  SAS_total = clean(aAssscal),
  IDS_total = clean(aids_total),
  BAI_total = clean(abaiscal)
)) %>% filter(!is.na(SAS_total), !is.na(IDS_total), !is.na(BAI_total))

# Compute Pedersen scores for NESDA
nesda_ped <- compute_pedersen_scores(nesda_e, "eass")
nesda_corr <- bind_cols(nesda_ped, nesda_e %>% transmute(
  pident = pident,
  SAS_total = clean(eassscal),
  IDS_total = clean(eids),
  BAI_total = clean(ebaiscal)
)) %>% filter(!is.na(SAS_total), !is.na(IDS_total), !is.na(BAI_total))

# Pool Pedersen scores with covariates for partial correlations
# Join nesdo_corr and nesda_corr with pooled to get AD_use, Age, Edu_z
pooled_ped <- bind_rows(
  nesdo_corr %>% mutate(Cohort = "NESDO"),
  nesda_corr %>% mutate(Cohort = "NESDA")
) %>%
  inner_join(pooled %>% select(pident, AD_use, Age, Edu_z), by = "pident") %>%
  filter(!is.na(AD_use), !is.na(Age), !is.na(Edu_z))

pooled_ped$Med_group <- ifelse(pooled_ped$AD_use == 1,
                               "On antidepressant", "Not on antidepressant")

cat(sprintf("\nPooled Pedersen data: N=%d (on med: %d, not on med: %d)\n",
    nrow(pooled_ped),
    sum(pooled_ped$AD_use == 1), sum(pooled_ped$AD_use == 0)))

# Partial Spearman rho: rank variables then partial correlation via residuals
partial_spearman <- function(x, y, covariates) {
  # x, y = vectors; covariates = data.frame of covariates
  complete <- complete.cases(x, y, covariates)
  x <- x[complete]; y <- y[complete]; covariates <- covariates[complete, , drop = FALSE]
  n <- length(x)
  if (n < 10) return(list(rho = NA_real_, p = NA_real_, n = n))
  # Rank transform
  rx <- rank(x); ry <- rank(y)
  rc <- as.data.frame(lapply(covariates, rank))
  # Residualise ranks
  rx_res <- residuals(lm(rx ~ ., data = rc))
  ry_res <- residuals(lm(ry ~ ., data = rc))
  rho <- cor(rx_res, ry_res)
  # t-test for significance
  df <- n - 2 - ncol(covariates)
  t_stat <- rho * sqrt(df / (1 - rho^2))
  p_val <- 2 * pt(abs(t_stat), df, lower.tail = FALSE)
  list(rho = rho, p = p_val, n = n)
}

# Build bar chart data: partial rho, split by antidepressant use
apathy_levels <- c("SAS total", "Indifference", "Cognitive", "Behavioural", "Motivation", "Insight")
bar_rows <- list()

for (med_grp in c("Not on antidepressant", "On antidepressant")) {
  d <- pooled_ped %>% filter(Med_group == med_grp)
  for (ap in list(
    list(name = "SAS total",   col = "SAS_total"),
    list(name = "Indifference", col = "Indifference"),
    list(name = "Cognitive",   col = "Cognitive"),
    list(name = "Behavioural", col = "Behavioural"),
    list(name = "Motivation",  col = "Motivation"),
    list(name = "Insight",     col = "Insight")
  )) {
    # Partial rho(apathy, IDS) controlling for BAI, age, education
    res_ids <- partial_spearman(d[[ap$col]], d$IDS_total,
                                d[, c("BAI_total", "Age", "Edu_z")])
    # Partial rho(apathy, BAI) controlling for IDS, age, education
    res_bai <- partial_spearman(d[[ap$col]], d$BAI_total,
                                d[, c("IDS_total", "Age", "Edu_z")])
    bar_rows[[length(bar_rows) + 1]] <- tibble(
      Med_group = med_grp, Apathy_measure = ap$name,
      rho_IDS = res_ids$rho, p_IDS = res_ids$p,
      rho_BAI = res_bai$rho, p_BAI = res_bai$p,
      N = res_ids$n
    )
  }
}

bar_data <- bind_rows(bar_rows) %>%
  mutate(
    Apathy_measure = factor(Apathy_measure, levels = apathy_levels),
    Med_group = factor(Med_group, levels = c("Not on antidepressant", "On antidepressant"))
  )

cat("\nPanel A bar data (partial Spearman \u03c1, Pedersen 5-domain):\n")
print(as.data.frame(bar_data))

# Pivot for plotting
bar_long <- bar_data %>%
  pivot_longer(cols = c(rho_IDS, rho_BAI), names_to = "Scale", values_to = "rho") %>%
  mutate(
    p_val = ifelse(Scale == "rho_IDS", p_IDS, p_BAI),
    Domain = ifelse(Scale == "rho_IDS", "Depression (IDS)", "Anxiety (BAI)"),
    sig_label = ifelse(p_val < 0.001, "***",
                ifelse(p_val < 0.01, "**",
                ifelse(p_val < 0.05, "*", "")))
  )

# Color palette: match Venn diagram
fill_vals <- c("Depression (IDS)" = "#21b0fe", "Anxiety (BAI)" = "#e63946")

p_scale <- ggplot(bar_long,
                  aes(x = Apathy_measure, y = rho, fill = Domain)) +
  geom_col(position = position_dodge(0.75), width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", rho)),
            position = position_dodge(0.75), vjust = -0.5, size = 2.3) +
  geom_text(aes(label = sig_label,
                y = ifelse(rho >= 0, rho + 0.06, rho - 0.04)),
            position = position_dodge(0.75), size = 3.5, color = "black",
            show.legend = FALSE) +
  scale_fill_manual(values = fill_vals, guide = guide_legend(nrow = 1)) +
  scale_y_continuous(limits = c(-0.25, 0.55), breaks = seq(-0.2, 0.5, 0.1)) +
  geom_hline(yintercept = 0, linetype = "solid", color = "grey70", linewidth = 0.3) +
  facet_grid(~ Med_group) +
  labs(
    title = "A. Apathy-depression vs apathy-anxiety (pooled, partial \u03c1)",
    subtitle = "Controlling for age, education, and the other scale | Pedersen et al. (2012)",
    y = "Partial Spearman \u03c1", x = NULL, fill = NULL
  ) +
  shared_theme +
  theme(legend.position = "inside",
        legend.position.inside = c(0.02, 0.02),
        legend.justification = c(0, 0),
        legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.4, "cm"),
        strip.text = element_text(face = "bold", size = 11),
        axis.text.x = element_text(size = 9, angle = 25, hjust = 1),
        plot.caption = element_text(size = 7.5, color = "grey40", hjust = 0,
                                     lineheight = 1.2, margin = margin(t = 6))) +
  labs(caption = paste0(
    "Partial Spearman \u03c1: rank-transform both variables and covariates, ",
    "residualise ranks via OLS,\nthen correlate residuals. ",
    "Significance via t = \u03c1\u00b7\u221a(df/(1\u2212\u03c1\u00b2)), ",
    "df = N \u2212 2 \u2212 k. *** p < .001, ** p < .01, * p < .05."))

# --- Panel B/C: Pedersen apathy domains × EFA depression/anxiety factors -----

# Apathy domains (y-axis): Pedersen 5-domain subscales
# Depression/anxiety domains (x-axis): EFA 10-factor non-apathy factors

# Domain labels for column grouping (text only, no colour strip)
domain_fill <- c("Depression" = "#21b0fe", "Anxiety" = "#e63946", "Mixed" = "#808080")

ped_y_labels <- c(
  "Indifference" = "Indifference (AS10, AS13)",
  "Cognitive"   = "Cognitive (AS01, 02, 06, 11)",
  "Behavioural" = "Behavioural (AS04, 05, 08, 09)",
  "Motivation"  = "Motivation (AS07, 12)",
  "Insight"     = "Insight (AS03, 14)"
)
ped_y_order <- c("Insight", "Motivation", "Behavioural", "Cognitive", "Indifference")

other_x_labels <- c(
  "F1"  = "Low mood\n(F1)",
  "F2"  = "Fear\n(F2)",
  "F3"  = "Tremor\n(F3)",
  "F5"  = "Autonomic\n(F5)",
  "F7"  = "Dizziness\n(F7)",
  "F4"  = "Fatigue\n(F4)",
  "F10" = "Somatic/\nsleep (F10)"
)

x_factor_domain <- c(
  "F1" = "Depression", "F2" = "Anxiety", "F3" = "Anxiety",
  "F5" = "Anxiety", "F7" = "Anxiety", "F4" = "Mixed", "F10" = "Mixed"
)
x_order <- c("F1", "F2", "F3", "F5", "F7", "F4", "F10")

# --- NESDO heatmap ---
# Join Pedersen scores with EFA factor scores by pident
nesdo_merged <- inner_join(nesdo_corr, factor_scores, by = "pident")

nesdo_heat_rows <- list()
for (ped_dom in names(pedersen_domains)) {
  for (of in c(depression_factors, anxiety_factors, shared_factors)) {
    r_val <- cor(nesdo_merged[[ped_dom]], nesdo_merged[[of]],
                 method = "spearman", use = "complete.obs")
    nesdo_heat_rows[[length(nesdo_heat_rows) + 1]] <- tibble(
      Apathy_domain = ped_dom, Other_short = of, r = r_val
    )
  }
}
nesdo_heat_df <- bind_rows(nesdo_heat_rows)
nesdo_heat_df$Apathy_label <- ped_y_labels[nesdo_heat_df$Apathy_domain]
nesdo_heat_df$Other_label <- other_x_labels[nesdo_heat_df$Other_short]
nesdo_heat_df$Apathy_label <- factor(nesdo_heat_df$Apathy_label,
  levels = ped_y_labels[ped_y_order])
nesdo_heat_df$Other_label <- factor(nesdo_heat_df$Other_label,
  levels = other_x_labels[x_order])
nesdo_heat_df$domain <- x_factor_domain[nesdo_heat_df$Other_short]

cat("\nNESDO Pedersen × EFA correlations:\n")
print(as.data.frame(nesdo_heat_df %>% select(Apathy_domain, Other_short, r)))

# Shared colour scale limits for both heatmaps
heat_r_range <- c(-0.2, 0.6)

p_nesdo_heat <- ggplot(nesdo_heat_df,
                       aes(x = Other_label, y = Apathy_label)) +
  geom_tile(aes(fill = r), color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", r),
                color = ifelse(abs(r) > 0.45, "white", "black")),
            size = 3.2, fontface = "bold", show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0, limits = heat_r_range, oob = scales::squish,
                       name = "Spearman \u03c1") +
  labs(title = "B. NESDO: apathy domains vs depression/anxiety factors",
       subtitle = "Zero-order Spearman \u03c1",
       x = NULL, y = NULL) +
  shared_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 7),
        panel.grid = element_blank(),
        legend.position = "none",
        plot.margin = margin(5, 10, 0, 10))

# --- NESDA heatmap ---
# Compute all 10 EFA factor scores for NESDA
nesda_items <- nesda_e %>%
  select(pident, matches("^eass\\d{2}$"), matches("^ebai\\d{2}$"),
         matches("^eids\\d{2}$"))

nesda_rename_map <- c()
for (i in 1:14) nesda_rename_map[sprintf("eass%02d", i)] <- sprintf("AS%02d", i)
for (i in 1:21) nesda_rename_map[sprintf("ebai%02d", i)] <- sprintf("BAI%02d", i)
ids_nums <- c(1:8, 10:28)
for (i in seq_along(ids_nums)) nesda_rename_map[sprintf("eids%02d", ids_nums[i])] <- sprintf("IDS%02d", ids_nums[i])

for (old_name in names(nesda_rename_map)) {
  if (old_name %in% names(nesda_items)) {
    names(nesda_items)[names(nesda_items) == old_name] <- nesda_rename_map[old_name]
  }
}
nesda_items <- nesda_items %>%
  mutate(across(-pident, ~ ifelse(. < 0, NA, .)))

nesda_efa_scores <- tibble(pident = nesda_items$pident)
for (f in names(factor_items)) {
  avail <- factor_items[[f]][factor_items[[f]] %in% names(nesda_items)]
  if (length(avail) > 0) {
    nesda_efa_scores[[f]] <- rowMeans(nesda_items[, avail, drop = FALSE], na.rm = TRUE)
  }
}

# Join Pedersen scores with EFA factor scores for NESDA
nesda_merged <- inner_join(nesda_corr, nesda_efa_scores, by = "pident")

nesda_heat_rows <- list()
for (ped_dom in names(pedersen_domains)) {
  for (of in c(depression_factors, anxiety_factors, shared_factors)) {
    r_val <- cor(nesda_merged[[ped_dom]], nesda_merged[[of]],
                 method = "spearman", use = "complete.obs")
    nesda_heat_rows[[length(nesda_heat_rows) + 1]] <- tibble(
      Apathy_domain = ped_dom, Other_short = of, r = r_val
    )
  }
}
nesda_heat_df <- bind_rows(nesda_heat_rows)
nesda_heat_df$Apathy_label <- ped_y_labels[nesda_heat_df$Apathy_domain]
nesda_heat_df$Other_label <- other_x_labels[nesda_heat_df$Other_short]
nesda_heat_df$Apathy_label <- factor(nesda_heat_df$Apathy_label,
  levels = ped_y_labels[ped_y_order])
nesda_heat_df$Other_label <- factor(nesda_heat_df$Other_label,
  levels = other_x_labels[x_order])
nesda_heat_df$domain <- x_factor_domain[nesda_heat_df$Other_short]

cat("\nNESDA Pedersen × EFA correlations:\n")
print(as.data.frame(nesda_heat_df %>% select(Apathy_domain, Other_short, r)))

p_nesda_heat <- ggplot(nesda_heat_df,
                       aes(x = Other_label, y = Apathy_label)) +
  geom_tile(aes(fill = r), color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", r),
                color = ifelse(abs(r) > 0.45, "white", "black")),
            size = 3.2, fontface = "bold", show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0, limits = heat_r_range, oob = scales::squish,
                       name = "Spearman \u03c1") +
  labs(title = "C. NESDA: apathy domains vs depression/anxiety factors",
       subtitle = "Same EFA item assignments applied to NESDA Wave E",
       x = NULL, y = NULL) +
  shared_theme +
  theme(axis.text.x = element_text(size = 7, lineheight = 0.9),
        axis.text.y = element_text(size = 7),
        panel.grid = element_blank(),
        legend.position = "bottom",
        legend.key.width = unit(1.5, "cm"),
        legend.key.height = unit(0.3, "cm"),
        plot.margin = margin(0, 10, 5, 10)) +
  coord_cartesian(clip = "off")

# --- Combine: Panel A left, Panels B+C stacked right ---
p_heat_stack <- p_nesdo_heat / p_nesda_heat +
  plot_layout(heights = c(1, 1))

comparison_fig <- p_scale | p_heat_stack
comparison_fig <- comparison_fig +
  plot_layout(widths = c(1.2, 1)) +
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA)))

ggsave("outputs/g1_clinical_apathy_fig2_scale_vs_factor_correlations.pdf", comparison_fig,
       width = 15, height = 5, dpi = 300)
cat("Saved: outputs/g1_clinical_apathy_fig2_scale_vs_factor_correlations.pdf\n")
