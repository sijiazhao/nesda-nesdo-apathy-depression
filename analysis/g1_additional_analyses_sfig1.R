library(tidyverse)
library(patchwork)
dir.create("outputs/manuscript", recursive = TRUE, showWarnings = FALSE)

clean <- function(x) ifelse(x < 0, NA, x)

# ============================================================================
# LOAD DATA
# ============================================================================

nesdo <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
nesda <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv", show_col_types = FALSE)
nesda_demo <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv", show_col_types = FALSE)

# Build pooled dataset
nesdo_d <- nesdo %>% transmute(
  pident, Cohort = "NESDO",
  Apathy = clean(aAssscal), IDS_sev = clean(aidssev), BAI_sev = clean(abaisev),
  Age = clean(age), Edu_raw = as.numeric(clean(Opleidin)),
  SSRI = clean(SSRI), Other_AD = clean(other_antidepressant_fr),
  Benzo = clean(benzo),
  MMSE = clean(ammsescal)
)

nesda_d <- nesda %>% transmute(
  pident, Cohort = "NESDA",
  Apathy = clean(eassscal), IDS_sev = clean(eidssev), BAI_sev = clean(ebaisev),
  SSRI = clean(essri), Other_AD = clean(eother_ad_fr), Benzo = clean(ebenzo_fr)
) %>% left_join(nesda_demo %>% transmute(pident, Age = clean(Age), Edu_raw = as.numeric(clean(aeducat))),
                by = "pident") %>%
  mutate(MMSE = NA_real_)

pooled <- bind_rows(nesdo_d, nesda_d) %>%
  filter(!is.na(Apathy), !is.na(Age)) %>%
  group_by(Cohort) %>%
  mutate(Edu_z = (Edu_raw - mean(Edu_raw, na.rm = TRUE)) / sd(Edu_raw, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    Depression = ifelse(!is.na(IDS_sev) & IDS_sev >= 2, "Depression", "No depression"),
    Depression = factor(Depression, levels = c("Depression", "No depression")),
    Apathy_clin = as.integer(Apathy >= 14),
    Med_group = case_when(
      !is.na(SSRI) & SSRI > 0 ~ "SSRI",
      !is.na(Other_AD) & Other_AD > 0 ~ "Non-SSRI antidepressant",
      !is.na(Benzo) & Benzo > 0 ~ "Benzodiazepine",
      TRUE ~ "No medication"
    ),
    Med_group = factor(Med_group, levels = c("No medication", "SSRI", "Non-SSRI antidepressant", "Benzodiazepine"))
  )

cat(sprintf("Pooled: N = %d (NESDA: %d, NESDO: %d)\n",
    nrow(pooled), sum(pooled$Cohort == "NESDA"), sum(pooled$Cohort == "NESDO")))

# ============================================================================
# SHARED THEME (bigger fonts)
# ============================================================================

shared_theme <- theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "grey40"),
    axis.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    plot.background = element_rect(fill = "white", color = NA)
  )

dep_colors <- c("Depression" = "#E64B35", "No depression" = "#2ca02c")

# ============================================================================
# PANEL A: Running mean SAS by depression status
# ============================================================================

age_grid <- seq(floor(min(pooled$Age)), ceiling(max(pooled$Age)), by = 0.5)
window_half <- 2.5

running_dep <- map_dfr(age_grid, function(a) {
  in_w <- pooled %>% filter(Age >= a - window_half, Age <= a + window_half, !is.na(Depression))
  map_dfr(c("Depression", "No depression"), function(grp) {
    d <- in_w %>% filter(Depression == grp)
    if (nrow(d) < 10) return(NULL)
    tibble(Age = a, Group = grp, N = nrow(d),
           Mean = mean(d$Apathy), SEM = sd(d$Apathy) / sqrt(nrow(d)),
           Mean_lo = Mean - SEM, Mean_hi = Mean + SEM)
  })
})

n_dep <- sum(pooled$Depression == "Depression", na.rm = TRUE)
n_nodep <- sum(pooled$Depression == "No depression", na.rm = TRUE)
dep_labels <- c("Depression" = sprintf("Depression (n=%s)", format(n_dep, big.mark = ",")),
                "No depression" = sprintf("No depression (n=%s)", format(n_nodep, big.mark = ",")))

panel_a <- ggplot(running_dep, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Mean_lo, ymax = Mean_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Mean), linewidth = 0.9) +
  geom_hline(yintercept = 14, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  scale_color_manual(values = dep_colors, labels = dep_labels) +
  scale_fill_manual(values = dep_colors, guide = "none") +
  labs(title = NULL, x = "Age (years)", y = "Mean SAS total score", color = NULL) +
  guides(color = guide_legend(override.aes = list(linewidth = 2))) +
  shared_theme +
  theme(legend.position = "top")

# ============================================================================
# PANEL B: Logistic regression ORs (pooled)
# ============================================================================

pooled_reg <- pooled %>% filter(!is.na(IDS_sev), !is.na(BAI_sev), !is.na(Edu_z))

model_log <- glm(Apathy_clin ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z,
                 data = pooled_reg, family = binomial)

forest_terms <- c("IDS_sev", "BAI_sev", "Age", "Edu_z",
                   "Med_groupSSRI", "Med_groupNon-SSRI antidepressant", "Med_groupBenzodiazepine")
forest_labels <- c("IDS_sev" = "Depression (IDS)",
                    "BAI_sev" = "Anxiety (BAI)",
                    "Age" = "Age",
                    "Edu_z" = "Education",
                    "Med_groupSSRI" = "SSRI",
                    "Med_groupNon-SSRI antidepressant" = "Non-SSRI antidep.",
                    "Med_groupBenzodiazepine" = "Benzodiazepine")

coefs <- summary(model_log)$coefficients
ci <- tryCatch(confint(model_log), error = function(e) confint.default(model_log))
valid <- forest_terms[forest_terms %in% rownames(coefs)]

forest_b <- tibble(
  Term = valid, Label = forest_labels[valid],
  OR = exp(coefs[valid, "Estimate"]),
  OR_lo = exp(ci[valid, 1]), OR_hi = exp(ci[valid, 2]),
  p_value = coefs[valid, "Pr(>|z|)"]
) %>% mutate(
  Label = factor(Label, levels = rev(forest_labels)),
  Significant = p_value < 0.05,
  p_label = ifelse(p_value < 0.001, sprintf("%.2f, p < .001", OR),
                   sprintf("%.2f, p = %.3f", OR, p_value))
)

panel_b <- ggplot(forest_b, aes(x = OR, y = Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = OR_lo, xmax = OR_hi), width = 0.25, linewidth = 0.7, color = "#2C3E50") +
  geom_point(aes(color = Significant), size = 3.5) +
  scale_color_manual(values = c("TRUE" = "#2980B9", "FALSE" = "grey60"), guide = "none") +
  geom_text(aes(label = p_label), vjust = -0.8, size = 3.2, color = "grey30") +
  labs(title = NULL, subtitle = NULL,
       x = "Odds ratio (95% CI)", y = NULL) +
  shared_theme

# ============================================================================
# PANELS C-D: NESDO MMSE sensitivity (linear + logistic)
# ============================================================================

nesdo_reg <- pooled_reg %>% filter(Cohort == "NESDO", !is.na(MMSE))
cat(sprintf("NESDO with MMSE: N = %d\n", nrow(nesdo_reg)))

forest_terms_mmse <- c(forest_terms, "MMSE")
forest_labels_mmse <- c(forest_labels, "MMSE" = "MMSE")

build_forest_lin <- function(model, model_name) {
  coefs <- summary(model)$coefficients
  ci <- confint(model)
  valid <- forest_terms_mmse[forest_terms_mmse %in% rownames(coefs)]
  tibble(Term = valid, Label = forest_labels_mmse[valid],
         Beta = coefs[valid, "Estimate"], CI_lo = ci[valid, 1], CI_hi = ci[valid, 2],
         p_value = coefs[valid, "Pr(>|t|)"], Model = model_name) %>%
    mutate(Label = factor(Label, levels = rev(forest_labels_mmse)),
           Significant = p_value < 0.05,
           p_label = ifelse(p_value < 0.001, sprintf("%.2f, p < .001", Beta),
                            sprintf("%.2f, p = %.3f", Beta, p_value)))
}

build_forest_log2 <- function(model, model_name) {
  coefs <- summary(model)$coefficients
  ci <- tryCatch(confint(model), error = function(e) confint.default(model))
  valid <- forest_terms_mmse[forest_terms_mmse %in% rownames(coefs)]
  tibble(Term = valid, Label = forest_labels_mmse[valid],
         OR = exp(coefs[valid, "Estimate"]), OR_lo = exp(ci[valid, 1]), OR_hi = exp(ci[valid, 2]),
         p_value = coefs[valid, "Pr(>|z|)"], Model = model_name) %>%
    mutate(Label = factor(Label, levels = rev(forest_labels_mmse)),
           Significant = p_value < 0.05,
           p_label = ifelse(p_value < 0.001, sprintf("%.2f, p < .001", OR),
                            sprintf("%.2f, p = %.3f", OR, p_value)))
}

# Linear models
m_lin_no  <- lm(Apathy ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z, data = nesdo_reg)
m_lin_yes <- lm(Apathy ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z + MMSE, data = nesdo_reg)
fc_lin <- build_forest_lin(m_lin_yes, "With MMSE")

panel_c <- ggplot(fc_lin, aes(x = Beta, y = Label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_lo, xmax = CI_hi),
                width = 0.25, linewidth = 0.7, color = "#2C3E50") +
  geom_point(aes(color = Significant), size = 3.5) +
  scale_color_manual(values = c("TRUE" = "#E67E22", "FALSE" = "grey60"), guide = "none") +
  geom_text(aes(label = p_label), vjust = -0.8, size = 3.5, color = "grey30") +
  labs(title = NULL,
       subtitle = NULL,
       x = "Unstandardised \u03b2 (95% CI)", y = NULL) +
  shared_theme

# Logistic models
m_log_no  <- glm(Apathy_clin ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z,
                 data = nesdo_reg, family = binomial)
m_log_yes <- glm(Apathy_clin ~ Med_group + IDS_sev + BAI_sev + Age + Edu_z + MMSE,
                 data = nesdo_reg, family = binomial)
fc_log <- build_forest_log2(m_log_yes, "With MMSE")

panel_d <- ggplot(fc_log, aes(x = OR, y = Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = OR_lo, xmax = OR_hi),
                width = 0.25, linewidth = 0.7, color = "#2C3E50") +
  geom_point(aes(color = Significant), size = 3.5) +
  scale_color_manual(values = c("TRUE" = "#2980B9", "FALSE" = "grey60"), guide = "none") +
  geom_text(aes(label = p_label), vjust = -0.8, size = 3.5, color = "grey30") +
  labs(title = NULL,
       subtitle = NULL,
       x = "Odds ratio (95% CI)", y = NULL) +
  shared_theme +
  theme(axis.text.y = element_blank())

# ============================================================================
# COMBINE: 2x2 layout
# ============================================================================

fig <- (panel_a + panel_b) / (panel_c + panel_d) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A",
    theme = theme(plot.background = element_rect(fill = "white", color = NA))) &
  theme(plot.tag = element_text(face = "bold", size = 16))

ggsave("outputs/manuscript/sfig1_additional_analyses.pdf", fig, width = 16, height = 12, dpi = 300)
ggsave("outputs/manuscript/sfig1_additional_analyses.pdf", fig, width = 16, height = 12)
cat("Saved: outputs/manuscript/sfig1_additional_analyses.pdf/.pdf\n")
