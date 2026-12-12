# ==============================================================================
# g6_apoe_fig7.R
# Figure 11: APOE ε4 genotype and apathy
#   (a) Grouped bar plot: apathy by age group × genotype
#   (b) Longitudinal trajectories: baseline vs 6-year (NESDO)
# ==============================================================================

library(tidyverse)
library(patchwork)
library(haven)

output_dir <- "outputs/manuscript"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

clean_var <- function(x) ifelse(is.numeric(x) & x < 0, NA_real_, as.numeric(x))

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("Loading data...\n")

# --- APOE genotypes: NESDA ---
apoe_raw <- read_sav(
  "../data_nesda_dap2543/apoe_DAP25-43_20260218/apoe_DAP2543_20260218.sav"
)

apoe_nesda <- apoe_raw %>%
  filter(x1 %in% c("C", "T") & x2 %in% c("C", "T") &
         x3 %in% c("C", "T") & x4 %in% c("C", "T")) %>%
  mutate(
    e4_count = (x1 == "C") + (x2 == "C"),
    e2_count = (x3 == "T") + (x4 == "T"),
    e4_carrier = as.integer(e4_count >= 1),
    cohort = "NESDA"
  ) %>%
  select(pident, cohort, e4_count, e4_carrier)

# --- APOE genotypes: NESDO ---
nesdo_bl <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)

geno_col <- grep("genotype", names(nesdo_bl), value = TRUE, ignore.case = TRUE)[1]
apoe_nesdo <- nesdo_bl %>%
  transmute(pident, raw_geno = .data[[geno_col]]) %>%
  mutate(
    genotype = case_when(
      grepl("^E[234]/E[234]$", raw_geno, ignore.case = TRUE) ~
        tolower(gsub("E", "e", raw_geno)),
      TRUE ~ NA_character_
    ),
    e4_count = case_when(
      grepl("e4/e4", genotype, ignore.case = TRUE) ~ 2L,
      grepl("e4", genotype, ignore.case = TRUE) ~ 1L,
      !is.na(genotype) ~ 0L,
      TRUE ~ NA_integer_
    ),
    e4_carrier = as.integer(e4_count >= 1),
    cohort = "NESDO"
  ) %>%
  filter(!is.na(genotype)) %>%
  select(pident, cohort, e4_count, e4_carrier)

# --- Build pooled dataset ---
nesda_a <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv",
                    show_col_types = FALSE)
nesda_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",
                    show_col_types = FALSE)

nesda_data <- nesda_a %>%
  transmute(pident, cohort = "NESDA", age_baseline = clean_var(Age)) %>%
  inner_join(nesda_e %>% transmute(pident,
                                    sas_total = clean_var(eassscal),
                                    ids_sev = clean_var(eidssev)),
             by = "pident") %>%
  mutate(age = age_baseline + 6) %>%
  inner_join(apoe_nesda %>% select(pident, e4_count, e4_carrier), by = "pident")

nesdo_data <- nesdo_bl %>%
  transmute(pident, cohort = "NESDO",
            age = clean_var(age), sas_total = clean_var(aAssscal),
            ids_sev = clean_var(aidssev)) %>%
  inner_join(apoe_nesdo %>% select(pident, e4_count, e4_carrier), by = "pident")

pooled <- bind_rows(nesda_data, nesdo_data) %>%
  filter(!is.na(sas_total), !is.na(age)) %>%
  mutate(
    geno_group = case_when(
      e4_count == 2 ~ "Homozygous (\u03b54/\u03b54)",
      e4_count == 1 ~ "Heterozygous (\u03b53/\u03b54)",
      TRUE ~ "\u03b54 non-carrier"
    ),
    geno_group = factor(geno_group,
                        levels = c("\u03b54 non-carrier",
                                   "Heterozygous (\u03b53/\u03b54)",
                                   "Homozygous (\u03b54/\u03b54)")),
    age_group = case_when(
      age < 45 ~ "< 45",
      age < 60 ~ "45\u201360",
      age < 75 ~ "60\u201375",
      TRUE     ~ "\u2265 75"
    ),
    age_group = factor(age_group,
                       levels = c("< 45",
                                  "45\u201360",
                                  "60\u201375",
                                  "\u2265 75")),
    # Depression: IDS-SR severity >= 2 (moderate+)
    depressed = as.integer(!is.na(ids_sev) & ids_sev >= 2),
    dep_label = ifelse(depressed == 1, "Depressed", "Not depressed")
  )

cat(sprintf("Pooled: N = %d\n", nrow(pooled)))

# ==============================================================================
# BINARY GROUPING: ε4 carrier (het + hom combined) vs non-carrier
# ==============================================================================

pooled <- pooled %>%
  mutate(
    carrier_group = ifelse(e4_carrier == 1,
                           "\u03b54 carrier",
                           "\u03b54 non-carrier"),
    carrier_group = factor(carrier_group,
                           levels = c("\u03b54 non-carrier", "\u03b54 carrier"))
  )

# ==============================================================================
# DECIDE: PREVALENCE vs MEAN SAS
# ==============================================================================

cat("\n--- Comparing prevalence vs mean SAS by age group \u00d7 genotype ---\n")

# Mean SAS
mean_table <- pooled %>%
  group_by(age_group, geno_group) %>%
  summarise(
    n = n(),
    mean_sas = mean(sas_total, na.rm = TRUE),
    sd_sas = sd(sas_total, na.rm = TRUE),
    se_sas = sd_sas / sqrt(n),
    .groups = "drop"
  )

cat("\nMean SAS:\n")
print(mean_table %>% select(age_group, geno_group, n, mean_sas, se_sas))

# Prevalence (SAS >= 14)
prev_table <- pooled %>%
  group_by(age_group, geno_group) %>%
  summarise(
    n = n(),
    n_apathetic = sum(sas_total >= 14, na.rm = TRUE),
    prevalence = 100 * n_apathetic / n,
    se_prev = 100 * sqrt((prevalence/100) * (1 - prevalence/100) / n),
    .groups = "drop"
  )

cat("\nPrevalence (SAS \u2265 14):\n")
print(prev_table %>% select(age_group, geno_group, n, n_apathetic, prevalence, se_prev))

# Test homozygous vs non-carrier in older group - mean SAS
older <- pooled %>% filter(age_group == "Older (\u2265 60)")
older_non <- older %>% filter(geno_group == "\u03b54 non-carrier")
older_hom <- older %>% filter(geno_group == "Homozygous (\u03b54/\u03b54)")
older_het <- older %>% filter(geno_group == "Heterozygous (\u03b53/\u03b54)")

cat("\n--- Tests in older group (\u2265 60) ---\n")

if (nrow(older_hom) >= 3) {
  t_mean <- t.test(older_hom$sas_total, older_non$sas_total)
  cat(sprintf("Mean SAS: hom=%.1f vs non=%.1f, diff=%.1f, p=%.3f\n",
              mean(older_hom$sas_total), mean(older_non$sas_total),
              mean(older_hom$sas_total) - mean(older_non$sas_total),
              t_mean$p.value))

  # Prevalence test (Fisher's exact)
  prev_hom <- sum(older_hom$sas_total >= 14)
  prev_non <- sum(older_non$sas_total >= 14)
  mat <- matrix(c(prev_hom, nrow(older_hom) - prev_hom,
                  prev_non, nrow(older_non) - prev_non), nrow = 2)
  fisher_p <- fisher.test(mat)$p.value
  cat(sprintf("Prevalence: hom=%.1f%% vs non=%.1f%%, Fisher p=%.3f\n",
              100 * prev_hom / nrow(older_hom),
              100 * prev_non / nrow(older_non),
              fisher_p))
}

if (nrow(older_het) >= 3) {
  t_het <- t.test(older_het$sas_total, older_non$sas_total)
  cat(sprintf("Mean SAS: het=%.1f vs non=%.1f, diff=%.1f, p=%.3f\n",
              mean(older_het$sas_total), mean(older_non$sas_total),
              mean(older_het$sas_total) - mean(older_non$sas_total),
              t_het$p.value))
}

# Tests in each age group: homozygous vs non-carrier
cat("\n--- Homozygous vs non-carrier by age group ---\n")
sig_labels <- map_dfr(levels(pooled$age_group), function(ag) {
  d <- pooled %>% filter(age_group == ag)
  d_non <- d %>% filter(geno_group == "\u03b54 non-carrier")
  d_hom <- d %>% filter(geno_group == "Homozygous (\u03b54/\u03b54)")
  d_het <- d %>% filter(geno_group == "Heterozygous (\u03b53/\u03b54)")

  # Hom vs non
  if (nrow(d_hom) >= 3 && nrow(d_non) >= 3) {
    t_res <- t.test(d_hom$sas_total, d_non$sas_total)
    cat(sprintf("%s: hom (n=%d, M=%.1f) vs non (n=%d, M=%.1f), diff=%.1f, p=%.3f\n",
                ag, nrow(d_hom), mean(d_hom$sas_total),
                nrow(d_non), mean(d_non$sas_total),
                mean(d_hom$sas_total) - mean(d_non$sas_total),
                t_res$p.value))
    tibble(age_group = ag,
           comparison = "hom_vs_non",
           p_value = t_res$p.value,
           diff = mean(d_hom$sas_total) - mean(d_non$sas_total))
  } else {
    cat(sprintf("%s: hom n=%d - too few for test\n", ag, nrow(d_hom)))
    tibble(age_group = ag, comparison = "hom_vs_non",
           p_value = NA_real_, diff = NA_real_)
  }
})

# ==============================================================================
# ADD SEX TO POOLED DATA
# ==============================================================================

sex_lookup <- bind_rows(
  nesda_a %>% transmute(pident, sex = clean_var(Sexe)),
  nesdo_bl %>% transmute(pident, sex = clean_var(Sexe))
) %>% distinct(pident, .keep_all = TRUE)

pooled <- pooled %>%
  inner_join(sex_lookup, by = "pident") %>%
  filter(!is.na(sex)) %>%
  mutate(sex_label = ifelse(sex == 2, "Female", "Male"))

cat(sprintf("Pooled with sex: N = %d (Male=%d, Female=%d)\n",
            nrow(pooled), sum(pooled$sex_label == "Male"),
            sum(pooled$sex_label == "Female")))

# ==============================================================================
# FIGURE 11A: GROUPED BAR PLOT - CARRIER vs NON-CARRIER, FACETED BY SEX
# ==============================================================================

cat("\nBuilding Figure 11a (carrier x sex)...\n")

carrier_colors <- c(
  "\u03b54 non-carrier"      = "#25A18E",
  "\u03b54 carrier"  = "#C0392B"
)

# Prevalence of clinical apathy (SAS >= 14) by age group x carrier x sex
bar_data <- pooled %>%
  group_by(age_group, carrier_group, sex_label) %>%
  summarise(
    n = n(),
    n_apathetic = sum(sas_total >= 14, na.rm = TRUE),
    prevalence = 100 * n_apathetic / n,
    se_prev = 100 * sqrt((prevalence / 100) * (1 - prevalence / 100) / n),
    .groups = "drop"
  )

cat("\nPrevalence by age group, carrier, sex:\n")
print(bar_data, n = 20)

# Chi-square / Fisher test within each age group x sex
cat("\n--- Carrier vs non-carrier prevalence by age group x sex ---\n")
sig_tests <- map_dfr(levels(pooled$age_group), function(ag) {
  map_dfr(c("Male", "Female"), function(sx) {
    d <- pooled %>% filter(age_group == ag, sex_label == sx)
    d_non <- d %>% filter(carrier_group == "\u03b54 non-carrier")
    d_car <- d %>% filter(carrier_group == "\u03b54 carrier")
    if (nrow(d_car) < 5 || nrow(d_non) < 5) return(
      tibble(age_group = ag, sex_label = sx, p_value = NA_real_))
    tab <- matrix(c(sum(d_car$sas_total >= 14), sum(d_car$sas_total < 14),
                    sum(d_non$sas_total >= 14), sum(d_non$sas_total < 14)), nrow = 2)
    # Use Fisher for small cells, chi-square otherwise
    p_val <- if (min(tab) < 5) fisher.test(tab)$p.value else chisq.test(tab)$p.value
    cat(sprintf("  %s, %s: carrier %.1f%% (n=%d) vs non %.1f%% (n=%d), p=%.3f\n",
                ag, sx,
                100 * mean(d_car$sas_total >= 14), nrow(d_car),
                100 * mean(d_non$sas_total >= 14), nrow(d_non), p_val))
    tibble(age_group = ag, sex_label = sx, p_value = p_val)
  })
})

annot_brackets <- sig_tests %>%
  filter(!is.na(p_value)) %>%
  mutate(p_lab = case_when(
    p_value < 0.001 ~ "***", p_value < 0.01 ~ "**",
    p_value < 0.05 ~ "*", TRUE ~ "n.s."
  )) %>%
  left_join(bar_data %>% group_by(age_group, sex_label) %>%
              summarise(y_top = max(prevalence + se_prev, na.rm = TRUE) + 2,
                        .groups = "drop"),
            by = c("age_group", "sex_label"))

n_labels <- bar_data %>% mutate(label = as.character(n))

fig_a <- ggplot(bar_data, aes(x = age_group, y = prevalence, fill = carrier_group)) +
  geom_col(position = position_dodge(width = 0.65), width = 0.55, color = NA) +
  geom_errorbar(aes(ymin = prevalence - se_prev, ymax = prevalence + se_prev),
                position = position_dodge(width = 0.65), width = 0.12,
                linewidth = 0.45, color = "grey25") +
  geom_text(data = n_labels, aes(y = 5, label = label),
            position = position_dodge(width = 0.65),
            size = 3.2, color = "white", fontface = "bold") +
  geom_text(data = annot_brackets, aes(x = age_group, y = y_top + 1, label = p_lab),
            inherit.aes = FALSE, size = 3.3, color = "grey25") +
  facet_wrap(~ sex_label) +
  scale_fill_manual(values = carrier_colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08)),
                     breaks = seq(0, 100, 20),
                     labels = function(x) paste0(x, "%")) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = NULL, subtitle = NULL,
    x = NULL, y = "Prevalence of clinical apathy", fill = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 13),
    axis.text.x = element_text(size = 9.5, face = "bold"),
    plot.title = element_text(size = 14, margin = margin(b = 2)),
    plot.subtitle = element_text(size = 9, color = "grey40", margin = margin(b = 6)),
    strip.text = element_text(size = 13, face = "bold"),
    strip.background = element_blank(),
    panel.spacing.x = unit(0.8, "cm"),
    legend.position = "top",
    legend.text = element_text(size = 11),
    legend.key.size = unit(0.5, "cm"),
    legend.margin = margin(t = -4, b = -6),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(6, 6, 2, 6)
  )

# ==============================================================================
# FIGURE 11B: LONGITUDINAL - CARRIER vs NON-CARRIER, FACETED BY SEX
# ==============================================================================

cat("Building Figure 11b...\n")

nesdo_e <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv",
                    show_col_types = FALSE)

nesdo_long <- bind_rows(
  nesdo_bl %>% transmute(pident, wave = "Baseline", time = 0,
                         sas_total = clean_var(aAssscal)),
  nesdo_e %>% transmute(pident, wave = "6-year", time = 6,
                        sas_total = clean_var(eassscal))
) %>%
  inner_join(apoe_nesdo %>% select(pident, e4_carrier), by = "pident") %>%
  inner_join(nesdo_bl %>% transmute(pident, sex = clean_var(Sexe)), by = "pident") %>%
  filter(!is.na(sas_total), !is.na(sex)) %>%
  mutate(
    carrier_group = ifelse(e4_carrier == 1, "\u03b54 carrier", "\u03b54 non-carrier"),
    carrier_group = factor(carrier_group, levels = c("\u03b54 non-carrier", "\u03b54 carrier")),
    sex_label = ifelse(sex == 2, "Female", "Male"),
    wave = factor(wave, levels = c("Baseline", "6-year"))
  )

# Both waves only
both_waves <- nesdo_long %>% group_by(pident) %>% filter(n() == 2) %>% ungroup()
n_both <- n_distinct(both_waves$pident)

wave_means <- both_waves %>%
  group_by(wave, time, carrier_group, sex_label) %>%
  summarise(n = n(), mean_sas = mean(sas_total), se_sas = sd(sas_total) / sqrt(n),
            .groups = "drop")

cat("\nLongitudinal means (carrier x sex):\n")
print(wave_means, n = 10)

# Change scores + paired t-tests
change_data <- both_waves %>%
  select(pident, wave, sas_total, carrier_group, sex_label) %>%
  pivot_wider(names_from = wave, values_from = sas_total) %>%
  mutate(sas_change = `6-year` - Baseline)

change_summary <- change_data %>%
  group_by(carrier_group, sex_label) %>%
  summarise(n = n(), mean_change = mean(sas_change),
            se_change = sd(sas_change) / sqrt(n), .groups = "drop")

cat("\n--- Paired t-tests: change from baseline by carrier x sex ---\n")
paired_tests <- change_data %>%
  group_by(carrier_group, sex_label) %>%
  summarise(
    n = n(),
    mean_change = mean(sas_change),
    p_paired = if (n() >= 5) t.test(sas_change, mu = 0)$p.value else NA_real_,
    .groups = "drop"
  )

for (i in seq_len(nrow(paired_tests))) {
  r <- paired_tests[i, ]
  cat(sprintf("  %s, %s (n=%d): change=%+.1f, p=%.4f%s\n",
              r$carrier_group, r$sex_label, r$n, r$mean_change, r$p_paired,
              ifelse(r$p_paired < 0.05, " *", "")))
}

# Build annotation data
annot_data <- change_summary %>%
  left_join(wave_means %>% filter(wave == "6-year") %>%
              select(carrier_group, sex_label, y_6yr = mean_sas),
            by = c("carrier_group", "sex_label")) %>%
  left_join(paired_tests %>% select(carrier_group, sex_label, p_paired),
            by = c("carrier_group", "sex_label")) %>%
  mutate(
    sig_star = case_when(
      is.na(p_paired) ~ "",
      p_paired < 0.001 ~ "***", p_paired < 0.01 ~ "**",
      p_paired < 0.05 ~ "*", TRUE ~ ""
    ),
    delta_label = sprintf("%+.1f%s", mean_change,
                          ifelse(sig_star == "", "", sig_star))
  )

fig_b <- ggplot(wave_means, aes(x = time, y = mean_sas,
                                 color = carrier_group, group = carrier_group)) +
  geom_hline(yintercept = 14, linetype = "dashed", color = "grey55", linewidth = 0.4) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3.5) +
  geom_errorbar(aes(ymin = mean_sas - se_sas, ymax = mean_sas + se_sas),
                width = 0.2, linewidth = 0.5) +
  geom_text(data = annot_data,
            aes(x = 6.25, y = y_6yr, label = delta_label, color = carrier_group),
            hjust = 0, size = 4, fontface = "bold", show.legend = FALSE) +
  facet_wrap(~ sex_label) +
  scale_color_manual(values = carrier_colors) +
  scale_x_continuous(breaks = c(0, 6), labels = c("Baseline", "6-year"),
                     limits = c(-0.3, 8), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(breaks = seq(10, 20, 2)) +
  labs(
    title = NULL, subtitle = NULL,
    x = "Assessment wave", y = "Mean SAS total score", color = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 13),
    axis.text.x = element_text(size = 11, face = "bold"),
    plot.title = element_text(size = 14, margin = margin(b = 2)),
    plot.subtitle = element_text(size = 9, color = "grey40", margin = margin(b = 6)),
    strip.text = element_text(size = 13, face = "bold"),
    strip.background = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = 11),
    legend.key.width = unit(1, "cm"),
    legend.margin = margin(t = -4, b = -6),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(6, 6, 2, 6)
  )

# ==============================================================================
# COMBINE AND SAVE
# ==============================================================================

fig11 <- (fig_a / fig_b) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A",
    theme = theme(plot.background = element_rect(fill = "white", color = NA))) &
  theme(plot.tag = element_text(face = "bold", size = 16),
        plot.background = element_rect(fill = "white", color = NA))

ggsave(file.path(output_dir, "fig7_apoe.pdf"), fig11,
       width = 8, height = 7, dpi = 300)
ggsave(file.path(output_dir, "fig7_apoe.pdf"), fig11,
       width = 8, height = 7)

cat("\nSaved: outputs/manuscript/fig7_apoe.pdf\n")
cat("Saved: outputs/manuscript/fig7_apoe.pdf\n")
cat("Done.\n")

