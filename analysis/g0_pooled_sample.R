# ==============================================================================
# g0_pooled_sample.R
# NESDA + NESDO pooled
# Apathy across the adult lifespan - cross-sectional pooled analysis
# ==============================================================================
#
# Purpose: Pool NESDA Wave E and NESDO Baseline to examine apathy across
# the full adult age range (~24–93 years).
#
# Data sources:
#   NESDA Wave E (6-year): eassscal, eidssev, ebaisev  (N ≈ 2011)
#   NESDO Baseline:        aAssscal, aidssev, abaisev  (N ≈ 510)
#   Age: NESDA baseline Age + 6; NESDO Gebdat -> Amat_dat
#
# Figures:
#   p01_fig1 - Violin plot: apathy distribution by age decade
#   p01_fig2 - Combined panel:
#             A) Running mean ± 1 SEM of apathy score over age
#             B) Apathy prevalence across age by 4 clinical groups
#                (Healthy, Depression only, Anxiety only, Comorbid)
#
# ==============================================================================

library(tidyverse)
library(patchwork)

dir.create("outputs", showWarnings = FALSE)
dir.create("data", showWarnings = FALSE)

# ==============================================================================
# LOAD AND PREPARE DATA
# ==============================================================================

cat("Loading data...\n")

clean <- function(x) ifelse(!is.na(x) & x < 0, NA_real_, x)

# --- NESDA -------------------------------------------------------------------

# Wave E (apathy + severity)
nesda_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv", show_col_types = FALSE)

# Baseline (age + aframe)
nesda_a <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv", show_col_types = FALSE)

# Merge baseline Age onto Wave E by pident
nesda <- nesda_e %>%
  left_join(nesda_a %>% select(pident, Age), by = "pident") %>%
  transmute(
    pident    = pident,
    Cohort    = "NESDA",
    Apathy    = clean(eassscal),
    Age       = Age + 6,            # baseline age + 6 years for Wave E
    IDS_sev   = clean(eidssev),
    BAI_sev   = clean(ebaisev),
    AD_use    = ifelse(eantidepressant_fr >= 1, 1L, 0L),
    SSRI_use  = as.integer(essri),
    Benzo_use = as.integer(ebenzo)
  )

cat(sprintf("NESDA Wave E: %d rows, %d with apathy score\n",
            nrow(nesda), sum(!is.na(nesda$Apathy))))

# --- NESDO -------------------------------------------------------------------

nesdo_a <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)

# Compute age from Gebdat and Amat_dat (assessment date)
nesdo <- nesdo_a %>%
  transmute(
    pident   = pident,
    Cohort   = "NESDO",
    Apathy   = clean(aAssscal),
    Age      = as.numeric(difftime(Amat_dat, Gebdat, units = "days")) / 365.25,
    IDS_sev  = clean(aidssev),
    BAI_sev  = clean(abaisev),
    AD_use   = ifelse(antidepressant_fr >= 1, 1L, 0L),
    SSRI_use = as.integer(SSRI),
    Benzo_use = ifelse(benzo >= 1, 1L, 0L)
  )

# Clean implausible ages (some Amat_dat values are erroneous, e.g. year 1582)
nesdo <- nesdo %>%
  mutate(Age = ifelse(Age < 50 | Age > 100, NA_real_, Age))

cat(sprintf("NESDO Baseline: %d rows, %d with apathy score, %d with valid age\n",
            nrow(nesdo), sum(!is.na(nesdo$Apathy)), sum(!is.na(nesdo$Age))))

# --- Pool ---------------------------------------------------------------------

pooled <- bind_rows(nesda, nesdo) %>%
  filter(!is.na(Apathy), !is.na(Age))

# Clinical classification based on current severity
# IDS severity: 0 = normal, ≥1 = at least mild depression
# BAI severity: 0 = minimal, ≥1 = at least mild anxiety
pooled <- pooled %>%
  mutate(
    Clinical = case_when(
      is.na(IDS_sev) | is.na(BAI_sev) ~ NA_character_,
      IDS_sev == 0 & BAI_sev == 0     ~ "Healthy",
      IDS_sev >= 1 & BAI_sev == 0     ~ "Depression only",
      IDS_sev == 0 & BAI_sev >= 1     ~ "Anxiety only",
      IDS_sev >= 1 & BAI_sev >= 1     ~ "Comorbid",
      TRUE                             ~ NA_character_
    ),
    Clinical = factor(Clinical,
                      levels = c("Healthy", "Depression only",
                                 "Anxiety only", "Comorbid"))
  )

# Age decade bins
pooled <- pooled %>%
  mutate(
    Age_decade = floor(Age / 10) * 10,
    Age_decade_label = paste0(Age_decade, "s")
  )

cat(sprintf("\nPooled sample: %d with apathy + age\n", nrow(pooled)))
cat("Age range:", round(min(pooled$Age), 1), "–", round(max(pooled$Age), 1), "\n")
cat("Clinical classification:\n")
print(table(pooled$Clinical, pooled$Cohort, useNA = "ifany"))

# ==============================================================================
# FIGURE 1: VIOLIN PLOT - Apathy by age decade
# ==============================================================================

cat("\n=== Figure 1: Violin plot by age decade ===\n")

# Summary stats per decade
decade_stats <- pooled %>%
  group_by(Age_decade_label) %>%
  summarise(N = n(), Mean = mean(Apathy), Median = median(Apathy), .groups = "drop")

cat("Participants per decade:\n")
print(as.data.frame(decade_stats))

fig1 <- pooled %>%
  ggplot(aes(x = Age_decade_label, y = Apathy)) +
  geom_violin(fill = "#7DCEA0", color = "grey30", alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.5, alpha = 0.8) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3, color = "#C0392B") +
  geom_text(data = decade_stats, aes(x = Age_decade_label, y = -2.5,
            label = paste0("n=", N)), size = 3.5, color = "grey40") +
  geom_hline(yintercept = 14, linetype = "dashed", color = "#E74C3C", linewidth = 0.5) +
  annotate("text", x = 0.6, y = 15.5, label = "Clinical cutoff (\u226514)",
           color = "#E74C3C", size = 3.5, hjust = 0) +
  scale_y_continuous(breaks = seq(0, 42, 7)) +
  labs(
    title = "Apathy score distribution by age decade",
    subtitle = "Pooled NESDA Wave E + NESDO baseline | Red diamond = mean, box = IQR",
    x = "Age decade", y = "Starkstein Apathy Scale (SAS) total score"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(color = "grey40", size = 10),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave("outputs/p01_fig1_apathy_violin_by_decade.png", fig1,
       width = 7, height = 5, dpi = 300)
cat("Saved: outputs/p01_fig1_apathy_violin_by_decade.png\n")

# ==============================================================================
# FIGURE 2: COMBINED - Running mean (A) + Prevalence by group (B)
# ==============================================================================

cat("\n=== Figure 2: Running mean + prevalence by clinical status ===\n")

# --- Shared parameters --------------------------------------------------------

window_half <- 2.5
age_grid <- seq(ceiling(min(pooled$Age)), floor(max(pooled$Age)), by = 0.5)

# Mark cohort overlap zone
overlap_min <- max(min(nesda$Age, na.rm = TRUE), min(nesdo$Age, na.rm = TRUE))
overlap_max <- min(max(nesda$Age, na.rm = TRUE), max(nesdo$Age, na.rm = TRUE))

shared_x <- scale_x_continuous(breaks = seq(20, 100, 10))
shared_theme <- theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "grey40", size = 10),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  )

# --- Panel A: Running mean ± 1 SEM -------------------------------------------

running <- map_dfr(age_grid, function(a) {
  in_window <- pooled %>% filter(Age >= a - window_half, Age <= a + window_half)
  if (nrow(in_window) < 10) return(NULL)
  tibble(
    Age      = a,
    N        = nrow(in_window),
    Mean     = mean(in_window$Apathy),
    SEM      = sd(in_window$Apathy) / sqrt(nrow(in_window)),
    Mean_lo  = Mean - SEM,
    Mean_hi  = Mean + SEM
  )
})

cat("Running mean computed over", nrow(running), "age points\n")

panel_a <- ggplot(running, aes(x = Age)) +
  annotate("rect", xmin = -Inf, xmax = overlap_min, ymin = -Inf, ymax = Inf,
           fill = "#3498DB", alpha = 0.05) +
  annotate("rect", xmin = overlap_min, xmax = overlap_max, ymin = -Inf, ymax = Inf,
           fill = "#9B59B6", alpha = 0.05) +
  annotate("rect", xmin = overlap_max, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = "#E67E22", alpha = 0.05) +
  geom_ribbon(aes(ymin = Mean_lo, ymax = Mean_hi), fill = "#2980B9", alpha = 0.3) +
  geom_line(aes(y = Mean), color = "#2C3E50", linewidth = 1) +
  geom_hline(yintercept = 14, linetype = "dashed", color = "#E74C3C", linewidth = 0.4) +
  annotate("text", x = 35, y = max(running$Mean_hi) + 0.5,
           label = "NESDA only", color = "#3498DB", size = 3.5, fontface = "italic") +
  annotate("text", x = (overlap_min + overlap_max) / 2, y = max(running$Mean_hi) + 0.5,
           label = "Overlap", color = "#9B59B6", size = 3.5, fontface = "italic") +
  annotate("text", x = 85, y = max(running$Mean_hi) + 0.5,
           label = "NESDO only", color = "#E67E22", size = 3.5, fontface = "italic") +
  shared_x +
  labs(
    title = "A. Mean apathy score across the adult lifespan",
    subtitle = "5-year sliding window (\u00b12.5 yr) | Shaded band = \u00b11 SEM | Dashed = clinical cutoff",
    x = NULL, y = "Mean SAS total score"
  ) +
  shared_theme

# --- Panel B: Prevalence by depression status --------------------------------

age_step <- 0.5

pooled_dep <- pooled %>%
  filter(!is.na(IDS_sev)) %>%
  mutate(
    Depression = factor(ifelse(IDS_sev >= 1, "Depression", "No depression"),
                        levels = c("No depression", "Depression"))
  )

cat("\nDepression classification:\n")
print(table(pooled_dep$Depression, pooled_dep$Cohort, useNA = "ifany"))

# Running prevalence by depression status
prev_dep_running <- map_dfr(age_grid, function(a) {
  in_window <- pooled_dep %>%
    filter(Age >= a - window_half, Age <= a + window_half)

  map_dfr(levels(pooled_dep$Depression), function(grp) {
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

# Insert NA breaks at age gaps
prev_dep_running <- prev_dep_running %>%
  group_by(Group) %>%
  arrange(Age) %>%
  mutate(gap = Age - lag(Age, default = first(Age) - age_step) > age_step * 1.5,
         segment = cumsum(gap)) %>%
  ungroup()

gap_rows_dep <- prev_dep_running %>%
  filter(gap) %>%
  mutate(Age = Age - age_step * 0.5,
         Prevalence = NA_real_, Prev_lo = NA_real_, Prev_hi = NA_real_,
         N = NA_integer_, N_Apathy = NA_integer_, SE = NA_real_)

prev_dep_running <- bind_rows(prev_dep_running, gap_rows_dep) %>%
  arrange(Group, Age)

dep_colors <- c("No depression" = "#27AE60", "Depression" = "#E74C3C")

dep_ns <- pooled_dep %>% count(Depression) %>% deframe()

dep_labels <- setNames(
  paste0(names(dep_colors), " (n=", format(dep_ns[names(dep_colors)], big.mark = ","), ")"),
  names(dep_colors)
)

panel_b <- ggplot(prev_dep_running, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Prev_lo, ymax = Prev_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Prevalence), linewidth = 0.9) +
  annotate("rect", xmin = overlap_min, xmax = overlap_max,
           ymin = -Inf, ymax = Inf, fill = "grey80", alpha = 0.08) +
  scale_color_manual(values = dep_colors, labels = dep_labels) +
  scale_fill_manual(values = dep_colors, labels = dep_labels) +
  shared_x +
  scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(x, "%")) +
  labs(
    title = "B. Apathy prevalence across age by depression status",
    subtitle = "Clinical apathy = SAS \u2265 14 | 5-year sliding window | Band = \u00b11 SE",
    x = "Age (years)", y = "Prevalence of clinical apathy",
    color = NULL, fill = NULL
  ) +
  shared_theme +
  theme(legend.position = "top",
        legend.text = element_text(size = 10),
        legend.key.width = unit(0.8, "cm"))

# --- Combine panels -----------------------------------------------------------

fig2_combined <- panel_a / panel_b +
  plot_layout(heights = c(1, 1.1))

ggsave("outputs/p01_fig2_apathy_across_age.png", fig2_combined,
       width = 7, height = 8, dpi = 300)
cat("Saved: outputs/p01_fig2_apathy_across_age.png\n")

# --- Supplementary: Prevalence by 4-group clinical status --------------------

cat("\n=== Supplementary: Prevalence by 4-group clinical status ===\n")

pooled_class <- pooled %>% filter(!is.na(Clinical))

cat("Classified sample:", nrow(pooled_class), "\n")
cat("  Healthy:", sum(pooled_class$Clinical == "Healthy"), "\n")
cat("  Depression only:", sum(pooled_class$Clinical == "Depression only"), "\n")
cat("  Anxiety only:", sum(pooled_class$Clinical == "Anxiety only"), "\n")
cat("  Comorbid:", sum(pooled_class$Clinical == "Comorbid"), "\n")

# Running prevalence by 4 groups
prevalence_running <- map_dfr(age_grid, function(a) {
  in_window <- pooled_class %>%
    filter(Age >= a - window_half, Age <= a + window_half)

  map_dfr(levels(pooled_class$Clinical), function(grp) {
    d <- in_window %>% filter(Clinical == grp)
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

# Insert NA breaks where age gaps exist (so lines don't bridge missing data)
prevalence_running <- prevalence_running %>%
  group_by(Group) %>%
  arrange(Age) %>%
  mutate(gap = Age - lag(Age, default = first(Age) - age_step) > age_step * 1.5,
         segment = cumsum(gap)) %>%
  ungroup()

# Insert NA rows at each gap boundary to break the line
gap_rows <- prevalence_running %>%
  filter(gap) %>%
  mutate(Age = Age - age_step * 0.5,
         Prevalence = NA_real_, Prev_lo = NA_real_, Prev_hi = NA_real_,
         N = NA_integer_, N_Apathy = NA_integer_, SE = NA_real_)

prevalence_running <- bind_rows(prevalence_running, gap_rows) %>%
  arrange(Group, Age)

group_colors <- c(
  "Healthy"          = "#27AE60",
  "Depression only"  = "#3498DB",
  "Anxiety only"     = "#E67E22",
  "Comorbid"         = "#E74C3C"
)

# Build legend labels with N per group
group_ns <- pooled_class %>%
  count(Clinical) %>%
  deframe()

group_labels <- setNames(
  paste0(names(group_colors), " (n=", format(group_ns[names(group_colors)], big.mark = ","), ")"),
  names(group_colors)
)

fig_supp <- ggplot(prevalence_running, aes(x = Age, color = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Prev_lo, ymax = Prev_hi), alpha = 0.12, color = NA) +
  geom_line(aes(y = Prevalence), linewidth = 0.9) +
  annotate("rect", xmin = overlap_min, xmax = overlap_max,
           ymin = -Inf, ymax = Inf, fill = "grey80", alpha = 0.08) +
  scale_color_manual(values = group_colors, labels = group_labels) +
  scale_fill_manual(values = group_colors, labels = group_labels) +
  shared_x +
  scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(x, "%")) +
  labs(
    title = "Apathy prevalence across age by clinical status",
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

ggsave("outputs/p01_fig2_supp_prevalence_by_clinical_status.png", fig_supp,
       width = 7, height = 5, dpi = 300)
cat("Saved: outputs/p01_fig2_supp_prevalence_by_clinical_status.png\n")

# ==============================================================================
# SAVE POOLED DATA (for downstream scripts, e.g. g3_medication.R)
# ==============================================================================

write_csv(pooled, "data/p01_pooled_nesda_nesdo.csv")
cat("\nSaved: data/p01_pooled_nesda_nesdo.csv\n")

# ==============================================================================
# SAVE SUMMARY DATA
# ==============================================================================

# Descriptives by decade and clinical status
summary_table <- pooled %>%
  filter(!is.na(Clinical)) %>%
  group_by(Age_decade_label, Clinical) %>%
  summarise(
    N = n(),
    Mean_SAS = round(mean(Apathy), 2),
    SD_SAS = round(sd(Apathy), 2),
    Pct_Clinical_Apathy = round(100 * mean(Apathy >= 14), 1),
    .groups = "drop"
  )

write_csv(summary_table, "outputs/p01_01_apathy_by_decade_and_status.csv")
cat("\nSaved: outputs/p01_01_apathy_by_decade_and_status.csv\n")

write_csv(running, "outputs/p01_02_running_mean_data.csv")
cat("Saved: outputs/p01_02_running_mean_data.csv\n")

write_csv(prevalence_running, "outputs/p01_03_prevalence_running_data.csv")
cat("Saved: outputs/p01_03_prevalence_running_data.csv\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("=== SUMMARY ===\n")
cat(rep("=", 60), "\n", sep = "")

cat("\nPooled sample:", nrow(pooled), "participants with apathy + age\n")
cat("  NESDA Wave E:", sum(pooled$Cohort == "NESDA"), "\n")
cat("  NESDO Baseline:", sum(pooled$Cohort == "NESDO"), "\n")
cat("  Age range:", round(min(pooled$Age), 1), "–", round(max(pooled$Age), 1), "years\n")
cat("  Cohort overlap zone:", round(overlap_min, 1), "–", round(overlap_max, 1), "years\n")

cat("\nClinical classification (severity-based):\n")
print(table(pooled$Clinical, useNA = "ifany"))

cat("\nApathy prevalence by group:\n")
pooled %>%
  filter(!is.na(Clinical)) %>%
  group_by(Clinical) %>%
  summarise(
    N = n(),
    Pct_Apathy = round(100 * mean(Apathy >= 14), 1),
    .groups = "drop"
  ) %>%
  as.data.frame() %>%
  print(row.names = FALSE)
