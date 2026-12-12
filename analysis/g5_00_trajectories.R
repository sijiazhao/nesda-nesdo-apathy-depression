# ==============================================================================
# g5_00_trajectories.R
# Per-person 6-year apathy trajectories in NESDO (baseline -> 6-year follow-up)
# ==============================================================================
#
# Builds outputs/g5_change_correlates_02_individual_trajectories.csv, read by
# g5_change_correlates_fig6.R. Run after g2_efa_fig2_sfig2_sfig3_stab1.R (uses its
# factor assignments). Also saves descriptive worsening plots and prevalences.
# ==============================================================================

required_packages <- c("tidyverse", "patchwork")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

# --- Nature-style theme ---
theme_nature <- function(base_size = 8, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      axis.ticks        = element_line(color = "black", linewidth = 0.3),
      axis.ticks.length = unit(1.2, "mm"),
      axis.text         = element_text(color = "black", size = rel(0.95)),
      axis.title        = element_text(color = "black", size = rel(1)),
      axis.title.x      = element_text(margin = margin(t = 4)),
      axis.title.y      = element_text(angle = 90, margin = margin(r = 4)),
      panel.grid        = element_blank(),
      axis.line         = element_blank(),
      panel.background  = element_rect(fill = "white", color = NA),
      plot.background   = element_rect(fill = "white", color = NA),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.key.size   = unit(3, "mm"),
      legend.key.height = unit(2.5, "mm"),
      legend.text       = element_text(size = rel(0.85)),
      legend.title      = element_text(size = rel(0.9), face = "plain"),
      legend.margin     = margin(0, 0, 0, 0),
      strip.background  = element_blank(),
      strip.text        = element_text(size = rel(1), face = "plain", margin = margin(b = 3)),
      plot.margin       = margin(2, 4, 2, 2, "mm")
    )
}

# NPG colour palette
col_red   <- "#E64B35"
col_blue  <- "#3C5488"
col_teal  <- "#00A087"
col_gray  <- "#868686"

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("APATHY DIMENSION WORSENING PREVALENCE\n")
cat(rep("=", 70), "\n", sep = "")

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
wave_e <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv", show_col_types = FALSE)
factor_assignments <- read_csv("outputs/g2_efa_factor_assignments.csv", show_col_types = FALSE)

clean_var <- function(x) ifelse(x < 0, NA, x)

# ==============================================================================
# COMPUTE FACTOR SCORES
# ==============================================================================

sas_factors <- factor_assignments %>%
  filter(category == "Apathy") %>%
  mutate(
    item_num = as.integer(gsub("AS", "", cfa_item)),
    col_A = paste0("AAss", sprintf("%02d", item_num)),
    col_E = paste0("eass", sprintf("%02d", item_num))
  )

compute_factor_score <- function(df, col_names, min_valid_prop = 0.5) {
  item_data <- df %>% select(any_of(col_names)) %>% mutate(across(everything(), clean_var))
  n_items <- ncol(item_data)
  if (n_items == 0) return(rep(NA_real_, nrow(df)))
  min_valid <- ceiling(n_items * min_valid_prop)
  apply(item_data, 1, function(row) {
    if (sum(!is.na(row)) >= min_valid) mean(row, na.rm = TRUE) else NA_real_
  })
}

f6_items <- sas_factors %>% filter(dominant_factor == 6)
f8_items <- sas_factors %>% filter(dominant_factor == 8)
f9_items <- sas_factors %>% filter(dominant_factor == 9)

cat("\nFactor composition:\n")
cat(sprintf("  F6 (Indifference): %d items (%s)\n", nrow(f6_items), paste(f6_items$cfa_item, collapse = ", ")))
cat(sprintf("  F8 (Cognitive Apathy): %d items (%s)\n", nrow(f8_items), paste(f8_items$cfa_item, collapse = ", ")))
cat(sprintf("  F9 (Behavioural): %d items (%s)\n", nrow(f9_items), paste(f9_items$cfa_item, collapse = ", ")))

# Build wide dataset
wide <- baseline %>%
  transmute(
    pident = pident,
    age = clean_var(age),
    ids_sev = clean_var(aidssev),
    antidep = clean_var(antidepressant_fr),
    benzo = clean_var(benzodiazepine_rdrug_hyp_fr),
    sas_bl = clean_var(aAssscal),
    F6_bl = compute_factor_score(baseline, f6_items$col_A),
    F8_bl = compute_factor_score(baseline, f8_items$col_A),
    F9_bl = compute_factor_score(baseline, f9_items$col_A)
  ) %>%
  inner_join(
    wave_e %>% transmute(
      pident = pident,
      sas_6y = clean_var(eassscal),
      F6_6y = compute_factor_score(wave_e, f6_items$col_E),
      F8_6y = compute_factor_score(wave_e, f8_items$col_E),
      F9_6y = compute_factor_score(wave_e, f9_items$col_E)
    ),
    by = "pident"
  ) %>%
  filter(complete.cases(sas_bl, sas_6y, F6_bl, F8_bl, F9_bl, F6_6y, F8_6y, F9_6y, age, ids_sev))

cat(sprintf("\nComplete cases: %d\n", nrow(wide)))
cat(sprintf("  Non-depressed at baseline (aidssev == 0): %d\n", sum(wide$ids_sev == 0)))
cat(sprintf("  Depressed at baseline (aidssev >= 1): %d\n", sum(wide$ids_sev >= 1)))
cat(sprintf("  Age range: %.0f - %.0f\n", min(wide$age), max(wide$age)))

# ==============================================================================
# RAW SCORE CLASSIFICATION
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("RAW SCORE ANALYSIS\n")
cat(rep("=", 70), "\n", sep = "")

wide <- wide %>%
  mutate(
    # Total SAS
    sas_group = case_when(
      sas_6y > sas_bl  ~ "Worsened",
      sas_6y == sas_bl ~ "No change",
      sas_6y < sas_bl  ~ "Improved"
    ),
    # Dimension-level
    F6_group = case_when(
      F6_6y > F6_bl  ~ "Worsened",
      F6_6y == F6_bl ~ "No change",
      F6_6y < F6_bl  ~ "Improved"
    ),
    F8_group = case_when(
      F8_6y > F8_bl  ~ "Worsened",
      F8_6y == F8_bl ~ "No change",
      F8_6y < F8_bl  ~ "Improved"
    ),
    F9_group = case_when(
      F9_6y > F9_bl  ~ "Worsened",
      F9_6y == F9_bl ~ "No change",
      F9_6y < F9_bl  ~ "Improved"
    )
  )

cat("\nRaw score worsening prevalence:\n")
for (v in c("sas_group", "F9_group", "F8_group", "F6_group")) {
  label <- switch(v, sas_group = "Total SAS", F9_group = "F9 (Behavioural)",
                  F8_group = "F8 (Cognitive Apathy)", F6_group = "F6 (Indifference)")
  tbl <- table(wide[[v]])
  cat(sprintf("  %s: Worsened %d (%.1f%%), No change %d (%.1f%%), Improved %d (%.1f%%)\n",
              label,
              tbl["Worsened"], 100*tbl["Worsened"]/sum(tbl),
              tbl["No change"], 100*tbl["No change"]/sum(tbl),
              tbl["Improved"], 100*tbl["Improved"]/sum(tbl)))
}

# ==============================================================================
# Z-SCORE NORMALISATION (age-matched non-depressed peers)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("Z-SCORE NORMALISATION\n")
cat("Reference: non-depressed (aidssev == 0), age +/- 10 years\n")
cat(rep("=", 70), "\n", sep = "")

# Non-depressed reference pool (baseline values only)
ref_pool <- wide %>% filter(ids_sev == 0)
cat(sprintf("\nReference pool: %d non-depressed participants\n", nrow(ref_pool)))

# For each participant, compute z-scores using age-matched non-depressed norms
# Variables to normalise: sas, F6, F8, F9 (both baseline and 6-year)
z_score_by_age_ref <- function(scores, person_age, ref_ages, ref_scores, window = 10) {
  sapply(seq_along(scores), function(i) {
    # Find non-depressed peers within ±window years
    in_window <- abs(ref_ages - person_age[i]) <= window
    ref_vals <- ref_scores[in_window]
    ref_vals <- ref_vals[!is.na(ref_vals)]
    if (length(ref_vals) < 5) return(NA_real_)  # too few peers
    ref_m <- mean(ref_vals)
    ref_sd <- sd(ref_vals)
    if (ref_sd == 0) return(0)
    (scores[i] - ref_m) / ref_sd
  })
}

cat("Computing age-matched z-scores...\n")

wide <- wide %>%
  mutate(
    # Z-score baseline values using age-matched non-depressed baseline norms
    sas_bl_z = z_score_by_age_ref(sas_bl, age, ref_pool$age, ref_pool$sas_bl),
    F6_bl_z  = z_score_by_age_ref(F6_bl,  age, ref_pool$age, ref_pool$F6_bl),
    F8_bl_z  = z_score_by_age_ref(F8_bl,  age, ref_pool$age, ref_pool$F8_bl),
    F9_bl_z  = z_score_by_age_ref(F9_bl,  age, ref_pool$age, ref_pool$F9_bl),
    # Z-score 6-year values using the SAME age-matched non-depressed baseline norms
    sas_6y_z = z_score_by_age_ref(sas_6y, age, ref_pool$age, ref_pool$sas_bl),
    F6_6y_z  = z_score_by_age_ref(F6_6y,  age, ref_pool$age, ref_pool$F6_bl),
    F8_6y_z  = z_score_by_age_ref(F8_6y,  age, ref_pool$age, ref_pool$F8_bl),
    F9_6y_z  = z_score_by_age_ref(F9_6y,  age, ref_pool$age, ref_pool$F9_bl)
  )

n_valid_z <- sum(!is.na(wide$sas_bl_z) & !is.na(wide$sas_6y_z))
cat(sprintf("Participants with valid z-scores: %d / %d\n", n_valid_z, nrow(wide)))

# Classify z-scored worsening using ±0.5 SD threshold
# (0.5 SD = conventional benchmark for clinically meaningful change)
z_threshold <- 0.5
cat(sprintf("\nClassification threshold: +/- %.1f SD change\n", z_threshold))

classify_z_change <- function(z_6y, z_bl, threshold) {
  delta <- z_6y - z_bl
  case_when(
    is.na(delta)        ~ NA_character_,
    delta >  threshold  ~ "Worsened",
    delta < -threshold  ~ "Improved",
    TRUE                ~ "Stable"
  )
}

wide <- wide %>%
  mutate(
    sas_z_group = classify_z_change(sas_6y_z, sas_bl_z, z_threshold),
    F6_z_group  = classify_z_change(F6_6y_z,  F6_bl_z,  z_threshold),
    F8_z_group  = classify_z_change(F8_6y_z,  F8_bl_z,  z_threshold),
    F9_z_group  = classify_z_change(F9_6y_z,  F9_bl_z,  z_threshold)
  )

cat("\nZ-scored worsening prevalence (threshold = +/- 0.5 SD):\n")
for (v in c("sas_z_group", "F9_z_group", "F8_z_group", "F6_z_group")) {
  label <- switch(v, sas_z_group = "Total SAS", F9_z_group = "F9 (Behavioural)",
                  F8_z_group = "F8 (Cognitive Apathy)", F6_z_group = "F6 (Indifference)")
  tbl <- table(wide[[v]])
  n_total <- sum(tbl)
  get_n <- function(name) ifelse(name %in% names(tbl), tbl[name], 0)
  get_pct <- function(name) ifelse(name %in% names(tbl), 100*tbl[name]/n_total, 0)
  cat(sprintf("  %s: Worsened %d (%.1f%%), Stable %d (%.1f%%), Improved %d (%.1f%%)\n",
              label,
              get_n("Worsened"), get_pct("Worsened"),
              get_n("Stable"), get_pct("Stable"),
              get_n("Improved"), get_pct("Improved")))
}

# ==============================================================================
# DOUGHNUT PLOT FUNCTION
# ==============================================================================

make_doughnut <- function(group_var, title, subtitle = NULL) {
  dat <- data.frame(group = group_var, stringsAsFactors = FALSE) %>%
    filter(!is.na(group)) %>%
    count(group) %>%
    mutate(pct = round(100 * n / sum(n), 1))

  # Determine level order depending on whether "No change" or "Stable" is present
  stable_label <- if ("Stable" %in% dat$group) "Stable" else "No change"
  dat <- dat %>%
    mutate(
      group = factor(group, levels = c("Worsened", stable_label, "Improved")),
      label = paste0(group, "\n", n, " (", pct, "%)")
    ) %>%
    arrange(group) %>%
    mutate(
      fraction = n / sum(n),
      ymax = cumsum(fraction),
      ymin = c(0, head(ymax, -1)),
      label_pos = (ymin + ymax) / 2
    )

  # Highlight colours: red for worsened, blue for stable/no change, green for improved
  fill_colours <- c("Worsened" = "#E64B35", "No change" = "#4DBBD5",
                    "Stable" = "#4DBBD5", "Improved" = "#00A087")
  alpha_vals <- c("Worsened" = 1, "No change" = 0.5,
                  "Stable" = 0.5, "Improved" = 0.5)

  ggplot(dat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2.5, fill = group)) +
    geom_rect(aes(alpha = group), color = "white", linewidth = 1) +
    geom_text(aes(x = 3.25, y = label_pos, label = label), size = 3.2, fontface = "bold") +
    scale_fill_manual(values = fill_colours) +
    scale_alpha_manual(values = alpha_vals) +
    coord_polar(theta = "y") +
    xlim(c(1, 4.5)) +
    labs(title = title, subtitle = subtitle) +
    theme_void(base_size = 8) +
    theme(
      plot.title = element_text(face = "bold", size = 8, hjust = 0.5, color = "black"),
      plot.subtitle = element_text(size = 7, color = "grey40", hjust = 0.5),
      legend.position = "none",
      plot.background = element_rect(fill = "white", color = NA)
    )
}

# ==============================================================================
# FIGURE 1: RAW SCORES
# ==============================================================================

cat("\n=== Generating figures ===\n")

p_a <- make_doughnut(wide$sas_group,
                      "A. Total apathy (SAS)")
p_b <- make_doughnut(wide$F9_group,
                      "B. Behavioural apathy (F9)")
p_c <- make_doughnut(wide$F8_group,
                      "C. Cognitive apathy (F8)")
p_d <- make_doughnut(wide$F6_group,
                      "D. Indifference & inertia (F6)")

fig1 <- (p_a | p_b) / (p_c | p_d) +
  plot_annotation(
    title = "Apathy worsening prevalence over 6 years (raw scores)",
    subtitle = sprintf("NESDO, N = %d with complete baseline and 6-year data", nrow(wide)),
    theme = theme(
      plot.title = element_text(face = "bold", size = 9, hjust = 0.5, color = "black"),
      plot.subtitle = element_text(size = 7.5, hjust = 0.5, color = "grey40"),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

ggsave(file.path(output_dir, "p18_fig1_worsening_raw.png"), fig1,
       width = 10, height = 8, dpi = 300)
cat("Saved:", file.path(output_dir, "p18_fig1_worsening_raw.png"), "\n")

# ==============================================================================
# FIGURE 2: Z-SCORES (age-matched non-depressed norms)
# ==============================================================================

p_a_z <- make_doughnut(wide$sas_z_group,
                        "A. Total apathy (SAS)")
p_b_z <- make_doughnut(wide$F9_z_group,
                        "B. Behavioural apathy (F9)")
p_c_z <- make_doughnut(wide$F8_z_group,
                        "C. Cognitive apathy (F8)")
p_d_z <- make_doughnut(wide$F6_z_group,
                        "D. Indifference & inertia (F6)")

fig2 <- (p_a_z | p_b_z) / (p_c_z | p_d_z) +
  plot_annotation(
    title = "Apathy worsening prevalence over 6 years (z-scored)",
    subtitle = sprintf("Threshold: \u00b10.5 SD change; z-scored to age-matched (\u00b110 yr) non-depressed peers; N = %d",
                        n_valid_z),
    theme = theme(
      plot.title = element_text(face = "bold", size = 9, hjust = 0.5, color = "black"),
      plot.subtitle = element_text(size = 7.5, hjust = 0.5, color = "grey40"),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

ggsave(file.path(output_dir, "p18_fig2_worsening_zscore.png"), fig2,
       width = 10, height = 8, dpi = 300)
cat("Saved:", file.path(output_dir, "p18_fig2_worsening_zscore.png"), "\n")

# ==============================================================================
# SAVE DATA
# ==============================================================================

# Summary table
raw_summary <- bind_rows(
  wide %>% count(group = sas_group) %>% mutate(measure = "Total SAS", scoring = "Raw"),
  wide %>% count(group = F9_group) %>% mutate(measure = "F9 (Behavioural)", scoring = "Raw"),
  wide %>% count(group = F8_group) %>% mutate(measure = "F8 (Cognitive Apathy)", scoring = "Raw"),
  wide %>% count(group = F6_group) %>% mutate(measure = "F6 (Indifference)", scoring = "Raw")
) %>%
  group_by(measure, scoring) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup()

z_summary <- bind_rows(
  wide %>% filter(!is.na(sas_z_group)) %>% count(group = sas_z_group) %>%
    mutate(measure = "Total SAS", scoring = "Z-score"),
  wide %>% filter(!is.na(F9_z_group)) %>% count(group = F9_z_group) %>%
    mutate(measure = "F9 (Behavioural)", scoring = "Z-score"),
  wide %>% filter(!is.na(F8_z_group)) %>% count(group = F8_z_group) %>%
    mutate(measure = "F8 (Cognitive Apathy)", scoring = "Z-score"),
  wide %>% filter(!is.na(F6_z_group)) %>% count(group = F6_z_group) %>%
    mutate(measure = "F6 (Indifference)", scoring = "Z-score")
) %>%
  group_by(measure, scoring) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup()

all_summary <- bind_rows(raw_summary, z_summary) %>%
  select(scoring, measure, group, n, pct) %>%
  arrange(scoring, measure, group)

write_csv(all_summary, file.path(output_dir, "p18_01_worsening_prevalence.csv"))
cat("Saved:", file.path(output_dir, "p18_01_worsening_prevalence.csv"), "\n")

# Per-person data
write_csv(wide %>% select(pident, age, ids_sev,
                           sas_bl, sas_6y, sas_group,
                           F6_bl, F6_6y, F6_group,
                           F8_bl, F8_6y, F8_group,
                           F9_bl, F9_6y, F9_group,
                           sas_bl_z, sas_6y_z, sas_z_group,
                           F6_bl_z, F6_6y_z, F6_z_group,
                           F8_bl_z, F8_6y_z, F8_z_group,
                           F9_bl_z, F9_6y_z, F9_z_group),
          file.path(output_dir, "g5_change_correlates_02_individual_trajectories.csv"))
cat("Saved:", file.path(output_dir, "g5_change_correlates_02_individual_trajectories.csv"), "\n")
