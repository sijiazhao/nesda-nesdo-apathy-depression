# ==============================================================================
# g8_anhedonia_ids19_vs_ids21_sfig7.R
# ------------------------------------------------------------------------------
# IDS19 "General interest" vs IDS21 "Capacity for pleasure":
# which is more apathy-related?
#
# Background: a 3-item IDS-SR anhedonia composite (items 19, 21, 22) is
# sometimes used (Felger 2016; Zwiep 2024). Item 22 ("interest in sex") was
# excluded from the present anhedonia operationalisation on the basis of
# Zhao et al. (2026, JNNP, "On the relationships between apathy, depression
# and anhedonia"), where mRMR feature selection identified loss of interest
# in sex (BDI21) as one of the top-ranked predictors of *pure depression*  - 
# and assigned it to the depression cluster of the final 10-item ADAM
# composite, not to anhedonia.
#
# This script compares the remaining two candidates - IDS19 "General
# interest" and IDS21 "Capacity for pleasure" - against apathy metrics.
# Steiger Z is used to formally test whether the two items differ in their
# (zero-order or partial) coupling with each apathy domain.
#
# Item mapping (NESDO aids## / NESDA eids## use identical position numbers):
#   IDS19  = aids17/eids17  General interest
#   IDS21  = aids19/eids19  Capacity for pleasure
#
# Apathy metrics: SAS total, EFA factors (F6, F8, F9), Pedersen subscales.
# ==============================================================================

required_packages <- c("tidyverse")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

clean_var <- function(x) ifelse(x < 0, NA, x)

compute_subscale <- function(df, col_names, min_valid_prop = 0.5) {
  item_data <- df %>% select(any_of(col_names)) %>%
    mutate(across(everything(), ~ifelse(. < 0, NA, .)))
  n_items <- ncol(item_data)
  if (n_items == 0) return(rep(NA_real_, nrow(df)))
  min_valid <- ceiling(n_items * min_valid_prop)
  apply(item_data, 1, function(row) {
    if (sum(!is.na(row)) >= min_valid) mean(row, na.rm = TRUE) else NA_real_
  })
}

# SAS subscale definitions
efa_defs <- list(
  F6 = c("AS09", "AS10", "AS11", "AS12", "AS13", "AS14"),  # Indifference & inertia
  F8 = c("AS01", "AS02", "AS06"),                            # Cognitive apathy
  F9 = c("AS04", "AS05", "AS07")                             # Behavioural apathy
)

pedersen_defs <- list(
  Cognitive    = c("AS01", "AS02", "AS06", "AS11"),
  Behavioural  = c("AS04", "AS05", "AS08", "AS09"),
  Indifference = c("AS10", "AS13"),
  Motivation   = c("AS07", "AS12"),
  Insight      = c("AS03", "AS14")
)

as_to_col <- function(items, prefix) {
  nums <- as.integer(gsub("AS", "", items))
  paste0(prefix, sprintf("%02d", nums))
}

build_cohort <- function(df, sas_prefix, ids_prefix, cohort_label) {
  out <- df %>% select(pident)
  out$cohort <- cohort_label

  # SAS total (cohort-specific: NESDO aAssscal, NESDA eassscal - set after build)
  out$sas_total <- NA_real_

  # EFA factors and Pedersen subscales
  for (nm in names(efa_defs)) {
    out[[paste0("F", gsub("F", "", nm))]] <- compute_subscale(df, as_to_col(efa_defs[[nm]], sas_prefix))
  }
  for (nm in names(pedersen_defs)) {
    out[[paste0("ped_", nm)]] <- compute_subscale(df, as_to_col(pedersen_defs[[nm]], sas_prefix))
  }

  # The two candidate anhedonia items
  out$ids19_general_interest <- clean_var(df[[paste0(ids_prefix, "17")]])
  out$ids21_pleasure         <- clean_var(df[[paste0(ids_prefix, "19")]])

  out
}

cat("Loading cohorts...\n")
nesdo_bl <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
nesda_e  <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",   show_col_types = FALSE)

nesdo_dat <- build_cohort(nesdo_bl, sas_prefix = "AAss", ids_prefix = "aids", cohort_label = "NESDO")
nesdo_dat$sas_total <- clean_var(nesdo_bl$aAssscal)

nesda_dat <- build_cohort(nesda_e,  sas_prefix = "eass", ids_prefix = "eids", cohort_label = "NESDA")
nesda_dat$sas_total <- clean_var(nesda_e$eassscal)

pooled <- bind_rows(nesdo_dat, nesda_dat)
cat("\nSample sizes:\n")
cat("  NESDO baseline: ", nrow(nesdo_dat), "\n")
cat("  NESDA Wave E:   ", nrow(nesda_dat), "\n")
cat("  Pooled:         ", nrow(pooled), "\n\n")

apathy_metrics <- c("sas_total", "F6", "F8", "F9",
                    "ped_Cognitive", "ped_Behavioural", "ped_Indifference",
                    "ped_Motivation", "ped_Insight")

apathy_labels <- c(
  sas_total       = "SAS total",
  F6              = "F6 Indifference & inertia",
  F8              = "F8 Cognitive apathy",
  F9              = "F9 Behavioural apathy",
  ped_Cognitive   = "Pedersen: Cognitive",
  ped_Behavioural = "Pedersen: Behavioural",
  ped_Indifference= "Pedersen: Indifference",
  ped_Motivation  = "Pedersen: Motivation",
  ped_Insight     = "Pedersen: Insight"
)

# ------------------------------------------------------------------------------
# Steiger Z test for two dependent (overlapping) correlations sharing one
# variable. H0: rho(A, X) = rho(A, Y).
# Steiger (1980) Eq. 14, using the r-bar form.
# ------------------------------------------------------------------------------
steiger_z <- function(r12, r13, r23, n) {
  if (any(is.na(c(r12, r13, r23))) || n < 10) return(c(z = NA, p = NA))
  z12 <- 0.5 * log((1 + r12) / (1 - r12))
  z13 <- 0.5 * log((1 + r13) / (1 - r13))
  rm  <- (r12 + r13) / 2
  h   <- (1 - r23) / (2 * (1 - rm^2))
  if (!is.finite(h)) h <- 1
  Z   <- (z12 - z13) * sqrt((n - 3) / (2 * (1 - r23) * h))
  p   <- 2 * pnorm(-abs(Z))
  c(z = Z, p = p)
}

sp_zero <- function(d, x, y) {
  ok <- complete.cases(d[[x]], d[[y]])
  if (sum(ok) < 30) return(NA_real_)
  unname(suppressWarnings(cor(rank(d[[x]][ok]), rank(d[[y]][ok]))))
}

sp_partial <- function(d, x, y, z) {
  ok <- complete.cases(d[[x]], d[[y]], d[[z]])
  if (sum(ok) < 30) return(list(n = sum(ok), rho = NA_real_, p = NA_real_))
  rx <- rank(d[[x]][ok]); ry <- rank(d[[y]][ok]); rz <- rank(d[[z]][ok])
  res_x <- residuals(lm(rx ~ rz)); res_y <- residuals(lm(ry ~ rz))
  ct <- suppressWarnings(cor.test(res_x, res_y, method = "pearson"))
  list(n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
}

# ------------------------------------------------------------------------------
# Main analysis: zero-order + partial Spearman, IDS19 vs IDS21
# ------------------------------------------------------------------------------

run_compare <- function(d, label) {
  rows <- list()
  for (a in apathy_metrics) {
    ok <- complete.cases(d[[a]], d$ids19_general_interest, d$ids21_pleasure)
    if (sum(ok) < 30) next
    n_use <- sum(ok)
    r_a_int <- sp_zero(d[ok, ], a, "ids19_general_interest")
    r_a_ple <- sp_zero(d[ok, ], a, "ids21_pleasure")
    r_int_ple <- sp_zero(d[ok, ], "ids19_general_interest", "ids21_pleasure")
    p_int_pl <- sp_partial(d, a, "ids19_general_interest", "ids21_pleasure")
    p_pl_int <- sp_partial(d, a, "ids21_pleasure", "ids19_general_interest")
    st <- steiger_z(r_a_int, r_a_ple, r_int_ple, n_use)
    rows[[length(rows) + 1]] <- tibble(
      cohort = label,
      apathy_metric = apathy_labels[a],
      n = n_use,
      r_apathy_IDS19 = r_a_int,
      r_apathy_IDS21 = r_a_ple,
      r_IDS19_IDS21  = r_int_ple,
      partial_IDS19_given_IDS21 = p_int_pl$rho,
      p_partial_IDS19 = p_int_pl$p,
      partial_IDS21_given_IDS19 = p_pl_int$rho,
      p_partial_IDS21 = p_pl_int$p,
      steiger_z = unname(st["z"]),
      steiger_p = unname(st["p"]),
      diff_zero    = r_a_int - r_a_ple,
      diff_partial = p_int_pl$rho - p_pl_int$rho
    )
  }
  bind_rows(rows)
}

results <- bind_rows(
  run_compare(nesdo_dat, "NESDO baseline"),
  run_compare(nesda_dat, "NESDA Wave E"),
  run_compare(pooled,    "Pooled")
)
results$steiger_fdr <- p.adjust(results$steiger_p, method = "BH")
results$p_partial_IDS19_fdr <- p.adjust(results$p_partial_IDS19, method = "BH")
results$p_partial_IDS21_fdr <- p.adjust(results$p_partial_IDS21, method = "BH")

write_csv(results, file.path(output_dir, "g8_anhedonia_ids19_vs_ids21_01_ids19_vs_ids21.csv"))
cat("Saved: outputs/g8_anhedonia_ids19_vs_ids21_01_ids19_vs_ids21.csv\n\n")

cat(rep("=", 78), "\n", sep = "")
cat("IDS19 (General interest) vs IDS21 (Capacity for pleasure)  --  POOLED\n")
cat(rep("=", 78), "\n", sep = "")
print(results %>% filter(cohort == "Pooled") %>%
        mutate(across(where(is.numeric), ~round(., 3))) %>%
        select(apathy_metric, n,
               r_apathy_IDS19, r_apathy_IDS21, diff_zero,
               partial_IDS19_given_IDS21, partial_IDS21_given_IDS19, diff_partial,
               steiger_z, steiger_p, steiger_fdr),
      n = Inf, width = Inf)

# ------------------------------------------------------------------------------
# Heatmap figure: zero-order rho and partial rho
# ------------------------------------------------------------------------------

long_df <- results %>%
  filter(cohort == "Pooled") %>%
  mutate(apathy_metric = factor(apathy_metric, levels = rev(apathy_labels)))

# Long format for two side-by-side heatmaps
zero_long <- long_df %>%
  select(apathy_metric, n, IDS19 = r_apathy_IDS19, IDS21 = r_apathy_IDS21) %>%
  pivot_longer(c(IDS19, IDS21), names_to = "item", values_to = "rho") %>%
  mutate(panel = "Zero-order ρ")

partial_long <- long_df %>%
  select(apathy_metric, n,
         IDS19 = partial_IDS19_given_IDS21,
         IDS21 = partial_IDS21_given_IDS19) %>%
  pivot_longer(c(IDS19, IDS21), names_to = "item", values_to = "rho") %>%
  mutate(panel = "Partial ρ (controlling for the other)")

heat_df <- bind_rows(zero_long, partial_long) %>%
  mutate(
    panel = factor(panel, levels = c("Zero-order ρ", "Partial ρ (controlling for the other)")),
    item  = factor(item, levels = c("IDS19", "IDS21"),
                   labels = c("IDS19\nGeneral interest", "IDS21\nCapacity for pleasure")),
    label = sprintf("%.2f", rho)
  )

# Steiger annotation in the partial panel
steig_lbl <- long_df %>%
  mutate(
    sig = case_when(steiger_fdr < .001 ~ "***",
                    steiger_fdr < .01 ~ "**",
                    steiger_fdr < .05 ~ "*",
                    TRUE ~ "n.s."),
    label = sprintf("Z=%.2f %s", steiger_z, sig)
  )

p <- ggplot(heat_df, aes(item, apathy_metric, fill = rho)) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 3.5) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0, limits = c(-0.3, 0.55),
                       name = "ρ") +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = NULL, y = NULL,
       title = "IDS19 General interest vs IDS21 Capacity for pleasure",
       subtitle = sprintf("Pooled NESDO baseline + NESDA Wave E (max N = %d)",
                          max(heat_df$n))) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(size = 13, face = "bold"),
    plot.subtitle = element_text(size = 10, color = "grey30"),
    legend.position = "right",
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave(file.path(output_dir, "g8_anhedonia_ids19_vs_ids21_fig1_ids19_vs_ids21_heatmap.pdf"),
       p, width = 8, height = 5.2, dpi = 300)
cat("\nSaved: outputs/g8_anhedonia_ids19_vs_ids21_fig1_ids19_vs_ids21_heatmap.pdf\n")

cat("\nDone.\n")
