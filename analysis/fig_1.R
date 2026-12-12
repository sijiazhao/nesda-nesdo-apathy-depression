# ==============================================================================
# fig_1.R
# Figure 1 (a, b, c)
# ==============================================================================
#
# Figure 1 (main text)
#   a  Prevalence of clinical apathy (SAS >= 14) across age by depression status
#      (IDS-SR severity >= mild, i.e. IDS-SR >= 14), pooled NESDA Wave E + NESDO
#      baseline, 5-year sliding window (+/-2.5 years, 0.5-year steps, >= 10 per
#      window), band = +/-1 SE (as in g1_clinical_apathy_fig1_tab2_fig3.R).
#      The cluster-permutation bar of the g1 version is not drawn.
#   b  Standardised coefficients (95% CI) from the COHORT-ADJUSTED linear model of
#      SAS total (predictors + cohort + sex), read from
#      outputs/g9_05_01_linear_models.csv (model C1_cohort_sex).
#      All coefficients are on ONE scale: fully standardised, beta = b * SD(x) /
#      SD(y), where x is the model-matrix column. Binary predictors (medication
#      groups, cohort, sex) therefore use the SD of their 0/1 indicator, like
#      every other predictor.
#
# Figure 1c
#   Euler diagrams of clinical apathy (SAS >= 14), depression (IDS-SR >= 14) and
#   clinical anxiety (BAI >= 10) in the pooled sample (N = 2,475), i all participants; ii no depression,
#   no antidepressants; iii depression, no antidepressants; iv using antidepressants.
#
# Style: panel titles are the bold letter only; sentence case; British English.
#
# Outputs (outputs/figures/):
#   Fig1_apathy_prevalence_and_regression.pdf, Fig1_panel_a_data.csv,
#   Fig1_panel_b_data.csv, Fig1_panel_c_data.csv,
#   display_item_map.csv (rows appended / replaced for these two items)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(eulerr)
  library(grid)
  library(gridExtra)
})

OUT <- "outputs/figures"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
out <- function(name) file.path(OUT, name)

COEF_FILE <- "outputs/g9_05_01_linear_models.csv"

# Colour scheme: project hues (outputs/manuscript/COLOR_SCHEME.md) in the softer
# palette shared with fig_S07.R
COL <- c(Apathy = "#F2C14E", Depression = "#5B8FC9", Anxiety = "#E07A5F")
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

# ------------------------------------------------------------------------------
# Data build (identical to g1_clinical_apathy_fig1_tab2_fig3.R lines 54-149)
# ------------------------------------------------------------------------------

build_pooled <- function() {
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

# ------------------------------------------------------------------------------
# Figure 1a: prevalence of clinical apathy across age by depression status
# ------------------------------------------------------------------------------

WINDOW_HALF <- 2.5
AGE_STEP <- 0.5
MIN_PER_WINDOW <- 10

running_prevalence <- function(dat, age_grid) {
  est <- map_dfr(age_grid, function(a) {
    win <- filter(dat, Age >= a - WINDOW_HALF, Age <= a + WINDOW_HALF)
    map_dfr(levels(dat$Depression), function(grp) {
      d <- filter(win, Depression == grp)
      if (nrow(d) < MIN_PER_WINDOW) return(NULL)
      p <- mean(d$Apathy >= 14)
      se <- sqrt(p * (1 - p) / nrow(d))
      tibble(Age = a, Group = grp, N = nrow(d), Prevalence = 100 * p,
             Prev_lo = max(0, 100 * (p - se)), Prev_hi = min(100, 100 * (p + se)))
    })
  })
  # interpolate isolated gaps within each group's range, as in g1
  est %>%
    group_by(Group) %>%
    complete(Age = age_grid) %>%
    arrange(Age) %>%
    mutate(across(c(Prevalence, Prev_lo, Prev_hi),
                  ~ approx(Age[!is.na(.x)], .x[!is.na(.x)], xout = Age, rule = 1)$y)) %>%
    filter(!is.na(Prevalence)) %>%
    ungroup()
}

pooled <- build_pooled()
dep2 <- pooled %>%
  filter(!is.na(IDS_sev)) %>%
  mutate(Depression = factor(ifelse(IDS_sev >= 1, "Depression", "No depression"),
                             levels = c("No depression", "Depression")))
age_grid <- seq(ceiling(min(pooled$Age)), floor(max(pooled$Age)), by = AGE_STEP)

n_cohort <- count(pooled, Cohort)
n_group <- count(dep2, Depression) %>% deframe()
cat(sprintf("Pooled N = %d (NESDA %d, NESDO %d); depression %d, no depression %d; age %.1f-%.1f\n",
            nrow(pooled), n_cohort$n[n_cohort$Cohort == "NESDA"], n_cohort$n[n_cohort$Cohort == "NESDO"],
            n_group[["Depression"]], n_group[["No depression"]], min(pooled$Age), max(pooled$Age)))
stopifnot(nrow(pooled) == 2482)

prev <- running_prevalence(dep2, age_grid)
group_labels <- c(
  "No depression" = sprintf("No depression (n = %s)", format(n_group[["No depression"]], big.mark = ",")),
  "Depression"    = sprintf("Depression (n = %s)", format(n_group[["Depression"]], big.mark = ","))
)
write_csv(prev, out("Fig1_panel_a_data.csv"))

panel_a <- ggplot(prev, aes(Age, colour = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Prev_lo, ymax = Prev_hi), alpha = 0.18, colour = NA) +
  geom_line(aes(y = Prevalence), linewidth = 0.7) +
  scale_colour_manual(values = DEP2_COL, labels = group_labels, breaks = names(DEP2_COL)) +
  scale_fill_manual(values = DEP2_COL, labels = group_labels, breaks = names(DEP2_COL)) +
  scale_x_continuous(breaks = seq(30, 90, 10)) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(title = "a", x = "Age (years)", y = "Prevalence of clinical apathy") +
  base_theme +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1), legend.key.size = unit(0.35, "cm"),
        legend.background = element_blank())

# ------------------------------------------------------------------------------
# Figure 1b: cohort-adjusted standardised coefficients
# ------------------------------------------------------------------------------

TERM_LABELS <- c(
  IDS_sev                            = "Depression severity (IDS-SR)",
  BAI_sev                            = "Anxiety severity (BAI)",
  Age                                = "Age",
  Edu_z                              = "Education",
  Female                             = "Female sex",
  CohortNESDO                        = "Cohort (NESDO vs NESDA)",
  Med_groupSSRI                      = "SSRI",
  `Med_groupNon-SSRI antidepressant` = "Non-SSRI antidepressant",
  Med_groupBenzodiazepine            = "Benzodiazepine"
)

coefs <- read_required(COEF_FILE) %>%
  filter(model == "C1_cohort_sex", term %in% names(TERM_LABELS))
if (nrow(coefs) != length(TERM_LABELS)) stop("expected ", length(TERM_LABELS), " terms in ", COEF_FILE)

panel_b_data <- coefs %>%
  transmute(term, label = TERM_LABELS[term], n, adj_r2, beta = beta_std,
            ci_lo = beta_ci_lo, ci_hi = beta_ci_hi, p,
            significant = p < 0.05) %>%
  mutate(label = factor(label, levels = rev(TERM_LABELS)))
write_csv(panel_b_data, out("Fig1_panel_b_data.csv"))

panel_b <- ggplot(panel_b_data, aes(beta, label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), orientation = "y", width = 0.25,
                colour = "grey25", linewidth = 0.5) +
  geom_point(aes(fill = significant), shape = 21, size = 2.2, colour = "grey15") +
  geom_text(data = filter(panel_b_data, significant), aes(label = sprintf("%.2f", beta)),
            nudge_y = 0.38, size = 2.7, colour = "grey10") +          # β of the significant terms
  scale_fill_manual(values = c(`TRUE` = "grey15", `FALSE` = "white"), guide = "none") +
  labs(title = "b", x = "Standardised β (95% CI)", y = NULL) +
  base_theme

print(panel_b_data %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

# ------------------------------------------------------------------------------
# Figure 1c: comorbidity Euler diagrams
# ------------------------------------------------------------------------------

build_venn_sample <- function() {
  nesda <- read_required("../data_cleaned/nesda/b1_05_wave_E_6year.csv") %>%
    transmute(SAS = eassscal, IDS_sev = eidssev, BAI_sev = ebaisev,
              AD_SSRI = essri, AD_nonSSRI = eother_ad_fr)
  nesdo <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv") %>%
    transmute(SAS = aAssscal, IDS_sev = aidssev, BAI_sev = abaisev,
              AD_SSRI = SSRI, AD_nonSSRI = other_antidepressant_fr)
  bind_rows(nesda, nesdo) %>%
    mutate(across(everything(), ~ ifelse(.x < 0, NA, .x))) %>%
    drop_na(SAS, IDS_sev, BAI_sev) %>%
    mutate(
      apathy = SAS >= 14,
      depression = IDS_sev >= 1,
      anxiety = BAI_sev >= 1,
      on_ad = (!is.na(AD_SSRI) & AD_SSRI > 0) | (!is.na(AD_nonSSRI) & AD_nonSSRI > 0),
      group = case_when(on_ad ~ "d", IDS_sev >= 1 ~ "c", TRUE ~ "b")
    )
}

venn <- build_venn_sample()
stopifnot(nrow(venn) == 2475)

region_counts <- function(df) {
  df %>%
    count(apathy, depression, anxiety) %>%
    mutate(region = case_when(
      !apathy & !depression & !anxiety ~ "none",
      TRUE ~ paste0(ifelse(apathy, "apathy", ""), ifelse(depression, "+depression", ""),
                    ifelse(anxiety, "+anxiety", "")) %>% sub("^\\+", "", .)
    ), pct = 100 * n / nrow(df))
}

PANELS <- list(
  i   = list(data = venn, label = "All participants"),
  ii  = list(data = filter(venn, group == "b"), label = "No depression,
no antidepressants"),
  iii = list(data = filter(venn, group == "c"), label = "Depression,
no antidepressants"),
  iv  = list(data = filter(venn, group == "d"), label = "Using
antidepressants")
)

venn_table <- imap_dfr(PANELS, ~ region_counts(.x$data) %>% mutate(panel = .y, panel_n = nrow(.x$data)))
write_csv(venn_table, out("Fig1_panel_c_data.csv"))

all_three <- venn_table %>% filter(panel == "i", region == "apathy+depression+anxiety") %>% pull(n)
symptomatic <- nrow(venn) - venn_table %>% filter(panel == "i", region == "none") %>% pull(n)
apathy_anx_only <- venn_table %>% filter(panel == "i", region == "apathy+anxiety") %>% pull(n)
cat(sprintf("S8 check: all three %d/%d = %.1f%%; apathy+anxiety without depression %d (%.1f%%); panel Ns b %d, c %d, d %d\n",
            all_three, symptomatic, 100 * all_three / symptomatic, apathy_anx_only,
            100 * apathy_anx_only / symptomatic,
            nrow(PANELS$ii$data), nrow(PANELS$iii$data), nrow(PANELS$iv$data)))

# One small Euler diagram: sub-label and group (with n) above, percentages only inside,
# share with none of the three conditions below.
euler_grob <- function(sub, panel) {
  df <- panel$data
  sets <- list(Apathy = which(df$apathy), Depression = which(df$depression), Anxiety = which(df$anxiety))
  sets <- sets[lengths(sets) > 0]
  fit <- euler(sets)
  counts <- fit$original.values
  qty <- sprintf("%d%%", round(100 * counts / nrow(df)))
  qty[counts == 0] <- ""
  n_none <- nrow(df) - length(unique(unlist(sets)))
  p <- plot(fit, fills = list(fill = COL[names(sets)], alpha = 0.7),
            edges = list(col = "white", lwd = 0.5),
            labels = list(fontsize = 8, font = 2),
            quantities = list(labels = qty, fontsize = 7.5))
  # fixed rows: subheading (2 lines) | diagram | "None" line, so text never overlaps the sets
  arrangeGrob(
    textGrob(sprintf("%s  %s
(n = %s)", sub, panel$label, format(nrow(df), big.mark = ",")),
             gp = gpar(fontsize = 8, lineheight = 1.05)),
    gTree(children = gList(p), vp = viewport(y = 0.45, width = 0.8, height = 0.8)),   # room for set labels
    textGrob(sprintf("None: %d%%", round(100 * n_none / nrow(df))), gp = gpar(fontsize = 7.5, col = "grey25")),
    heights = unit(c(30, 1, 12), c("pt", "null", "pt"))
  )
}

venn_grobs <- imap(PANELS, ~ euler_grob(.y, .x))
# "c" sits in its own row above the subheadings, aligned with the a and b titles
panel_c <- wrap_elements(full = arrangeGrob(
  textGrob("c", x = unit(5.5, "pt"), hjust = 0, gp = gpar(fontsize = 11, fontface = "bold")),
  arrangeGrob(grobs = venn_grobs, nrow = 1),
  heights = unit(c(14, 1), c("pt", "null"))))

fig1 <- (panel_a + panel_b + plot_layout(widths = c(1.15, 1))) / panel_c +
  plot_layout(heights = c(1, 0.8))
# cairo_pdf keeps text as text (editable in Illustrator)
ggsave(out("Fig1_apathy_prevalence_and_regression.pdf"), fig1, width = 7.2, height = 6.2, device = cairo_pdf)
ggsave(out("Fig1_apathy_prevalence_and_regression.png"), fig1, width = 7.2, height = 6.2, dpi = 300, bg = "white")
cat("Saved Figure 1 (a, b, c)
")

# ------------------------------------------------------------------------------
# Display-item map
# ------------------------------------------------------------------------------

map_file <- out("display_item_map.csv")
new_rows <- tibble(
  new_item = "Figure 1",
  file = "Fig1_apathy_prevalence_and_regression.pdf",
  old_item = "Figure 1A + 1B + 1C (submitted manuscript)",
  script = "fig_1.R",
  data_source = "pooled NESDA Wave E + NESDO baseline; b from outputs/g9_05_01_linear_models.csv (C1_cohort_sex); c N = 2,475",
  notes = "b cohort- and sex-adjusted, fully standardised, beta printed above significant terms; c restored from the old 1C: Euler diagrams i-iv, percentages only, group and n above each"
)
map <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else NULL
map <- bind_rows(if (!is.null(map)) filter(map, !new_item %in% c(new_rows$new_item, "Supplementary Figure S3")), new_rows)
write_csv(map, map_file)
cat("Updated", map_file, "\n")
