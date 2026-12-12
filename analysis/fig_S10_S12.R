# ==============================================================================
# fig_S10_S12.R
# Supplementary Figures S10 (APOE) and S12 (6-year apathy change)
# ==============================================================================
#
# S10 (was main Figure 7, g6_apoe_fig7.R)
#   a  prevalence of clinical apathy (SAS >= 14) by age group and APOE e4 carrier
#      status, stratified by sex (pooled NESDA Wave E + NESDO baseline)
#   b  mean SAS at baseline and 6 years in NESDO by e4 carrier status and sex
# S12 (was main Figure 6, g5_change_correlates_fig6.R)
#   Spearman rho (zero-order for age and education, partial for the rest) between baseline predictors and
#   6-year change in z-scored SAS total and the three EFA apathy factors, each
#   residualised for its baseline level (g5 object heat_data, the analysis saved
#   as g5_change_correlates_03_change_correlates.csv and reported in the text),
#   NESDO (N = 374), FDR marks as in the original
#
# The computations are NOT re-implemented: the two original scripts are sourced
# into sandbox environments in which ggsave() and write_csv() are disabled, so
# no existing output is touched, and the objects they build are re-plotted.
#
# Style: panel letters only (bold lowercase); no titles; sentence case;
# British English; cairo_pdf so that 'ε' and '≥' render.
#
# Outputs: outputs/figures/FigS10_apoe.pdf (+ _panel_a/_panel_b CSVs)
#          outputs/figures/FigS12_six_year_change_predictors.pdf (+ CSV)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

OUT_DIR <- "outputs/figures"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- run an original script without letting it write anything -----------------
run_sandboxed <- function(script) {
  if (!file.exists(script)) stop("script not found: ", script, call. = FALSE)
  env <- new.env(parent = globalenv())
  env$ggsave    <- function(...) invisible(NULL)
  env$write_csv <- function(...) invisible(NULL)
  sink(tempfile())                                   # keep the console quiet
  on.exit(sink(), add = TRUE)
  sys.source(script, envir = env)
  env
}

theme_paper <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text        = element_text(colour = "black"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "plain"),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.tag         = element_text(face = "bold", size = 13)
    )
}

CARRIER_COLOURS <- c("ε4 non-carrier" = "grey60", "ε4 carrier" = "#B5446E")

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

# ==============================================================================
# S10: APOE
# ==============================================================================

apoe <- run_sandboxed("g6_apoe_fig7.R")

bar_data <- apoe$bar_data %>%
  mutate(carrier_group = factor(as.character(carrier_group), levels = names(CARRIER_COLOURS)))
sig <- apoe$annot_brackets
wave_means <- apoe$wave_means %>%
  mutate(carrier_group = factor(as.character(carrier_group), levels = names(CARRIER_COLOURS)))
change_lab <- apoe$annot_data %>%
  mutate(carrier_group = factor(as.character(carrier_group), levels = names(CARRIER_COLOURS)))

# key numbers quoted in the manuscript (females aged >= 75)
check_f75 <- bar_data %>% filter(sex_label == "Female", age_group == "≥ 75")
p_f75 <- sig %>% filter(sex_label == "Female", age_group == "≥ 75") %>% pull(p_value)

s10_a <- ggplot(bar_data, aes(age_group, prevalence, fill = carrier_group)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_errorbar(aes(ymin = prevalence - se_prev, ymax = prevalence + se_prev),
                position = position_dodge(width = 0.7), width = 0.15, linewidth = 0.4, colour = "grey25") +
  geom_text(aes(y = 4, label = n), position = position_dodge(width = 0.7),
            size = 2.8, colour = "white", fontface = "bold") +
  geom_text(data = sig %>% mutate(p_lab = if_else(p_value < 0.05, "*", "n.s.")),
            aes(x = age_group, y = pmin(y_top + 3, 99), label = p_lab), inherit.aes = FALSE,
            size = 3, colour = "grey25") +
  facet_wrap(~ sex_label) +
  scale_fill_manual(values = CARRIER_COLOURS) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), breaks = seq(0, 100, 20),
                     expand = expansion(mult = c(0, 0.05))) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Age group (years)", y = "Prevalence of clinical apathy", tag = "a") +
  theme_paper()

DODGE_B <- position_dodge(width = 0.35)
s10_b <- ggplot(wave_means, aes(time, mean_sas, colour = carrier_group, group = carrier_group)) +
  geom_hline(yintercept = 14, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_line(linewidth = 0.9, position = DODGE_B) +
  geom_point(size = 2.6, position = DODGE_B) +
  geom_errorbar(aes(ymin = mean_sas - se_sas, ymax = mean_sas + se_sas), width = 0.2, linewidth = 0.45,
                position = DODGE_B) +
  geom_text(data = change_lab, aes(x = 6.3, y = y_6yr, label = delta_label),
            hjust = 0, size = 3.2, show.legend = FALSE) +
  facet_wrap(~ sex_label) +
  scale_colour_manual(values = CARRIER_COLOURS) +
  scale_x_continuous(breaks = c(0, 6), labels = c("Baseline", "6 years"), limits = c(-0.4, 8)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +   # room above the tallest error bar
  guides(colour = "none") +                         # colours are keyed by panel a
  labs(x = NULL, y = "Mean SAS total", tag = "b") +
  theme_paper()

fig_s10 <- s10_a / s10_b + plot_layout(guides = "collect") & theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "FigS10_apoe.pdf"), fig_s10, width = 7.5, height = 7, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS10_apoe.png"), fig_s10, width = 7.5, height = 7, dpi = 300, bg = "white")
write_csv(bar_data, file.path(OUT_DIR, "FigS10_panel_a_data.csv"))
write_csv(wave_means, file.path(OUT_DIR, "FigS10_panel_b_data.csv"))

# ==============================================================================
# S12: baseline predictors of 6-year apathy change
# ==============================================================================

chg <- run_sandboxed("g5_change_correlates_fig6.R")

OUTCOME_LABELS <- c(
  "Total SAS change" = "SAS total",
  "F9 Behavioural change" = "Behavioural apathy (F9)",
  "F8 Cognitive change" = "Cognitive apathy (F8)",
  "F6 Indifference change" = "Indifference & inertia (F6)"
)
PREDICTOR_LABELS <- c(
  "Age" = "Age", "Education" = "Education",
  "Depression severity (IDS)" = "Depression severity (IDS-SR)",
  "Anxiety severity (BAI)" = "Anxiety severity (BAI)",
  "Cognition (MMSE)" = "Cognition (MMSE)",
  "WHO-DAS D1: Cognition" = "WHO-DAS cognition", "WHO-DAS D2: Mobility" = "WHO-DAS mobility",
  "WHO-DAS D3: Self-care" = "WHO-DAS self-care", "WHO-DAS D4: Getting along" = "WHO-DAS getting along",
  "WHO-DAS D5: Household" = "WHO-DAS household", "WHO-DAS D6: Participation" = "WHO-DAS participation",
  "BMI" = "BMI", "Number of medications" = "Number of medications", "Chronic diseases" = "Chronic diseases"
)

heat <- chg$heat_data %>%
  mutate(
    outcome = factor(OUTCOME_LABELS[as.character(outcome_label)], levels = rev(unname(OUTCOME_LABELS))),
    predictor = factor(PREDICTOR_LABELS[as.character(predictor_label)], levels = unname(PREDICTOR_LABELS))
  )
stopifnot(!any(is.na(heat$outcome)), !any(is.na(heat$predictor)))
n_change <- max(heat$n_obs)
stopifnot(nrow(heat) == length(OUTCOME_LABELS) * length(PREDICTOR_LABELS))

fig_s12 <- ggplot(heat, aes(predictor, outcome, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = cell_label, colour = I(heat_text_colour(rho, c(-0.35, 0.35)))),
            size = 3, fontface = "bold") +
  geom_hline(yintercept = 3.5, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = c(5.5, 11.5), colour = "black", linewidth = 0.4) +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027", midpoint = 0,   # negative / positive
                       limits = c(-0.35, 0.35), oob = scales::squish, name = "Spearman ρ") +
  labs(x = NULL, y = NULL) +
  theme_paper(10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.ticks = element_blank(),
        axis.line = element_blank(), legend.position = "right",
        legend.title = element_text(size = 9))

ggsave(file.path(OUT_DIR, "FigS12_six_year_change_predictors.pdf"), fig_s12,
       width = 10, height = 3.4, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS12_six_year_change_predictors.png"), fig_s12,
       width = 10, height = 3.4, dpi = 300, bg = "white")
write_csv(heat %>% select(outcome, predictor, rho, p_value, p_fdr, sig, n_obs),
          file.path(OUT_DIR, "FigS12_data.csv"))

# ==============================================================================
# Display-item map
# ==============================================================================

map_file <- file.path(OUT_DIR, "display_item_map.csv")
new_rows <- tibble(
  new_item = c("Supplementary Figure S10", "Supplementary Figure S12"),
  file = c("FigS10_apoe.pdf", "FigS12_six_year_change_predictors.pdf"),
  old_item = c("Figure 7 (main text, original)", "Figure 6 (main text, original)"),
  script = "fig_S10_S12.R",
  data_source = c("objects built by g6_apoe_fig7.R (sourced, outputs disabled)",
                  "objects built by g5_change_correlates_fig6.R (sourced, outputs disabled)"),
  notes = c("Redrawn: lowercase panel letters, no title, ε4 and ≥ glyphs via cairo_pdf",
            sprintf("Redrawn without title/subtitle; N = %d; Spearman rho (partial for age and education, zero-order for those two) with change in z-scores residualised for baseline (g5 heat_data; matches g5_change_correlates_03); FDR marks", n_change))
)
map <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else
  tibble(new_item = character(), file = character(), old_item = character(),
         script = character(), data_source = character(), notes = character())
map <- map %>% filter(!new_item %in% new_rows$new_item) %>% bind_rows(new_rows)
write_csv(map, map_file)

# ==============================================================================
# Checks against the manuscript
# ==============================================================================

cat("\nS10 check, females aged >= 75:\n")
print(check_f75 %>% select(carrier_group, n, prevalence))
cat(sprintf("p (carrier vs non-carrier) = %.3f\n", p_f75))
cat(sprintf("\nS12 N = %d\n", n_change))
print(heat %>% filter(outcome == "SAS total",
                      predictor %in% c("Depression severity (IDS-SR)", "Anxiety severity (BAI)", "WHO-DAS mobility")) %>%
        select(predictor, rho, p_fdr) %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
s12_check <- heat %>% filter(outcome == "SAS total") %>% select(predictor, rho)
s12_rho <- setNames(round(s12_check$rho, 3), as.character(s12_check$predictor))
stopifnot(s12_rho[["Depression severity (IDS-SR)"]] == 0.144, s12_rho[["Anxiety severity (BAI)"]] == 0.176,
          s12_rho[["WHO-DAS mobility"]] == 0.204)
