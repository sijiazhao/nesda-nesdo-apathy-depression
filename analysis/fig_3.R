# ==============================================================================
# fig_3.R
# Figure 3 (cross-lagged paths, N = 510)
# ==============================================================================
#
# Figure 3
#   Standardised cross-lagged paths with 95% CI from the bivariate CLPMs in all
#   510 NESDO participants (FIML). Read from saved outputs, not refitted:
#     outputs/g9_03_02_cross_lagged_comparison.csv  (sample == all_510)
#   Bars with 95% CI; * = path survives Bonferroni correction (alpha = 0.05/12).
#
# Outputs: outputs/figures/
#   Fig3_cross_lagged_paths.pdf / .csv
#   display_item_map.csv (row for Figure 3)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(qgraph)
  library(ggplotify)
})

OUT_DIR <- "outputs/figures"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

read_required <- function(path) {
  if (!file.exists(path)) stop("required input not found: ", path, call. = FALSE)
  read_csv(path, show_col_types = FALSE)
}

# Colour scheme: project hues (outputs/manuscript/COLOR_SCHEME.md) in the softer
# palette shared with fig_S07.R
COL_APATHY     <- "#F2C14E"
COL_DEPRESSION <- "#5B8FC9"
COL_ANXIETY    <- "#E07A5F"
COL_ANHEDONIA  <- "#C8557F"
COL_FATIGUE    <- "#81B29A"
COL_DEMOG      <- "#C9C9C9"

theme_paper <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      axis.text        = element_text(colour = "black"),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      plot.tag         = element_text(face = "bold", size = base_size + 2)
    )
}

# ==============================================================================
# FIGURE 3: cross-lagged paths, all 510 NESDO participants
# ==============================================================================

SYMPTOM_LABELS <- c(anhedonia = "Capacity for pleasure",
                    depressed_mood = "Depressed mood",
                    anxiety = "Anxiety")
DIRECTION_COLOURS <- c("Symptom → apathy" = "#D1495B", 
                       "Apathy → symptom" = "#4F7CAC")

fig3_data <- read_required("outputs/g9_03_02_cross_lagged_comparison.csv") %>%
  filter(sample == "all_510") %>%
  mutate(
    symptom   = factor(SYMPTOM_LABELS[model], levels = SYMPTOM_LABELS),
    direction = factor(if_else(path == "apathy -> X", "Apathy → symptom", "Symptom → apathy"),
                       levels = names(DIRECTION_COLOURS)),
    interval  = factor(if_else(interval == "baseline to 2 years", "Baseline → 2 years", "2 → 6 years"),
                       levels = c("Baseline → 2 years", "2 → 6 years")),
    bonferroni = if_else(bonferroni_sig, "Survives Bonferroni correction", "Does not survive correction")
  )
stopifnot(nrow(fig3_data) == 12, all(!is.na(fig3_data$symptom)))

write_csv(fig3_data %>% select(symptom, interval, direction, beta, ci_lo, ci_hi, p, p_fdr, bonferroni_sig),
          file.path(OUT_DIR, "Fig3_cross_lagged_paths.csv"))

# Crimson / royal-blue bars, bold symptom headings over each panel, "Baseline -> 2yr" /
# "2yr -> 6yr", legend at the bottom; 95% CI error bars and graded marks on Bonferroni-adjusted p (p x 12): * < 0.05, ** < 0.01, *** < 0.001, NS otherwise.
FIG5_COLOURS <- c("Symptom→Apathy" = "#DC143C", "Apathy→Symptom" = "#4169E1")
fig3_plot_data <- fig3_data %>%
  mutate(direction = factor(if_else(direction == "Apathy → symptom", "Apathy→Symptom", "Symptom→Apathy"),
                            levels = names(FIG5_COLOURS)),
         interval = factor(if_else(interval == "Baseline → 2 years", "Baseline → 2yr", "2yr → 6yr"),
                           levels = c("Baseline → 2yr", "2yr → 6yr")),
         p_bonf = pmin(1, p * 12),                       # Bonferroni-adjusted over the 12 cross-lagged paths
         mark = case_when(p_bonf < 0.001 ~ "***", p_bonf < 0.01 ~ "**", p_bonf < 0.05 ~ "*", TRUE ~ "NS"),
         mark_y = pmax(ci_hi, 0) + 0.02)
y_limits <- c(floor(min(fig3_plot_data$ci_lo) * 10) / 10, 0.48)

fig3_panel <- function(sym, tag, y_label = NULL) {
  d <- filter(fig3_plot_data, symptom == sym)
  dodge <- position_dodge(width = 0.8)
  ggplot(d, aes(x = interval, y = beta, fill = direction)) +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.5) +
    geom_col(position = dodge, width = 0.75) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), position = dodge, width = 0.2, linewidth = 0.5,
                  colour = "grey20") +
    geom_text(aes(y = mark_y, label = mark, size = I(if_else(mark == "NS", 3.6, 6))),
              position = dodge, vjust = 0) +
    scale_fill_manual(values = FIG5_COLOURS, drop = FALSE) +
    scale_y_continuous(limits = y_limits, breaks = seq(-0.1, 0.4, 0.1), expand = c(0, 0)) +
    labs(x = NULL, y = y_label, title = sym, tag = tag) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
          plot.tag = element_text(face = "bold", size = 14),
          axis.text = element_text(colour = "black", size = 12),
          axis.line = element_line(linewidth = 0.6),
          legend.title = element_blank(), legend.text = element_text(size = 13),
          legend.key.size = unit(0.6, "cm"))
}

no_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
fig3_final <- (fig3_panel(SYMPTOM_LABELS[["anhedonia"]], "a", "Standardised β (95% CI)") |
               fig3_panel(SYMPTOM_LABELS[["depressed_mood"]], "b") + no_y |
               fig3_panel(SYMPTOM_LABELS[["anxiety"]], "c") + no_y) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(OUT_DIR, "Fig3_cross_lagged_paths.pdf"), fig3_final,
       width = 10, height = 4.6, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig3_cross_lagged_paths.png"), fig3_final,
       width = 10, height = 4.6, dpi = 300, bg = "white")
cat("Figure 3 written:", file.path(OUT_DIR, "Fig3_cross_lagged_paths.pdf"), "(and .png)
")

# ==============================================================================
# SUPPLEMENTARY FIGURE S4: moved to g9_13_network_efa_factors.R
# ==============================================================================
# The symptom network figure is produced by g9_13_network_efa_factors.R.

# ==============================================================================
# DISPLAY-ITEM MAP
# ==============================================================================

map_file <- file.path(OUT_DIR, "display_item_map.csv")
new_rows <- tibble(
  new_item = "Figure 3",
  file = "Fig3_cross_lagged_paths.pdf",
  old_item = "Figure 5",
  script = "fig_3.R",
  data_source = "outputs/g9_03_02_cross_lagged_comparison.csv (sample all_510)",
  notes = "Bivariate CLPMs, N = 510, FIML; submitted Figure 5 style; beta with 95% CI; * = Bonferroni (alpha = 0.05/12), NS otherwise"
)

map <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else
  tibble(new_item = character(), file = character(), old_item = character(),
         script = character(), data_source = character(), notes = character())
map <- map %>% filter(!new_item %in% new_rows$new_item) %>% bind_rows(new_rows)
write_csv(map, map_file)

cat("\nFigure 3 paths (all 510):\n")
print(fig3_data %>% select(symptom, interval, direction, beta, ci_lo, ci_hi, bonferroni_sig) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))), n = Inf)
