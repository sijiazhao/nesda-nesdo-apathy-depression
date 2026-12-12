# ==============================================================================
# fig_2_S05_S06.R
# Figure 2, Supplementary Figures S5 and S6
# ==============================================================================
#
# Figure 2
#   EFA factor loadings, 62 items x 10 factors, NESDO baseline (N = 510;
#      ML, oblimin). Reuses the saved loadings (outputs/g2_efa_02_efa_loadings.csv);
#      the EFA is not re-run. Item labels use the official 30-item IDS-SR
#      numbering.
# Supplementary Figure S6
#   Partial Spearman correlations (95% bootstrap CIs) of apathy (SAS total and
#      the EFA apathy factors F6, F8, F9) with depression (IDS-SR, controlling for
#      anxiety, age, education) and with anxiety (BAI, controlling for depression,
#      age, education); pooled and by antidepressant use
#      (outputs/g9_07_01_partial_spearman.csv).
#
# Supplementary Figure S5
#   Zero-order Spearman correlations of the same apathy measures (SAS total, F6,
#   F8, F9) with IDS-SR and BAI totals, pooled (N = 2,469), from
#   outputs/g9_07_02_zero_order_spearman.csv. EFA factors are used
#   for consistency with Figure 2.
#
# Outputs (outputs/figures/):
#   Fig2_factor_loadings.pdf, Fig2_data.csv
#   FigS05_zero_order_correlations.pdf, FigS05_data.csv
#   FigS06_partial_correlations.pdf, FigS06_data.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

OUT_DIR <- "outputs/figures"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

LOADINGS_FILE <- "outputs/g2_efa_02_efa_loadings.csv"
PARTIAL_FILE  <- "outputs/g9_07_01_partial_spearman.csv"
ZERO_FILE     <- "outputs/g9_07_02_zero_order_spearman.csv"

for (f in c(LOADINGS_FILE, PARTIAL_FILE, ZERO_FILE)) {
  if (!file.exists(f)) stop("required input not found: ", f, " (run the g2 / g9_07 scripts first)")
}

LOADING_CUTOFF <- 0.30

# Questionnaire colours (yellow SAS = apathy, red BAI, blue IDS-SR) in the darker
# text tones of the shared palette (fig_S07.R)
SCALE_COLOURS <- c(SAS = "#B8860B", BAI = "#A84A33", `IDS-SR` = "#2F5F94")
TARGET_COLOURS <- c(Depression = "#5B8FC9", Anxiety = "#E07A5F")
DIVERGING <- c(negative = "#B5446E", positive = "#3E5C76")
# Loading colours of Figure 2, used for every heatmap
LOADING_HIGH <- "#d73027"
LOADING_LOW  <- "#4575b4"

# Cell-number colour on a diverging heatmap: rebuilds the cell fill exactly as
# scale_fill_gradient2() does (Lab interpolation, values clamped to the limits)
# and returns white text where it contrasts better with the fill than black.
heat_text_colour <- function(v, limits, low = "#B5446E", high = "#3E5C76") {
  pal <- scales::div_gradient_pal(low, "white", high, "Lab")
  x <- scales::rescale_mid(pmin(pmax(v, limits[1]), limits[2]), to = c(0, 1), from = limits, mid = 0)
  rgb <- grDevices::col2rgb(pal(x)) / 255
  lin <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  lum <- 0.2126 * lin[1, ] + 0.7152 * lin[2, ] + 0.0722 * lin[3, ]
  ifelse(!is.na(lum) & (1.05 / (lum + 0.05)) > ((lum + 0.05) / 0.05), "white", "black")
}
STRATUM_COLOURS <- c(`All participants` = "black",
                     `No antidepressant` = "grey55",
                     `Antidepressant` = "#E09F3E")   # amber: dark yellow is the SAS label colour in panel a

FACTOR_NAMES <- c(   # same capitalisation as Supplementary Figures S5, S7 and S8
  F1 = "F1 Depressed mood & anhedonia", F2 = "F2 Fear", F3 = "F3 Tremor", F4 = "F4 Fatigue",
  F5 = "F5 Autonomic arousal", F6 = "F6 Indifference & inertia", F7 = "F7 Dizziness",
  F8 = "F8 Cognitive apathy", F9 = "F9 Behavioural apathy", F10 = "F10 Sleep/somatic"
)

APATHY_MEASURES <- c(
  SAS_total               = "SAS total",
  F6_indifference_inertia = "F6 Indifference & inertia",
  F8_cognitive            = "F8 Cognitive apathy",
  F9_behavioural          = "F9 Behavioural apathy"
)

# Item labels: official 30-item IDS-SR numbering (data aids11 = items 11/12,
# aids12 = items 13/14, aids13-aids28 = items 15-30)
ITEM_TEXT <- c(
  AAss01 = "SAS 1 interested in learning", AAss02 = "SAS 2 anything interests you",
  AAss03 = "SAS 3 concerned about condition", AAss04 = "SAS 4 effort into things",
  AAss05 = "SAS 5 looking for something to do", AAss06 = "SAS 6 plans and goals",
  AAss07 = "SAS 7 motivation", AAss08 = "SAS 8 energy for daily activities",
  AAss09 = "SAS 9 someone tells you what to do", AAss10 = "SAS 10 indifferent to things",
  AAss11 = "SAS 11 unconcerned with things", AAss12 = "SAS 12 need a push to start",
  AAss13 = "SAS 13 neither happy nor sad", AAss14 = "SAS 14 apathetic",
  ABai01 = "BAI 1 numbness, tingling", ABai02 = "BAI 2 feeling hot", ABai03 = "BAI 3 wobbly legs",
  ABai04 = "BAI 4 unable to relax", ABai05 = "BAI 5 fear of the worst", ABai06 = "BAI 6 dizzy",
  ABai07 = "BAI 7 heart pounding", ABai08 = "BAI 8 unsteady", ABai09 = "BAI 9 terrified",
  ABai10 = "BAI 10 nervous", ABai11 = "BAI 11 choking", ABai12 = "BAI 12 hands trembling",
  ABai13 = "BAI 13 shaky", ABai14 = "BAI 14 fear of losing control",
  ABai15 = "BAI 15 difficulty breathing", ABai16 = "BAI 16 fear of dying", ABai17 = "BAI 17 scared",
  ABai18 = "BAI 18 indigestion", ABai19 = "BAI 19 faint", ABai20 = "BAI 20 face flushed",
  ABai21 = "BAI 21 hot or cold sweats",
  aids01 = "IDS 1 falling asleep", aids02 = "IDS 2 sleep during the night",
  aids03 = "IDS 3 waking too early", aids04 = "IDS 4 sleeping too much", aids05 = "IDS 5 feeling sad",
  aids06 = "IDS 6 irritable", aids07 = "IDS 7 anxious or tense", aids08 = "IDS 8 mood reactivity",
  aids10 = "IDS 10 quality of mood", aids11 = "IDS 11/12 appetite change",
  aids12 = "IDS 13/14 weight change", aids13 = "IDS 15 concentration",
  aids14 = "IDS 16 view of myself", aids15 = "IDS 17 view of my future",
  aids16 = "IDS 18 death or suicide", aids17 = "IDS 19 general interest", aids18 = "IDS 20 energy",
  aids19 = "IDS 21 capacity for pleasure", aids20 = "IDS 22 interest in sex",
  aids21 = "IDS 23 slowed down", aids22 = "IDS 24 restless", aids23 = "IDS 25 aches and pains",
  aids24 = "IDS 26 other bodily symptoms", aids25 = "IDS 27 panic or phobic symptoms",
  aids26 = "IDS 28 constipation or diarrhoea", aids27 = "IDS 29 interpersonal sensitivity",
  aids28 = "IDS 30 leaden paralysis"
)

theme_figure <- function(base_size = 8) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text = element_text(colour = "black"),
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      plot.tag = element_text(face = "bold", size = base_size + 3)
    )
}

# ------------------------------------------------------------------------------
# Figure 2a: loading heatmap
# ------------------------------------------------------------------------------

loadings <- read_csv(LOADINGS_FILE, show_col_types = FALSE)
factor_cols <- paste0("ML", 1:10)
stopifnot(all(factor_cols %in% names(loadings)), nrow(loadings) == 62,
          all(loadings$item %in% names(ITEM_TEXT)))

# The saved CSV orders columns ML1-ML10 by name, but factor numbers F1-F10 are the
# column positions in the original psych output (dominant_factor). Recover the
# ML -> F mapping from each item's largest absolute loading and check it is 1:1.
ml_to_f <- loadings %>%
  mutate(argmax = factor_cols[apply(abs(as.matrix(across(all_of(factor_cols)))), 1, which.max)]) %>%
  distinct(argmax, dominant_factor)
if (nrow(ml_to_f) != 10 || anyDuplicated(ml_to_f$argmax) || anyDuplicated(ml_to_f$dominant_factor)) {
  stop("ML -> F factor mapping is not one-to-one; check g2_efa_02_efa_loadings.csv")
}
ML_TO_F <- setNames(paste0("F", ml_to_f$dominant_factor), ml_to_f$argmax)
cat("Factor mapping (ML -> F):", paste(names(ML_TO_F), ML_TO_F, sep = "->", collapse = ", "), "\n")

items <- loadings %>%
  mutate(
    scale = recode(category, Apathy = "SAS", BAI = "BAI", IDS = "IDS-SR"),
    label = ITEM_TEXT[item],
    label_colour = if_else(max_loading < LOADING_CUTOFF, "grey60", SCALE_COLOURS[scale])
  ) %>%
  arrange(dominant_factor, desc(max_loading))

panel_a_data <- items %>%
  select(item, label, scale, dominant_factor, max_loading, all_of(factor_cols)) %>%
  pivot_longer(all_of(factor_cols), names_to = "factor_ml", values_to = "loading") %>%
  mutate(factor = factor(ML_TO_F[factor_ml], levels = paste0("F", 1:10)),
         label = factor(label, levels = rev(items$label)))

write_csv(panel_a_data %>% select(-factor_ml), file.path(OUT_DIR, "Fig2_data.csv"))

# Figure 2 uses the design of g2_efa_fig2_sfig2_sfig3_stab1.R: item labels and
# questionnaire colours, red/blue loading scale, factor key on the right. Columns
# are the factor numbers used in the text, not the ML extraction order (ML -> F mapping above). No title: the
# legend carries it.
g2_lines <- readLines("g2_efa_fig2_sfig2_sfig3_stab1.R")
g2_block <- g2_lines[grep("^scale_colours <- list", g2_lines):(grep("^get_item_label <- function", g2_lines) + 4)]
g2_env <- new.env()
eval(parse(text = g2_block), envir = g2_env)   # scale_colours, item_labels, get_item_category, get_item_label
stopifnot(all(items$item %in% names(g2_env$item_labels)))

items <- items %>%
  mutate(orig_label = vapply(item, g2_env$get_item_label, ""),
         orig_colour = if_else(max_loading < LOADING_CUTOFF, "gray60",
                               unlist(g2_env$scale_colours[vapply(item, g2_env$get_item_category, "")])))
fig2_data <- panel_a_data %>%
  left_join(items %>% select(item, orig_label), by = "item") %>%
  mutate(orig_label = factor(orig_label, levels = rev(items$orig_label)))

factor_key <- paste(sprintf("%s: %s", names(FACTOR_NAMES), sub("^F[0-9]+ ", "", FACTOR_NAMES)), collapse = "\n")

fig2 <- ggplot(fig2_data, aes(x = factor, y = orig_label)) +
  geom_tile(aes(fill = loading), colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(abs(loading) >= LOADING_CUTOFF, sprintf("%.2f", loading), "")),
            colour = "black", size = 3.5) +
  scale_fill_gradient2(name = "Loading", high = LOADING_HIGH, mid = "white", low = LOADING_LOW,
                       midpoint = 0, limits = c(-1, 1)) +
  annotation_custom(grid::textGrob(factor_key, x = 0, y = 1, hjust = 0, vjust = 1,
                                   gp = grid::gpar(fontsize = 10, lineheight = 1.1)),
                    xmin = 11.8, xmax = 11.8, ymin = 1, ymax = 20) +
  coord_cartesian(clip = "off") +
  labs(x = "Factor", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(face = "bold", size = 11),
    axis.text.y = element_text(size = 11, face = "bold", colour = rev(items$orig_colour)),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(5, 190, 5, 5)
  )

# ------------------------------------------------------------------------------
# Figure 2b: partial correlations with EFA factors
# ------------------------------------------------------------------------------

partial <- read_csv(PARTIAL_FILE, show_col_types = FALSE)
stopifnot(all(c("stratum", "apathy_measure", "target", "n", "partial_rho", "ci_lo", "ci_hi") %in% names(partial)))

panel_b_data <- partial %>%
  filter(apathy_measure %in% names(APATHY_MEASURES)) %>%
  mutate(
    measure = factor(APATHY_MEASURES[apathy_measure], levels = rev(APATHY_MEASURES)),
    target = recode(target, depression_IDS = "Depression", anxiety_BAI = "Anxiety"),
    target = factor(target, levels = c("Depression", "Anxiety")),
    stratum = recode(stratum, pooled = "All participants",
                     not_on_antidepressant = "No antidepressant",
                     on_antidepressant = "Antidepressant"),
    stratum = factor(stratum, levels = names(STRATUM_COLOURS))
  )
stopifnot(nrow(panel_b_data) == 4 * 2 * 3)
write_csv(panel_b_data, file.path(OUT_DIR, "FigS06_data.csv"))

n_pooled <- unique(panel_b_data$n[panel_b_data$stratum == "All participants"])
fig_s6 <- ggplot(panel_b_data, aes(x = partial_rho, y = measure, colour = stratum)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi),
                  position = position_dodge(width = 0.6), size = 0.35, linewidth = 0.6) +
  facet_wrap(~ target, nrow = 1,
             labeller = as_labeller(c(Depression = "Depression (controlling for anxiety)",
                                      Anxiety = "Anxiety (controlling for depression)"))) +
  scale_colour_manual(values = STRATUM_COLOURS, name = NULL) +
  scale_x_continuous(limits = c(-0.1, 0.5), breaks = seq(-0.1, 0.5, 0.1)) +
  labs(x = "Partial Spearman ρ (95% CI)", y = NULL) +
  theme_figure(11) +
  theme(strip.text = element_text(face = "bold", size = 11), legend.text = element_text(size = 10))
stopifnot(all(panel_b_data$ci_lo >= -0.1), all(panel_b_data$ci_hi <= 0.5))   # nothing cut off

# ------------------------------------------------------------------------------
# Save Figure 2 and Supplementary Figure S6
# ------------------------------------------------------------------------------

ggsave(file.path(OUT_DIR, "Fig2_factor_loadings.pdf"), fig2, width = 11, height = 14, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig2_factor_loadings.png"), fig2, width = 11, height = 14, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "FigS06_partial_correlations.pdf"), fig_s6, width = 7.5, height = 3.6, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS06_partial_correlations.png"), fig_s6, width = 7.5, height = 3.6, dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# Supplementary Figure S5: zero-order correlations
# ------------------------------------------------------------------------------

zero <- read_csv(ZERO_FILE, show_col_types = FALSE)
s9_data <- zero %>%
  filter(apathy_measure %in% names(APATHY_MEASURES)) %>%
  mutate(
    measure = factor(APATHY_MEASURES[apathy_measure], levels = APATHY_MEASURES),
    target = factor(recode(target, IDS_total = "Depression", BAI_total = "Anxiety"),
                    levels = c("Depression", "Anxiety"))
  )
stopifnot(nrow(s9_data) == 8)
write_csv(s9_data, file.path(OUT_DIR, "FigS05_data.csv"))

fig_s9 <- ggplot(s9_data, aes(x = measure, y = rho, fill = target)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%.2f", rho)), position = position_dodge(width = 0.75),
            vjust = -0.4, size = 2.3) +
  scale_fill_manual(values = TARGET_COLOURS, name = NULL) +
  scale_y_continuous(limits = c(0, 0.7), expand = expansion(mult = c(0, 0.05))) +
  scale_x_discrete(labels = function(x) str_wrap(x, 12)) +
  labs(x = NULL, y = "Spearman ρ") +
  theme_figure(8) +
  theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))

ggsave(file.path(OUT_DIR, "FigS05_zero_order_correlations.pdf"), fig_s9,
       width = 3.6, height = 2.8, units = "in", device = cairo_pdf)   # compact
ggsave(file.path(OUT_DIR, "FigS05_zero_order_correlations.png"), fig_s9,
       width = 3.6, height = 2.8, units = "in", dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# Display-item map
# ------------------------------------------------------------------------------

map_file <- file.path(OUT_DIR, "display_item_map.csv")
new_rows <- tibble(
  new_item = c("Figure 2", "Supplementary Figure S5", "Supplementary Figure S6"),
  file = c("Fig2_factor_loadings.pdf", "FigS05_zero_order_correlations.pdf", "FigS06_partial_correlations.pdf"),
  old_item = c("Figure 2 (submitted design; columns relabelled to the text's factor numbers)",
               "Figure 3A (zero-order correlations)", "Figure 3B (partial correlations)"),
  script = "fig_2_S05_S06.R",
  data_source = c("g2_efa_02_efa_loadings.csv", "g9_07_02_zero_order_spearman.csv",
                  "g9_07_01_partial_spearman.csv"),
  notes = c("submitted colours and labels; columns now F1-F10 as in the text (submitted figure showed ML order)",
            "EFA factors replace the Pedersen domains of old Fig 3A; pooled N = 2,469",
            sprintf("EFA apathy factors; N = %s; x-axis -0.1 to 0.5", n_pooled))
)
existing <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else
  tibble(new_item = character(), file = character(), old_item = character(),
         script = character(), data_source = character(), notes = character())
write_csv(bind_rows(filter(existing, !new_item %in% c(new_rows$new_item, "Supplementary Figure S3", "Supplementary Figure S4")), new_rows), map_file)

cat("\nSaved Figure 2 and Supplementary Figure S6 to", OUT_DIR, "\n")
cat("Pooled N (panel b):", n_pooled, "\n")
print(panel_b_data %>% filter(stratum == "All participants") %>%
        select(measure, target, partial_rho, ci_lo, ci_hi) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))))
