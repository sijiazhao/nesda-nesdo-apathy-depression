# ==============================================================================
# g9_14_factor_profiling_efa.R
# Factor predictor profiles with EFA-consistent factor scores
# (correction; old Figure 4 -> Supplementary Figure S8)
# ==============================================================================
#
# Problem corrected: g3_demographics_tab1_fig4.R built factor scores from an
# outdated item list that differs from the published EFA/CFA for F2, F3, F4,
# F5, F7 and F10 (F1, F6, F8, F9 were identical).
#
# Approach: the original script is executed unchanged except for two
# substitutions, so samples, covariates, standardisation, FDR and VIF checks
# stay exactly as published:
#   1. its `factor_items` list is replaced by the item sets in
#      outputs/g2_efa_factor_assignments.csv (54 items; same as
#      outputs/g2_efa_cfa_model_syntax.txt)
#   2. its `output_dir` is redirected to a temporary folder, so none of the
#      original outputs are overwritten
# Factor scores remain the unweighted mean of available items (original rule).
#
# Outputs
#   outputs/g9_14_01_glm_factor_predictors.csv
#   outputs/g9_14_02_comparison_with_original.csv
#   outputs/g9_14_03_education_z_tests.csv
#   outputs/figures/FigS08_factor_predictor_profiles.pdf
#   outputs/figures/FigS08_data.csv
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))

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

ORIGINAL_SCRIPT <- "g3_demographics_tab1_fig4.R"
ASSIGNMENTS     <- "outputs/g2_efa_factor_assignments.csv"
ORIGINAL_GLM    <- "outputs/g3_demographics_02_glm_factor_predictors.csv"
OUT             <- "outputs"
FIG_DIR         <- file.path(OUT, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

for (f in c(ORIGINAL_SCRIPT, ASSIGNMENTS, ORIGINAL_GLM)) {
  if (!file.exists(f)) stop("required file not found: ", f)
}

# ------------------------------------------------------------------------------
# EFA item sets (one list element per factor, F1-F10)
# ------------------------------------------------------------------------------

efa_items <- function(path) {
  a <- read_csv(path, show_col_types = FALSE)
  stopifnot(all(c("cfa_item", "dominant_factor") %in% names(a)), nrow(a) == 54)
  items <- split(a$cfa_item, paste0("F", a$dominant_factor))
  items[paste0("F", 1:10)]
}

#' Run an original script with replaced factor items and a temporary output dir.
#' @return the evaluation environment (all objects the script created)
run_with_efa_items <- function(script, items, tmp_dir) {
  code <- paste(readLines(script, warn = FALSE), collapse = "\n")

  # (?s): let . match newlines so the whole multi-line list() is replaced
  items_pattern <- "(?s)factor_items <- list\\(.*?\\n\\)\\n"
  matches <- gregexpr(items_pattern, code, perl = TRUE)[[1]]
  n_items_blocks <- sum(matches > 0)
  if (n_items_blocks != 1) stop("expected exactly one factor_items block, found ", n_items_blocks)
  code <- sub(items_pattern, "factor_items <- .efa_items\n", code, perl = TRUE)
  if (grepl("factor_items <- list(", code, fixed = TRUE)) stop("factor_items substitution failed")

  outdir_pattern <- 'output_dir <- "outputs"'
  if (lengths(regmatches(code, gregexpr(outdir_pattern, code, fixed = TRUE))) != 1) {
    stop("expected exactly one output_dir assignment in ", script)
  }
  code <- sub(outdir_pattern, 'output_dir <- .tmp_dir', code, fixed = TRUE)

  env <- new.env(parent = globalenv())
  env$.efa_items <- items
  env$.tmp_dir <- tmp_dir
  eval(parse(text = code), envir = env)
  if (!identical(env$factor_items, items)) stop("rerun did not use the EFA item sets")
  env
}

items <- efa_items(ASSIGNMENTS)
cat("EFA item sets:\n")
iwalk(items, ~ cat(sprintf("  %-3s (%d): %s\n", .y, length(.x), paste(.x, collapse = ", "))))

tmp_dir <- file.path(tempdir(), "g9_14")
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
env <- run_with_efa_items(ORIGINAL_SCRIPT, items, tmp_dir)

new_glm_file <- file.path(tmp_dir, "g3_demographics_02_glm_factor_predictors.csv")
if (!file.exists(new_glm_file)) stop("rerun did not produce the GLM output")
new_glm <- read_csv(new_glm_file, show_col_types = FALSE)
write_csv(new_glm, file.path(OUT, "g9_14_01_glm_factor_predictors.csv"))

# ------------------------------------------------------------------------------
# Comparison with the published (outdated-items) results
# ------------------------------------------------------------------------------

old_glm <- read_csv(ORIGINAL_GLM, show_col_types = FALSE)
comparison <- old_glm %>%
  select(Factor, Predictor, Beta_old = Beta, SE_old = SE, p_fdr_old = p_fdr, N_old = N) %>%
  full_join(new_glm %>% select(Factor, Predictor, Beta_new = Beta, SE_new = SE,
                               p_fdr_new = p_fdr, N_new = N),
            by = c("Factor", "Predictor")) %>%
  mutate(beta_change = Beta_new - Beta_old,
         fdr_sig_old = p_fdr_old < 0.05, fdr_sig_new = p_fdr_new < 0.05,
         items_changed = Factor %in% c("F2", "F3", "F4", "F5", "F7", "F10")) %>%
  arrange(factor(Factor, levels = paste0("F", 1:10)), Predictor)
write_csv(comparison, file.path(OUT, "g9_14_02_comparison_with_original.csv"))

# ------------------------------------------------------------------------------
# Education: F8 coefficient vs every other factor (Z-test for independent
# coefficients, as in the manuscript), old and new
# ------------------------------------------------------------------------------

education_z <- function(glm, version) {
  edu <- glm %>% filter(Predictor == "education")
  ref <- edu %>% filter(Factor == "F8")
  edu %>%
    filter(Factor != "F8") %>%
    transmute(version = version, comparison = paste("F8 vs", Factor),
              beta_F8 = ref$Beta, beta_other = Beta,
              z = (ref$Beta - Beta) / sqrt(ref$SE^2 + SE^2),
              p = 2 * pnorm(-abs(z)))
}
z_tests <- bind_rows(education_z(old_glm, "original items"), education_z(new_glm, "EFA items"))
write_csv(z_tests, file.path(OUT, "g9_14_03_education_z_tests.csv"))

# ------------------------------------------------------------------------------
# Supplementary Figure S8 (single panel, no title)
# ------------------------------------------------------------------------------

FACTOR_NAMES <- c(
  F1 = "F1\nDepressed mood\n& anhedonia", F2 = "F2\nFear\n", F3 = "F3\nTremor\n", F4 = "F4\nFatigue\n",
  F5 = "F5\nAutonomic\narousal", F6 = "F6\nIndifference\n& inertia", F7 = "F7\nDizziness\n",
  F8 = "F8\nCognitive\napathy", F9 = "F9\nBehavioural\napathy", F10 = "F10\nSleep/\nsomatic"
)
FACTOR_ORDER <- c("F6", "F8", "F9", "F1", "F10", "F2", "F3", "F5", "F7", "F4")
FACTOR_DOMAIN <- c(F6 = "Apathy (SAS)", F8 = "Apathy (SAS)", F9 = "Apathy (SAS)",
                   F1 = "Depression (IDS-SR)", F10 = "Depression (IDS-SR)",
                   F2 = "Anxiety (BAI)", F3 = "Anxiety (BAI)", F5 = "Anxiety (BAI)", F7 = "Anxiety (BAI)",
                   F4 = "Fatigue (IDS-SR + SAS)")
# project hues (outputs/manuscript/COLOR_SCHEME.md) in the shared palette (fig_S07.R)
DOMAIN_COLOURS <- c("Apathy (SAS)" = "#F2C14E", "Depression (IDS-SR)" = "#5B8FC9",
                    "Anxiety (BAI)" = "#E07A5F", "Fatigue (IDS-SR + SAS)" = "#81B29A")
PREDICTOR_NAMES <- c(age = "Age", female = "Female sex", education = "Education",
                     bmi = "BMI", n_chronic = "Chronic diseases", glucose = "Glucose",
                     apoe_e4 = "APOE ε4 carrier")

fig_data <- new_glm %>%
  filter(Predictor %in% names(PREDICTOR_NAMES)) %>%
  mutate(
    factor_id = Factor,
    factor_lab = factor(FACTOR_NAMES[Factor], levels = FACTOR_NAMES[FACTOR_ORDER]),
    predictor_lab = factor(PREDICTOR_NAMES[Predictor], levels = rev(PREDICTOR_NAMES)),
    stars = case_when(p_fdr < 0.001 ~ "***", p_fdr < 0.01 ~ "**", p_fdr < 0.05 ~ "*", TRUE ~ ""),
    cell_label = if_else(p_fdr < 0.05, sprintf("%.2f%s", Beta, stars), "")
  )
write_csv(fig_data %>% select(Factor, Predictor, Beta, SE, p_value, p_fdr, N, cell_label),
          file.path(FIG_DIR, "FigS08_data.csv"))

domain_band <- tibble(factor_lab = factor(FACTOR_NAMES[FACTOR_ORDER], levels = FACTOR_NAMES[FACTOR_ORDER]),
                      domain = FACTOR_DOMAIN[FACTOR_ORDER])
band_y <- length(PREDICTOR_NAMES) + 0.85

# Domain band drawn as coloured points above the columns (avoids a second fill scale)
fig <- ggplot(fig_data, aes(x = factor_lab, y = predictor_lab)) +
  geom_tile(aes(fill = Beta), colour = "white", linewidth = 0.7) +
  geom_text(aes(label = cell_label, colour = I(heat_text_colour(Beta, c(-0.3, 0.3)))),
            size = 3, fontface = "bold") +
  geom_point(data = domain_band, aes(x = factor_lab, y = band_y, colour = domain),
             inherit.aes = FALSE, shape = 15, size = 5) +
  scale_fill_gradient2(name = "β", low = "#4575b4", mid = "white", high = "#d73027",   # negative / positive
                       midpoint = 0, limits = c(-0.3, 0.3), oob = scales::squish) +
  scale_colour_manual(name = NULL, values = DOMAIN_COLOURS,
                      breaks = names(DOMAIN_COLOURS)) +
  scale_x_discrete(position = "top") +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.x.top = element_text(size = 8.5, colour = "black", lineheight = 1,
                                   margin = margin(b = 14)),
    axis.text.y = element_text(size = 10, colour = "black"),
    legend.position = "bottom", legend.box = "vertical",
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(10, 10, 5, 5)
  ) +
  guides(colour = guide_legend(nrow = 1, order = 1),
         fill = guide_colourbar(order = 2, barwidth = unit(4, "cm"), barheight = unit(0.3, "cm")))

ggsave(file.path(FIG_DIR, "FigS08_factor_predictor_profiles.pdf"), fig,
       width = 10, height = 4.8, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "FigS08_factor_predictor_profiles.png"), fig,
       width = 10, height = 4.8, dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# Display-item map
# ------------------------------------------------------------------------------

map_file <- file.path(FIG_DIR, "display_item_map.csv")
map_row <- tibble(
  new_item = "Supplementary Figure S8",
  file = "FigS08_factor_predictor_profiles.pdf",
  old_item = "Figure 4",
  script = "analysis/g9_14_factor_profiling_efa.R",
  data_source = "outputs/g9_14_01_glm_factor_predictors.csv",
  notes = paste("Factor scores now use the EFA item sets (g2_efa_factor_assignments.csv);",
                "the original used outdated items for F2, F3, F4, F5, F7, F10.",
                "Predictors z-scored, factor score on item-mean scale; cohort covariate; FDR-significant cells labelled.")
)
map <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else NULL
map <- bind_rows(if (!is.null(map)) filter(map, new_item != map_row$new_item), map_row)
write_csv(map, map_file)

# ------------------------------------------------------------------------------
# Key numbers
# ------------------------------------------------------------------------------

key <- comparison %>%
  filter((Predictor == "female" & Factor %in% c("F6", "F9")) |
         (Predictor == "education" & Factor == "F8") |
         Predictor == "n_chronic")
cat("\nKey coefficients, original vs EFA items:\n")
print(key %>% select(Factor, Predictor, Beta_old, Beta_new, p_fdr_old, p_fdr_new) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
cat("\nEducation Z-tests (F8 vs other factors):\n")
print(z_tests %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
cat("\nDone.\n")
