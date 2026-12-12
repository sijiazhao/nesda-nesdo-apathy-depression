# ==============================================================================
# g2_efa_fig2_sfig2_sfig3_stab1.R
# Exploratory Factor Analysis on NESDO Baseline (Discovery Sample)
# ==============================================================================
#
# Analysis Plan DAP 25-43:
# "Structural dissociation of apathy, anhedonia, anxiety, and depression"
#
# Scales included:
#   - Starkstein Apathy Scale (14 items)
#   - Beck Anxiety Inventory (21 items)
#   - IDS-SR (27 items used)
#
# Workflow:
#   1. EFA on Baseline data (discovery sample)
#   2. Save bridge artifacts for CFA validation
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "psych", "lavaan", "GPArotation",
                       "corrplot", "ggtext", "patchwork")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

# Single output directory for all results
output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

config <- list(
  analysis_name = "NESDO_full_scales",
  min_primary_loading = 0.30,
  figure_dpi = 300,
  factor_selection_method = "parallel"
)

# Colour palette: Unified v2 (see outputs/manuscript/COLOR_SCHEME.md)
scale_colours <- list(
  Apathy = "#2e8b57",    # GREEN - Starkstein Apathy Scale
  BAI = "#e63946",       # RED - Beck Anxiety Inventory
  IDS = "#21b0fe"        # CYAN - IDS-SR
)

# Factor labels (based on EFA interpretation)
# These labels describe the content of each factor
factor_label_map <- c(
  "F1"  = "IDS Low Mood & Anhedonia",
  "F2"  = "BAI Fear",
  "F3"  = "BAI Tremor",
  "F4"  = "IDS+SAS Fatigue",
  "F5"  = "BAI Autonomic",
  "F6"  = "SAS Indifference & Inertia",
  "F7"  = "BAI Dizziness",
  "F8"  = "SAS Cognitive Apathy",
  "F9"  = "SAS Behavioural Apathy",
  "F10" = "IDS+BAI Somatic (Sleep)"
)

# ==============================================================================
# ITEM LABELS (Friendly Name: English Question)
# ==============================================================================

item_labels <- list(
  # Starkstein Apathy Scale (14 items) - Baseline prefix: AAss
  AAss01 = "AS1: Interested in learning new things?",
  AAss02 = "AS2: Does anything interest you?",
  AAss03 = "AS3: Concerned about your condition?",
  AAss04 = "AS4: Put much effort into things?",
  AAss05 = "AS5: Always looking for something to do?",
  AAss06 = "AS6: Plans and goals for the future?",
  AAss07 = "AS7: Do you have motivation?",
  AAss08 = "AS8: Energy for daily activities?",
  AAss09 = "AS9: Someone tells you what to do?",
  AAss10 = "AS10: Indifferent to things?",
  AAss11 = "AS11: Unconcerned with many things?",
  AAss12 = "AS12: Need a push to get started?",
  AAss13 = "AS13: Neither happy nor sad?",
  AAss14 = "AS14: Consider yourself apathetic?",

  # CFA standardized names
  AS01 = "AS1: Interested in learning new things?",
  AS02 = "AS2: Does anything interest you?",
  AS03 = "AS3: Concerned about your condition?",
  AS04 = "AS4: Put much effort into things?",
  AS05 = "AS5: Always looking for something to do?",
  AS06 = "AS6: Plans and goals for the future?",
  AS07 = "AS7: Do you have motivation?",
  AS08 = "AS8: Energy for daily activities?",
  AS09 = "AS9: Someone tells you what to do?",
  AS10 = "AS10: Indifferent to things?",
  AS11 = "AS11: Unconcerned with many things?",
  AS12 = "AS12: Need a push to get started?",
  AS13 = "AS13: Neither happy nor sad?",
  AS14 = "AS14: Consider yourself apathetic?",

  # Beck Anxiety Inventory (21 items)
  ABai01 = "BAI1: Numbness or tingling",
  ABai02 = "BAI2: Feeling hot",
  ABai03 = "BAI3: Wobbliness in legs",
  ABai04 = "BAI4: Unable to relax",
  ABai05 = "BAI5: Fear of worst happening",
  ABai06 = "BAI6: Dizzy or lightheaded",
  ABai07 = "BAI7: Heart pounding, racing",
  ABai08 = "BAI8: Unsteady",
  ABai09 = "BAI9: Terrified or afraid",
  ABai10 = "BAI10: Nervous",
  ABai11 = "BAI11: Feeling of choking",
  ABai12 = "BAI12: Hands trembling",
  ABai13 = "BAI13: Shaky, unsteady",
  ABai14 = "BAI14: Fear of losing control",
  ABai15 = "BAI15: Difficulty in breathing",
  ABai16 = "BAI16: Fear of dying",
  ABai17 = "BAI17: Scared",
  ABai18 = "BAI18: Indigestion",
  ABai19 = "BAI19: Faint, lightheaded",
  ABai20 = "BAI20: Face flushed",
  ABai21 = "BAI21: Hot, cold sweats",

  # CFA standardized BAI names
  BAI01 = "BAI1: Numbness or tingling",
  BAI02 = "BAI2: Feeling hot",
  BAI03 = "BAI3: Wobbliness in legs",
  BAI04 = "BAI4: Unable to relax",
  BAI05 = "BAI5: Fear of worst happening",
  BAI06 = "BAI6: Dizzy or lightheaded",
  BAI07 = "BAI7: Heart pounding, racing",
  BAI08 = "BAI8: Unsteady",
  BAI09 = "BAI9: Terrified or afraid",
  BAI10 = "BAI10: Nervous",
  BAI11 = "BAI11: Feeling of choking",
  BAI12 = "BAI12: Hands trembling",
  BAI13 = "BAI13: Shaky, unsteady",
  BAI14 = "BAI14: Fear of losing control",
  BAI15 = "BAI15: Difficulty in breathing",
  BAI16 = "BAI16: Fear of dying",
  BAI17 = "BAI17: Scared",
  BAI18 = "BAI18: Indigestion",
  BAI19 = "BAI19: Faint, lightheaded",
  BAI20 = "BAI20: Face flushed",
  BAI21 = "BAI21: Hot, cold sweats",

  # IDS-SR items
  aids01 = "IDS1: Falling asleep",
  aids02 = "IDS2: Sleep during the night",
  aids03 = "IDS3: Waking up too early",
  aids04 = "IDS4: Sleeping too much",
  aids05 = "IDS5: Feeling sad",
  aids06 = "IDS6: Feeling irritable",
  aids07 = "IDS7: Feeling anxious or tense",
  aids08 = "IDS8: Mood response to good events",
  aids10 = "IDS10: Quality of your mood",
  aids11 = "IDS11/12: Change in appetite",
  aids12 = "IDS13/14: Weight change",
  aids13 = "IDS15: Concentration/decision making",
  aids14 = "IDS16: View of myself",
  aids15 = "IDS17: View of my future",
  aids16 = "IDS18: Thoughts of death or suicide",
  aids17 = "IDS19: General interest",
  aids18 = "IDS20: Energy level",
  aids19 = "IDS21: Capacity for pleasure",
  aids20 = "IDS22: Interest in sex",
  aids21 = "IDS23: Feeling slowed down",
  aids22 = "IDS24: Feeling restless",
  aids23 = "IDS25: Aches and pains",
  aids24 = "IDS26: Other bodily symptoms",
  aids25 = "IDS27: Panic/phobic symptoms",
  aids26 = "IDS28: Constipation/diarrhea",
  aids27 = "IDS29: Interpersonal sensitivity",
  aids28 = "IDS30: Leaden paralysis/physical energy",

  # CFA standardized IDS names
  IDS01 = "IDS1: Falling asleep",
  IDS02 = "IDS2: Sleep during the night",
  IDS03 = "IDS3: Waking up too early",
  IDS04 = "IDS4: Sleeping too much",
  IDS05 = "IDS5: Feeling sad",
  IDS06 = "IDS6: Feeling irritable",
  IDS07 = "IDS7: Feeling anxious or tense",
  IDS08 = "IDS8: Mood response to good events",
  IDS10 = "IDS10: Quality of your mood",
  IDS11 = "IDS11/12: Change in appetite",
  IDS12 = "IDS13/14: Weight change",
  IDS13 = "IDS15: Concentration/decision making",
  IDS14 = "IDS16: View of myself",
  IDS15 = "IDS17: View of my future",
  IDS16 = "IDS18: Thoughts of death or suicide",
  IDS17 = "IDS19: General interest",
  IDS18 = "IDS20: Energy level",
  IDS19 = "IDS21: Capacity for pleasure",
  IDS20 = "IDS22: Interest in sex",
  IDS21 = "IDS23: Feeling slowed down",
  IDS22 = "IDS24: Feeling restless",
  IDS23 = "IDS25: Aches and pains",
  IDS24 = "IDS26: Other bodily symptoms",
  IDS25 = "IDS27: Panic/phobic symptoms",
  IDS26 = "IDS28: Constipation/diarrhea",
  IDS27 = "IDS29: Interpersonal sensitivity",
  IDS28 = "IDS30: Leaden paralysis/physical energy"
)

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

get_item_category <- function(var_name) {
  if (grepl("^AAss|^AS|^mass|^eass", var_name, ignore.case = TRUE)) return("Apathy")
  if (grepl("^ABai|^BAI|^mbai|^ebai", var_name, ignore.case = TRUE)) return("BAI")
  if (grepl("^aids|^mids|^eids|^IDS", var_name, ignore.case = TRUE)) return("IDS")
  return("Other")
}

get_item_label <- function(var_name) {
  label <- item_labels[[var_name]]
  if (is.null(label)) return(var_name)
  return(label)
}

create_coloured_label <- function(var_name, max_load = NULL, cutoff = 0.30) {
  category <- get_item_category(var_name)
  colour <- scale_colours[[category]]
  if (is.null(colour)) colour <- "black"
  label <- get_item_label(var_name)

  if (!is.null(max_load) && max_load < cutoff) {
    return(sprintf("<span style='color:gray'>%s [low]</span>", label))
  }
  sprintf("<span style='color:%s'>%s</span>", colour, label)
}

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("LOADING DATA\n")
cat(rep("=", 70), "\n", sep = "")

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)

cat("Baseline (Discovery):", nrow(baseline), "participants\n")

# ==============================================================================
# DEFINE SCALE ITEMS
# ==============================================================================

apathy_items_A <- paste0("AAss", sprintf("%02d", 1:14))
bai_items_A <- paste0("ABai", sprintf("%02d", 1:21))
ids_items_A <- c(paste0("aids", sprintf("%02d", 1:8)), paste0("aids", 10:28))

apathy_avail <- apathy_items_A[apathy_items_A %in% names(baseline)]
bai_avail <- bai_items_A[bai_items_A %in% names(baseline)]
ids_avail <- ids_items_A[ids_items_A %in% names(baseline)]

cat("\nItem Availability (Baseline):\n")
cat("  Apathy items:", length(apathy_avail), "/ 14\n")
cat("  BAI items:", length(bai_avail), "/ 21\n")
cat("  IDS items:", length(ids_avail), "/ 27\n")

# ==============================================================================
# PREPARE EFA DATA (BASELINE - DISCOVERY SAMPLE)
# ==============================================================================

all_items_A <- c(apathy_avail, bai_avail, ids_avail)
cat("  Total items for EFA:", length(all_items_A), "\n")

efa_data <- baseline %>%
  select(all_of(all_items_A)) %>%
  mutate(across(everything(), ~ifelse(. < 0, NA, .)))

n_complete <- sum(complete.cases(efa_data))
cat("  Complete cases:", n_complete, "(", round(100*n_complete/nrow(efa_data), 1), "%)\n")

# ==============================================================================
# PART 1: EXPLORATORY FACTOR ANALYSIS (BASELINE - DISCOVERY)
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("PART 1: EXPLORATORY FACTOR ANALYSIS (BASELINE - DISCOVERY SAMPLE)\n")
cat(rep("=", 70), "\n", sep = "")

# Open results file
sink(file.path(output_dir, "g2_efa_01_efa_results.txt"))

cat("EXPLORATORY FACTOR ANALYSIS - NESDO BASELINE (DISCOVERY SAMPLE)\n")
cat("Analysis Plan DAP 25-43\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat(rep("=", 70), "\n\n", sep = "")

cat("Scales included:\n")
cat("  - Starkstein Apathy Scale:", length(apathy_avail), "items\n")
cat("  - Beck Anxiety Inventory:", length(bai_avail), "items\n")
cat("  - IDS-SR:", length(ids_avail), "items\n")
cat("  - TOTAL:", length(all_items_A), "items\n\n")

# -----------------------------------------------------------------------------
# 1. Correlation Matrix Analysis
# -----------------------------------------------------------------------------

cat("1. CORRELATION MATRIX ANALYSIS\n")
cat(rep("-", 50), "\n", sep = "")

cor_matrix <- cor(efa_data, use = "pairwise.complete.obs")
cat("Correlation matrix computed for", ncol(efa_data), "items\n")
cat("N (pairwise complete):", nrow(efa_data), "\n\n")

kmo_result <- KMO(cor_matrix)
cat("Kaiser-Meyer-Olkin (KMO) Measure of Sampling Adequacy:\n")
cat("  Overall MSA:", round(kmo_result$MSA, 3), "\n")
cat("  Interpretation:",
    ifelse(kmo_result$MSA >= 0.9, "Marvelous (>0.9)",
    ifelse(kmo_result$MSA >= 0.8, "Meritorious (>0.8)",
    ifelse(kmo_result$MSA >= 0.7, "Middling (>0.7)",
    ifelse(kmo_result$MSA >= 0.6, "Mediocre (>0.6)", "Poor (<0.6)")))), "\n\n")

bartlett_result <- cortest.bartlett(cor_matrix, n = nrow(efa_data))
cat("Bartlett's Test of Sphericity:\n")
cat("  Chi-square:", round(bartlett_result$chisq, 2), "\n")
cat("  p-value:", format(bartlett_result$p.value, scientific = TRUE), "\n")
cat("  Interpretation:", ifelse(bartlett_result$p.value < 0.001,
                                "Significant - suitable for factor analysis\n\n",
                                "Not significant - caution advised\n\n"))

# -----------------------------------------------------------------------------
# 2. Parallel Analysis
# -----------------------------------------------------------------------------

cat("\n2. DETERMINING NUMBER OF FACTORS\n")
cat(rep("-", 50), "\n", sep = "")

set.seed(42)
pa_result <- fa.parallel(efa_data, fa = "fa", n.iter = 1000, show.legend = FALSE,
                          main = "Parallel analysis scree plot", plot = FALSE)
cat("Parallel Analysis suggests:", pa_result$nfact, "factors\n")

eigen_values <- eigen(cor_matrix)$values
n_kaiser <- sum(eigen_values > 1)
cat("Kaiser criterion (eigenvalue > 1):", n_kaiser, "factors\n")

n_factors_final <- pa_result$nfact
cat(sprintf("\nUsing Parallel Analysis: %d factors\n", n_factors_final))

# -----------------------------------------------------------------------------
# 3. Fit Final EFA Model
# -----------------------------------------------------------------------------

cat("\n\n3. FINAL FACTOR SOLUTION (", n_factors_final, " FACTORS)\n", sep = "")
cat(rep("-", 50), "\n", sep = "")
cat("Extraction: Maximum Likelihood (ML)\n")
cat("Rotation: Oblimin (oblique)\n\n")

efa_final <- fa(efa_data, nfactors = n_factors_final, rotate = "oblimin", fm = "ml")

cat("MODEL FIT INDICES:\n")
cat(sprintf("  Chi-square: %.2f\n", efa_final$STATISTIC))
cat(sprintf("  df: %d\n", efa_final$dof))
cat(sprintf("  RMSEA: %.3f [90%% CI: %.3f - %.3f]\n",
            efa_final$RMSEA[1], efa_final$RMSEA[2], efa_final$RMSEA[3]))
cat(sprintf("  TLI: %.3f\n", efa_final$TLI))
cat(sprintf("  BIC: %.2f\n", efa_final$BIC))

# Factor loadings
cat("\n\nFACTOR LOADINGS (Pattern Matrix):\n")
cat(sprintf("(Loadings < %.2f suppressed)\n\n", config$min_primary_loading))
print(efa_final$loadings, cutoff = config$min_primary_loading, sort = TRUE)

# Factor correlations
cat("\n\nFACTOR CORRELATIONS:\n")
if (!is.null(efa_final$Phi)) {
  print(round(efa_final$Phi, 3))
}

# Variance explained
cat("\n\nVARIANCE EXPLAINED:\n")
print(efa_final$Vaccounted)

sink()

cat("EFA results saved to:", file.path(output_dir, "g2_efa_01_efa_results.txt"), "\n")

# Save factor loadings to CSV
loadings_df <- as.data.frame(unclass(efa_final$loadings))
loadings_df$item <- rownames(loadings_df)
loadings_df$dominant_factor <- apply(abs(loadings_df[, 1:n_factors_final]), 1, which.max)
loadings_df$max_loading <- apply(abs(loadings_df[, 1:n_factors_final]), 1, max)
loadings_df$h2 <- efa_final$communality
loadings_df$category <- sapply(loadings_df$item, get_item_category)

factor_cols <- paste0("ML", 1:n_factors_final)
loadings_export <- loadings_df %>%
  mutate(low_loading = ifelse(max_loading < config$min_primary_loading, "Yes", "No")) %>%
  select(item, category, all_of(factor_cols), h2, dominant_factor, max_loading, low_loading) %>%
  mutate(across(where(is.numeric), ~round(., 3)))
write_csv(loadings_export, file.path(output_dir, "g2_efa_02_efa_loadings.csv"))
cat("Factor loadings saved to:", file.path(output_dir, "g2_efa_02_efa_loadings.csv"), "\n")

# Save factor correlations
if (!is.null(efa_final$Phi)) {
  factor_cor_df <- as.data.frame(round(efa_final$Phi, 3))
  colnames(factor_cor_df) <- paste0("F", 1:n_factors_final)
  factor_cor_df$Factor <- paste0("F", 1:n_factors_final)
  factor_cor_df <- factor_cor_df %>% select(Factor, everything())
  write_csv(factor_cor_df, file.path(output_dir, "g2_efa_03_efa_factor_correlations.csv"))
  cat("Factor correlations saved to:", file.path(output_dir, "g2_efa_03_efa_factor_correlations.csv"), "\n")

  # Inter-factor correlation heatmap (lower triangle)
  cor_long <- factor_cor_df %>%
    pivot_longer(-Factor, names_to = "Factor2", values_to = "r") %>%
    mutate(
      Factor  = factor(Factor,  levels = paste0("F", 1:n_factors_final)),
      Factor2 = factor(Factor2, levels = paste0("F", 1:n_factors_final))
    ) %>%
    filter(as.integer(Factor) >= as.integer(Factor2))

  factor_cor_plot <- ggplot(cor_long, aes(Factor2, Factor, fill = r)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", r)), size = 3.4) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                         midpoint = 0, limits = c(-1, 1)) +
    scale_y_discrete(limits = rev) +
    labs(x = NULL, y = NULL, fill = expression(rho)) +
    coord_fixed() +
    theme_classic(base_size = 12) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank()
    )

  ggsave(file.path(output_dir, "g2_efa_fig3_factor_correlation_heatmap.pdf"),
         plot = factor_cor_plot, width = 7, height = 6.5)
  cat("Factor correlation heatmap saved to:",
      file.path(output_dir, "g2_efa_fig3_factor_correlation_heatmap.pdf"), "\n")
}

# -----------------------------------------------------------------------------
# EFA FIGURE 1: Parallel Analysis Plot
# -----------------------------------------------------------------------------

cat("\n=== Generating EFA Figures ===\n")

# Extract parallel analysis data for ggplot
set.seed(42)
pa_plot_data <- fa.parallel(efa_data, fa = "fa", n.iter = 1000,
                            show.legend = FALSE, plot = FALSE)

# Build data frame for plotting
n_items <- length(pa_plot_data$fa.values)
pa_df <- tibble(
  factor = 1:n_items,
  actual = pa_plot_data$fa.values,
  simulated = pa_plot_data$fa.sim
)

# Number of factors by each criterion
n_parallel <- pa_plot_data$nfact
n_kaiser <- sum(eigen(cor(efa_data, use = "pairwise.complete.obs"))$values > 1)

# Focus on first 20 factors for readability
pa_df_plot <- pa_df %>% filter(factor <= 20)

scree_plot <- ggplot(pa_df_plot, aes(x = factor)) +
  # Simulated eigenvalue line (thin grey dashed, no dots)
  geom_line(aes(y = simulated), color = "gray60", linewidth = 0.5, linetype = "dashed") +
  # Actual eigenvalue line (thick red solid)
  geom_line(aes(y = actual), color = "#d62728", linewidth = 1.2) +
  geom_point(aes(y = actual), color = "#d62728", size = 2.2, shape = 16) +
  # Vertical line at retained factor count
  geom_vline(xintercept = n_parallel + 0.5, linetype = "dotted", color = "gray40", linewidth = 0.5) +
  # Annotate retained factors
  annotate("text", x = n_parallel + 0.7, y = max(pa_df_plot$actual) * 0.75,
           label = sprintf("Parallel analysis:\n%d factors retained", n_parallel),
           hjust = 0, size = 2.8, color = "gray30", lineheight = 0.9) +
  # Highlight the last retained factor point
  geom_point(data = pa_df_plot %>% filter(factor == n_parallel),
             aes(y = actual), color = "#d62728", size = 4, shape = 1, stroke = 1.2) +
  scale_x_continuous(breaks = seq(1, 20, by = 1), expand = expansion(mult = c(0.02, 0.05))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
  labs(
    title = sprintf("Parallel analysis of %d items from SAS, BAI, and IDS-SR", n_items),
    subtitle = sprintf(
      "NESDO baseline (n = %d) | ML extraction | 1,000 simulated datasets",
      nrow(efa_data)),
    x = "Factor number",
    y = "Eigenvalue"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 9, margin = margin(b = 2)),
    plot.subtitle = element_text(size = 7.5, color = "gray40", margin = margin(b = 6)),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(8, 10, 8, 8)
  )

# Add legend manually as annotation
scree_plot <- scree_plot +
  annotate("segment", x = 12.5, xend = 13.5, y = max(pa_df_plot$actual) * 0.95,
           yend = max(pa_df_plot$actual) * 0.95,
           color = "#d62728", linewidth = 1.2) +
  annotate("point", x = 13, y = max(pa_df_plot$actual) * 0.95,
           color = "#d62728", size = 2, shape = 16) +
  annotate("text", x = 13.8, y = max(pa_df_plot$actual) * 0.95,
           label = "Actual eigenvalues", hjust = 0, size = 2.5, color = "#d62728") +
  annotate("segment", x = 12.5, xend = 13.5, y = max(pa_df_plot$actual) * 0.88,
           yend = max(pa_df_plot$actual) * 0.88,
           color = "gray60", linewidth = 0.5, linetype = "dashed") +
  annotate("text", x = 13.8, y = max(pa_df_plot$actual) * 0.88,
           label = "Simulated (95th pctl.)", hjust = 0, size = 2.5, color = "gray60")

ggsave(file.path(output_dir, "g2_efa_fig1_parallel_analysis.pdf"), plot = scree_plot,
       width = 6, height = 3, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "g2_efa_fig1_parallel_analysis.png"), "\n")

# -----------------------------------------------------------------------------
# EFA FIGURE 2: Factor Loadings Heatmap
# -----------------------------------------------------------------------------

efa_loadings_long <- loadings_df %>%
  pivot_longer(cols = all_of(factor_cols), names_to = "Factor", values_to = "Loading") %>%
  mutate(
    Category = factor(category, levels = c("Apathy", "BAI", "IDS")),
    Factor = factor(Factor, levels = factor_cols)
  )

item_order_df <- loadings_df %>%
  arrange(dominant_factor, desc(max_loading))
item_order <- item_order_df$item

# Coloured labels: scale colour per item, gray for low-loading items
coloured_labels <- sapply(item_order_df$item, get_item_label)

label_colours <- sapply(item_order_df$item, function(x) {
  if (loadings_df[loadings_df$item == x, "max_loading"] < config$min_primary_loading) {
    return("gray60")
  }
  cat_name <- get_item_category(x)
  col <- scale_colours[[cat_name]]
  if (is.null(col)) "black" else col
})

# Build factor key annotation for the right margin
factor_key_lines <- sapply(1:n_factors_final, function(f) {
  if (paste0("F", f) %in% names(factor_label_map)) {
    sprintf("F%d: %s", f, factor_label_map[paste0("F", f)])
  } else {
    sprintf("F%d", f)
  }
})
factor_key_text <- paste(factor_key_lines, collapse = "\n")

factor_key_grob <- grid::textGrob(
  factor_key_text,
  x = 0, y = 1, hjust = 0, vjust = 1,
  gp = grid::gpar(fontsize = 10, lineheight = 1.1)
)

efa_heatmap <- efa_loadings_long %>%
  ggplot(aes(x = Factor, y = item)) +
  geom_tile(aes(fill = Loading), color = "white", linewidth = 0.3) +
  geom_text(
    aes(label = ifelse(abs(Loading) >= 0.3, sprintf("%.2f", Loading), "")),
    color = "black", size = 3.5
  ) +
  scale_fill_gradient2(
    name = "Loading",
    high = "#d73027", mid = "white", low = "#4575b4",
    midpoint = 0, limits = c(-1, 1)
  ) +
  scale_x_discrete(labels = function(x) {
    sprintf("F%s", gsub("ML", "", x))
  }) +
  scale_y_discrete(limits = rev(item_order), labels = rev(coloured_labels)) +
  annotation_custom(
    grob = factor_key_grob,
    xmin = n_factors_final + 1.8, xmax = n_factors_final + 1.8,
    ymin = 1, ymax = 20
  ) +
  coord_cartesian(clip = "off") +
  labs(
    title = sprintf("EFA factor loadings (%d-factor oblimin solution, item-level)",
                    n_factors_final),
    subtitle = sprintf("Discovery sample: NESDO baseline (n = %d) | %d items | Green = SAS, Red = BAI, Blue = IDS",
                       nrow(efa_data), length(all_items_A)),
    x = "Factor", y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 11, color = "gray40"),
    axis.text.x = element_text(face = "bold", size = 11, lineheight = 0.9),
    axis.text.y = element_text(size = 11, face = "bold", colour = rev(label_colours)),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.box = "vertical",
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(5, 100, 5, 5)
  )

ggsave(file.path(output_dir, "g2_efa_fig2_nesdo_efa_loadings.pdf"), plot = efa_heatmap,
       width = 10, height = 14, units = "in", dpi = config$figure_dpi)
cat("Saved:", file.path(output_dir, "g2_efa_fig2_nesdo_efa_loadings.png"), "\n")

# ==============================================================================
# BRIDGE ARTIFACTS (for the CFA scripts)
# ==============================================================================
# The CFA model is built from EFA results and saved as artifacts so that
# p03 can run independently without re-running EFA.
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SAVING BRIDGE ARTIFACTS FOR CFA VALIDATION\n")
cat(rep("=", 70), "\n", sep = "")

# Map EFA variable names to CFA standardized names
efa_to_cfa_name <- function(efa_name) {
  if (grepl("^AAss", efa_name)) {
    num <- as.integer(gsub("AAss", "", efa_name))
    return(sprintf("AS%02d", num))
  }
  if (grepl("^ABai", efa_name)) {
    num <- as.integer(gsub("ABai", "", efa_name))
    return(sprintf("BAI%02d", num))
  }
  if (grepl("^aids", efa_name)) {
    num <- as.integer(gsub("aids", "", efa_name))
    return(sprintf("IDS%02d", num))
  }
  return(efa_name)
}

# Build CFA model from EFA loadings
min_cfa_loading <- 0.30

cfa_assignments <- loadings_df %>%
  filter(max_loading >= min_cfa_loading) %>%
  mutate(cfa_item = sapply(item, efa_to_cfa_name)) %>%
  select(item, cfa_item, dominant_factor, max_loading, category)

cat(sprintf("  Items meeting loading threshold (>= %.2f): %d / %d\n",
            min_cfa_loading, nrow(cfa_assignments), nrow(loadings_df)))

# Build lavaan model syntax
cfa_model_lines <- character()
cfa_factor_labels <- character()

for (f in 1:n_factors_final) {
  factor_items <- cfa_assignments %>%
    filter(dominant_factor == f) %>%
    arrange(desc(max_loading))

  if (nrow(factor_items) >= 2) {
    factor_name <- sprintf("F%d", f)
    items_str <- paste(factor_items$cfa_item, collapse = " + ")
    cfa_model_lines <- c(cfa_model_lines, sprintf("  %s =~ %s", factor_name, items_str))

    if (factor_name %in% names(factor_label_map)) {
      cfa_factor_labels[factor_name] <- sprintf("F%d: %s", f, factor_label_map[factor_name])
    } else {
      scale_counts <- table(factor_items$category)
      dominant_scale <- names(which.max(scale_counts))
      cfa_factor_labels[factor_name] <- sprintf("F%d: %s", f, dominant_scale)
    }

    cat(sprintf("  F%d: %d items (%s)\n", f, nrow(factor_items), factor_label_map[factor_name]))
  } else {
    cat(sprintf("  F%d: SKIPPED (only %d items)\n", f, nrow(factor_items)))
  }
}

cfa_model <- paste(cfa_model_lines, collapse = "\n")
n_cfa_factors <- length(cfa_model_lines)

cat(sprintf("\nCFA Model: %d factors (from %d EFA factors)\n", n_cfa_factors, n_factors_final))

# Save CFA model syntax
writeLines(cfa_model, file.path(output_dir, "g2_efa_cfa_model_syntax.txt"))
cat("Saved:", file.path(output_dir, "g2_efa_cfa_model_syntax.txt"), "\n")

# Save factor assignments
write_csv(cfa_assignments, file.path(output_dir, "g2_efa_factor_assignments.csv"))
cat("Saved:", file.path(output_dir, "g2_efa_factor_assignments.csv"), "\n")

# Save factor labels
factor_labels_df <- tibble(
  factor = names(cfa_factor_labels),
  label = unname(cfa_factor_labels)
)
write_csv(factor_labels_df, file.path(output_dir, "g2_efa_factor_labels.csv"))
cat("Saved:", file.path(output_dir, "g2_efa_factor_labels.csv"), "\n")
