# ==============================================================================
# g7_network_sfig4.R
# EBICglasso Network Analysis of EFA Factors and Biomarkers
# ==============================================================================
#
# Purpose: Estimate Gaussian Graphical Models (partial correlation networks)
# using EBICglasso regularization for the 10 EFA factors and
# demographic/biomarker variables, pooling NESDO + NESDA cohorts.
#
# Section A: Load and pool data
# Section B: Pooled network estimation and plotting
# Section C: Bootstrap stability analysis
# Section D: Centrality measures
#
# Output files:
#   - outputs/g7_network_fig1_pooled_network.pdf      (main network figure)
#   - outputs/g7_network_fig2_edge_stability.pdf       (bootstrap CIs)
#   - outputs/g7_network_fig3_centrality.pdf           (centrality measures)
#   - outputs/g7_network_01_edge_weights.csv
#   - outputs/g7_network_02_centrality_measures.csv
#   - outputs/g7_network_03_cs_coefficients.csv
#
# ==============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

required_packages <- c("tidyverse", "qgraph", "bootnet", "psych")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

config <- list(
  figure_dpi = 300,
  n_boots_edge = 1000,
  n_boots_case = 500,
  gamma = 0.5  # EBIC tuning parameter (standard default)
)

# ==============================================================================
# FACTOR DEFINITIONS (EFA, 10-factor oblimin solution)
# ==============================================================================

factor_items <- list(
  F1  = c("IDS05", "IDS06", "IDS07", "IDS08", "IDS10", "IDS13", "IDS14",
           "IDS15", "IDS16", "IDS17", "IDS19", "IDS21", "IDS22", "IDS25", "IDS27"),
  F2  = c("BAI04", "BAI05", "BAI09", "BAI10", "BAI14", "BAI16", "BAI17"),
  F3  = c("BAI01", "BAI03", "BAI08", "BAI12", "BAI13"),
  F4  = c("AS03", "AS08", "IDS04", "IDS18", "IDS28"),
  F5  = c("BAI02", "BAI07", "BAI18", "BAI20", "BAI21"),
  F6  = c("AS09", "AS10", "AS11", "AS12", "AS13", "AS14"),
  F7  = c("BAI06", "BAI11", "BAI15", "BAI19"),
  F8  = c("AS01", "AS02", "AS06"),
  F9  = c("AS04", "AS05", "AS07"),
  F10 = c("IDS01", "IDS02", "IDS03")
)

factor_labels <- c(
  "F1"  = "F1: IDS Low Mood & Anhedonia",
  "F2"  = "F2: BAI Fear",
  "F3"  = "F3: BAI Tremor",
  "F4"  = "F4: IDS+SAS Fatigue",
  "F5"  = "F5: BAI Autonomic",
  "F6"  = "F6: SAS Indifference & Inertia",
  "F7"  = "F7: BAI Dizziness",
  "F8"  = "F8: SAS Cognitive Apathy",
  "F9"  = "F9: SAS Behavioural Apathy",
  "F10" = "F10: IDS+BAI Somatic (Sleep)"
)

# Short labels for network nodes
factor_short <- c(
  "F1"  = "Low mood",
  "F2"  = "Fear",
  "F3"  = "Tremor",
  "F4"  = "Fatigue",
  "F5"  = "Autonomic",
  "F6"  = "Indifference",
  "F7"  = "Dizziness",
  "F8"  = "Cog. apathy",
  "F9"  = "Beh. apathy",
  "F10" = "Sleep"
)

# Node colour groups (F4 Fatigue = Mixed IDS+SAS, gets its own green)
factor_domain <- c(
  "F1" = "IDS", "F2" = "BAI", "F3" = "BAI", "F4" = "Mixed",
  "F5" = "BAI", "F6" = "SAS", "F7" = "BAI", "F8" = "SAS",
  "F9" = "SAS", "F10" = "IDS"
)

# Publication colour palette (matching venn diagram)
domain_colours <- c(
  "SAS"   = "#F5C542",  # Yellow - apathy factors (matches venn)
  "BAI"   = "#E8667A",  # Pink/red - anxiety factors (matches venn)
  "IDS"   = "#6B9BD2",  # Blue - depression factors (matches venn)
  "Mixed" = "#2e8b57",  # Green - fatigue (IDS+SAS mixed)
  "Bio"   = "#A0A0A0"   # Grey - biomarkers/demographics
)

# Demographic / health node labels (display names)
# Inflammation (CRP, IL-6) and pain are not included.
bio_display <- c(
  "Age"     = "Age",
  "Edu"     = "Education",
  "BMI"     = "BMI",
  "Chronic" = "Chronic dis."
)

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

clean_var <- function(x) ifelse(x < 0, NA, x)

find_var <- function(df, patterns, label = "") {
  for (p in patterns) {
    matches <- grep(p, names(df), ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) {
      cat(sprintf("  Found %s: %s\n", label, matches[1]))
      return(matches[1])
    }
  }
  cat(sprintf("  NOT FOUND: %s\n", label))
  return(NULL)
}

prepare_items <- function(df, apathy_prefix, bai_prefix, ids_prefix) {
  apathy_old <- paste0(apathy_prefix, sprintf("%02d", 1:14))
  bai_old <- paste0(bai_prefix, sprintf("%02d", 1:21))
  ids_old <- c(paste0(ids_prefix, sprintf("%02d", 1:8)), paste0(ids_prefix, 10:28))

  apathy_new <- paste0("AS", sprintf("%02d", 1:14))
  bai_new <- paste0("BAI", sprintf("%02d", 1:21))
  ids_new <- c(paste0("IDS", sprintf("%02d", 1:8)), paste0("IDS", 10:28))

  df_out <- df %>% select(any_of(c(apathy_old, bai_old, ids_old)))

  for (i in 1:14) {
    if (apathy_old[i] %in% names(df_out))
      names(df_out)[names(df_out) == apathy_old[i]] <- apathy_new[i]
  }
  for (i in 1:21) {
    if (bai_old[i] %in% names(df_out))
      names(df_out)[names(df_out) == bai_old[i]] <- bai_new[i]
  }
  for (i in seq_along(ids_old)) {
    if (ids_old[i] %in% names(df_out))
      names(df_out)[names(df_out) == ids_old[i]] <- ids_new[i]
  }

  df_out %>% mutate(across(everything(), ~ifelse(. < 0, NA, .)))
}

compute_all_factors <- function(item_df) {
  scores <- tibble(.rows = nrow(item_df))
  for (f_name in names(factor_items)) {
    items <- factor_items[[f_name]]
    avail <- items[items %in% names(item_df)]
    if (length(avail) > 0) {
      scores[[f_name]] <- rowMeans(item_df[, avail, drop = FALSE], na.rm = TRUE)
    }
  }
  scores
}

# ==============================================================================
# SECTION A: LOAD AND POOL DATA
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION A: LOAD AND POOL NESDO + NESDA\n")
cat(rep("=", 70), "\n", sep = "")

# --- NESDO baseline ---
cat("\n--- NESDO baseline ---\n")
baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv",
                      show_col_types = FALSE)
cat(sprintf("  Raw N = %d\n", nrow(baseline)))

nesdo_items <- prepare_items(baseline, "AAss", "ABai", "aids")
nesdo_factors <- compute_all_factors(nesdo_items)

var_gebdat <- find_var(baseline, c("^Gebdat$"), "Birth date")
if (!is.null(var_gebdat)) {
  baseline$age_computed <- as.numeric(
    difftime(as.Date("2008-06-01"), as.Date(baseline[[var_gebdat]]), units = "days")
  ) / 365.25
}

var_edu     <- find_var(baseline, c("^Opleidin$", "^Opleiding$"), "Education")
var_bmi     <- find_var(baseline, c("^abmi$", "^Abmi$"), "BMI")
var_chronic <- find_var(baseline, c("^anumdisease$", "^anumdisease2$"), "Chronic diseases")

nesdo_bio <- tibble(
  Age     = baseline$age_computed,
  Edu     = clean_var(baseline[[var_edu]]),
  BMI     = clean_var(baseline[[var_bmi]]),
  Chronic = clean_var(baseline[[var_chronic]])
)

nesdo_pooled <- bind_cols(nesdo_factors, nesdo_bio) %>%
  mutate(Cohort = "NESDO")

# --- NESDA Wave E ---
cat("\n--- NESDA Wave E ---\n")
nesda_a <- read_csv("../data_cleaned/nesda/b1_01_wave_A_baseline.csv",
                     show_col_types = FALSE)
nesda_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv",
                     show_col_types = FALSE)
nesda_merged <- nesda_e %>%
  left_join(nesda_a %>% select(pident, Sexe, Age, aeducat), by = "pident")
nesda_merged$age_wave_e <- nesda_merged$Age + 6
cat(sprintf("  Raw N = %d\n", nrow(nesda_merged)))

nesda_items <- prepare_items(nesda_merged, "eass", "ebai", "eids")
nesda_factors <- compute_all_factors(nesda_items)

var_nesda_chronic <- find_var(nesda_merged, c("^enumdisease$"), "NESDA chronic diseases")

nesda_bio <- tibble(
  Age     = nesda_merged$age_wave_e,
  Edu     = clean_var(nesda_merged$aeducat),
  BMI     = clean_var(nesda_merged$ebmi),
  Chronic = if (!is.null(var_nesda_chronic)) clean_var(nesda_merged[[var_nesda_chronic]]) else NA_real_
)

nesda_pooled <- bind_cols(nesda_factors, nesda_bio) %>%
  mutate(Cohort = "NESDA")

# --- Pool ---
pooled <- bind_rows(nesdo_pooled, nesda_pooled)

# Select network variables (all columns except Cohort)
net_vars <- setdiff(names(pooled), "Cohort")
pooled_net <- pooled %>%
  select(all_of(net_vars)) %>%
  filter(complete.cases(.))

cat(sprintf("\n--- Pooled sample ---\n"))
cat(sprintf("  Total pooled: N = %d (complete cases)\n", nrow(pooled_net)))
cat(sprintf("  NESDO: %d, NESDA: %d\n",
            sum(pooled$Cohort == "NESDO" & complete.cases(pooled[, net_vars])),
            sum(pooled$Cohort == "NESDA" & complete.cases(pooled[, net_vars]))))
cat(sprintf("  Network nodes: %d\n", ncol(pooled_net)))

# ==============================================================================
# SECTION B: POOLED NETWORK ESTIMATION AND PLOTTING
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION B: POOLED EBICglasso NETWORK\n")
cat(rep("=", 70), "\n", sep = "")

# --- Node properties ---
node_names <- names(pooled_net)
n_nodes <- length(node_names)

# Display labels
node_labels <- character(n_nodes)
for (i in seq_along(node_names)) {
  nm <- node_names[i]
  if (nm %in% names(factor_short)) {
    node_labels[i] <- factor_short[nm]
  } else if (nm %in% names(bio_display)) {
    node_labels[i] <- bio_display[nm]
  } else {
    node_labels[i] <- nm
  }
}

# Colours
node_colours <- character(n_nodes)
for (i in seq_along(node_names)) {
  nm <- node_names[i]
  if (nm %in% names(factor_domain)) {
    node_colours[i] <- domain_colours[factor_domain[nm]]
  } else {
    node_colours[i] <- domain_colours["Bio"]
  }
}

# Domain groups
node_groups <- character(n_nodes)
group_labels <- c(
  "SAS"   = "Apathy (SAS)",
  "BAI"   = "Anxiety (BAI)",
  "IDS"   = "Depression (IDS)",
  "Mixed" = "Fatigue (IDS+SAS)",
  "Bio"   = "Demographics/health"
)
for (i in seq_along(node_names)) {
  nm <- node_names[i]
  if (nm %in% names(factor_domain)) {
    node_groups[i] <- group_labels[factor_domain[nm]]
  } else {
    node_groups[i] <- group_labels["Bio"]
  }
}

# --- Estimate network ---
cat("Estimating pooled EBICglasso network...\n")

pooled_network <- estimateNetwork(
  pooled_net,
  default = "EBICglasso",
  tuning = config$gamma,
  corMethod = "cor_auto"
)

n_possible <- n_nodes * (n_nodes - 1) / 2
n_nonzero <- sum(pooled_network$graph[upper.tri(pooled_network$graph)] != 0)
cat(sprintf("  %d nodes, %d non-zero edges (of %d possible, %.1f%% sparse)\n",
            n_nodes, n_nonzero, n_possible,
            100 * (1 - n_nonzero / n_possible)))

# --- Publication-quality network plot ---
cat("Plotting pooled network...\n")

# Compute layout (spring with Fruchterman-Reingold)
set.seed(42)
layout_obj <- qgraph(pooled_network$graph,
                      layout = "spring",
                      repulsion = 1.8,
                      DoNotPlot = TRUE)
net_layout <- layout_obj$layout

# Node sizes: factors larger, biomarkers smaller
node_sizes <- ifelse(node_names %in% names(factor_domain), 7.5, 5.5)

# Label colours: white on dark nodes, black on light (yellow, grey)
label_colors <- ifelse(node_colours %in% c(domain_colours["BAI"], domain_colours["IDS"],
                                            domain_colours["Mixed"]),
                       "white", "black")

max_abs_edge <- max(abs(pooled_network$graph))

# Use layout() to create a plotting region with a bottom legend strip
pooled_n <- nrow(pooled_net)

pdf(file.path(output_dir, "g7_network_fig1_pooled_network.pdf"), width = 7.2, height = 7)

# Network on left, legend on right
layout(matrix(c(1, 2), ncol = 2), widths = c(5.2, 2))

# Panel 1: Network
par(mar = c(0, 0, 2.5, 0))

qgraph(pooled_network$graph,
       layout = net_layout,
       labels = node_labels,
       color = node_colours,
       label.color = "black",
       posCol = "#2166ac",
       negCol = "#b2182b",
       negDashed = FALSE,
       edge.width = 0.8,
       esize = 10,
       maximum = max_abs_edge,
       threshold = 0.02,
       fade = TRUE,
       trans = TRUE,
       vsize = node_sizes,
       label.cex = 0.75,
       label.scale = FALSE,
       label.font = 2,
       borders = FALSE,
       shape = ifelse(node_names %in% names(factor_domain), "circle", "square"),
       legend = FALSE,
       title = "",
       filetype = "",
       mar = c(2, 2, 2, 2))

mtext(sprintf("EBICglasso partial correlation network (pooled NESDO + NESDA, N = %s)",
              format(pooled_n, big.mark = ",")),
      side = 3, line = 0.5, cex = 0.8, font = 2)

# Panel 2: Legend (right side, vertical)
par(mar = c(2, 0, 2, 0.5))
plot.new()

legend(x = 0.0, y = 0.6,
       legend = c("Apathy (SAS)", "Anxiety (BAI)", "Depression (IDS)",
                  "Fatigue (IDS+SAS)", "Demographics /\nhealth",
                  "", "Positive partial r", "Negative partial r"),
       pt.bg = c(domain_colours["SAS"], domain_colours["BAI"],
                 domain_colours["IDS"], domain_colours["Mixed"],
                 domain_colours["Bio"], NA, NA, NA),
       col = c(rep("grey40", 5), NA, "#2166ac", "#b2182b"),
       pch = c(21, 21, 21, 21, 22, NA, NA, NA),
       lty = c(NA, NA, NA, NA, NA, NA, 1, 1),
       lwd = c(NA, NA, NA, NA, NA, NA, 2.5, 2.5),
       pt.cex = 1.5,
       cex = 0.7,
       bty = "n",
       ncol = 1,
       x.intersp = 0.8,
       y.intersp = 1.3,
       xjust = 0,
       seg.len = 2)

dev.off()
cat("Saved:", file.path(output_dir, "g7_network_fig1_pooled_network.pdf"), "\n")

# ==============================================================================
# SECTION C: BOOTSTRAP STABILITY
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION C: BOOTSTRAP STABILITY\n")
cat(rep("=", 70), "\n", sep = "")

# --- Edge weight bootstrap (nonparametric) ---
cat(sprintf("Running nonparametric bootstrap (%d iterations)...\n", config$n_boots_edge))

set.seed(42)
boot_edges <- bootnet(pooled_network,
                       nBoots = config$n_boots_edge,
                       type = "nonparametric",
                       nCores = 1)

cat("Plotting edge stability...\n")

p_edge <- plot(boot_edges, labels = FALSE, order = "sample",
               CIstyle = "quantiles") +
  ggtitle("Bootstrapped edge weight 95% confidence intervals (pooled NESDO + NESDA)") +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 7),
    axis.text.x = element_text(size = 9),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3)
  )

ggsave(file.path(output_dir, "g7_network_fig2_edge_stability.pdf"),
       plot = p_edge, width = 7.2, height = 5, dpi = config$figure_dpi,
       bg = "white")
cat("Saved:", file.path(output_dir, "g7_network_fig2_edge_stability.png"), "\n")

# --- Centrality stability (case-dropping) ---
cat(sprintf("Running case-dropping bootstrap (%d iterations)...\n", config$n_boots_case))

set.seed(42)
boot_case <- bootnet(pooled_network,
                      nBoots = config$n_boots_case,
                      type = "case",
                      nCores = 1,
                      statistics = c("strength", "closeness", "betweenness"))

# CS-coefficient
cs_results <- corStability(boot_case)
cat("\nCS-coefficients:\n")
print(cs_results)

cs_df <- tibble(
  Measure = c("strength", "closeness", "betweenness"),
  CS_coefficient = NA_real_
)
for (i in seq_along(cs_df$Measure)) {
  m <- cs_df$Measure[i]
  if (m %in% names(cs_results)) {
    cs_df$CS_coefficient[i] <- as.numeric(cs_results[m])
  } else if (length(cs_results) >= i) {
    cs_df$CS_coefficient[i] <- as.numeric(cs_results[i])
  }
}
write_csv(cs_df, file.path(output_dir, "g7_network_03_cs_coefficients.csv"))
cat("Saved:", file.path(output_dir, "g7_network_03_cs_coefficients.csv"), "\n")

# ==============================================================================
# SECTION D: CENTRALITY MEASURES
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SECTION D: CENTRALITY MEASURES\n")
cat(rep("=", 70), "\n", sep = "")

# Compute centrality
cent <- centrality_auto(pooled_network$graph)

# Build centrality table
centrality_df <- tibble(
  Node = node_names,
  Label = node_labels,
  Domain = node_groups,
  Strength = cent$node.centrality$Strength,
  Betweenness = cent$node.centrality$Betweenness,
  Closeness = cent$node.centrality$Closeness
) %>%
  arrange(desc(Strength))

cat("\nCentrality measures (ordered by strength):\n")
print(centrality_df, n = 25)

write_csv(centrality_df, file.path(output_dir, "g7_network_02_centrality_measures.csv"))
cat("\nSaved:", file.path(output_dir, "g7_network_02_centrality_measures.csv"), "\n")

# --- Publication-quality centrality plot ---
cat("Plotting centrality measures...\n")

# Reshape for ggplot
cent_long <- centrality_df %>%
  select(Label, Domain, Strength, Betweenness, Closeness) %>%
  pivot_longer(cols = c(Strength, Betweenness, Closeness),
               names_to = "Measure", values_to = "Value") %>%
  # Standardise within each measure for comparability
  group_by(Measure) %>%
  mutate(z_Value = (Value - mean(Value)) / sd(Value)) %>%
  ungroup() %>%
  mutate(
    Measure = factor(Measure, levels = c("Strength", "Betweenness", "Closeness")),
    Label = factor(Label, levels = centrality_df$Label)  # order by strength
  )

# Determine node fill colours based on domain
label_colours <- setNames(
  centrality_df$Domain %>%
    recode(
      "Apathy (SAS)" = unname(domain_colours["SAS"]),
      "Anxiety (BAI)" = unname(domain_colours["BAI"]),
      "Depression (IDS)" = unname(domain_colours["IDS"]),
      "Fatigue (IDS+SAS)" = unname(domain_colours["Mixed"]),
      "Demographics/biomarkers" = unname(domain_colours["Bio"])
    ),
  centrality_df$Label
)

p_cent <- ggplot(cent_long, aes(x = z_Value, y = Label)) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = z_Value, y = Label, yend = Label),
               color = "grey80", linewidth = 0.3) +
  geom_point(aes(fill = Domain), shape = 21, size = 2.2, stroke = 0.3, color = "grey30") +
  scale_fill_manual(
    values = c(
      "Apathy (SAS)" = unname(domain_colours["SAS"]),
      "Anxiety (BAI)" = unname(domain_colours["BAI"]),
      "Depression (IDS)" = unname(domain_colours["IDS"]),
      "Fatigue (IDS+SAS)" = unname(domain_colours["Mixed"]),
      "Demographics/biomarkers" = unname(domain_colours["Bio"])
    ),
    name = NULL
  ) +
  facet_wrap(~Measure, nrow = 1) +
  labs(
    x = "Standardised centrality",
    y = NULL
  ) +
  theme_minimal(base_size = 8) +
  theme(
    strip.text = element_text(face = "bold", size = 8),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.2),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 7, color = "grey20"),
    axis.text.x = element_text(size = 6.5, color = "grey40"),
    axis.title.x = element_text(size = 7, color = "grey30"),
    legend.position = "bottom",
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(0.35, "cm"),
    legend.margin = margin(t = -2, b = 0),
    plot.margin = margin(t = 4, r = 6, b = 2, l = 2),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    panel.spacing = unit(0.8, "lines")
  )

ggsave(file.path(output_dir, "g7_network_fig3_centrality.pdf"),
       plot = p_cent, width = 6, height = 2, dpi = config$figure_dpi,
       bg = "white")
cat("Saved:", file.path(output_dir, "g7_network_fig3_centrality.png"), "\n")

# ==============================================================================
# SAVE EDGE WEIGHT MATRIX
# ==============================================================================

cat("\n--- Saving edge weight matrix ---\n")

edge_matrix <- as.data.frame(pooled_network$graph)
colnames(edge_matrix) <- node_labels
edge_matrix <- bind_cols(tibble(Node = node_labels), edge_matrix)

write_csv(edge_matrix, file.path(output_dir, "g7_network_01_edge_weights.csv"))
cat("Saved:", file.path(output_dir, "g7_network_01_edge_weights.csv"), "\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("SUMMARY\n")
cat(rep("=", 70), "\n", sep = "")
cat(sprintf("Pooled network: %d nodes, %d non-zero edges (of %d possible)\n",
            n_nodes, n_nonzero, n_possible))

# Top 10 edges
edge_vals <- pooled_network$graph[upper.tri(pooled_network$graph)]
edge_row <- row(pooled_network$graph)[upper.tri(pooled_network$graph)]
edge_col <- col(pooled_network$graph)[upper.tri(pooled_network$graph)]

edge_df <- tibble(
  Node1 = node_labels[edge_row],
  Node2 = node_labels[edge_col],
  Weight = edge_vals
) %>%
  filter(Weight != 0) %>%
  arrange(desc(abs(Weight)))

cat("\nTop 10 strongest edges:\n")
print(head(edge_df, 10))

cat("\nCS-coefficient summary (recommended >= 0.25, preferably >= 0.5):\n")
print(cs_df)

cat("\n--- Done ---\n")
