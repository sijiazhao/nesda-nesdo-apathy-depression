# ==============================================================================
# g9_13_network_efa_factors.R
# Network analysis with EFA-consistent factor scores
# ==============================================================================
#
# g7_network_sfig4.R built its factor scores from an older item set that differs
# from the published EFA/CFA for F2, F3, F4, F5, F7 and F10 (F1, F6, F8, F9
# match). This script defines every factor exactly as in the published
# confirmatory model (outputs/g2_efa_cfa_model_syntax.txt; 54 items; checked
# against outputs/g2_efa_factor_assignments.csv) and otherwise repeats g7
# unchanged: pooled NESDO baseline + NESDA Wave E, 14 nodes (10 factors + age,
# education, BMI, chronic disease count), complete cases, cor_auto, EBICglasso
# (gamma 0.5), nonparametric edge bootstrap (1,000) and case-dropping bootstrap
# (500), set.seed(42), unweighted item means with no minimum-item rule (as g7).
#
# Change from g7 beyond the item sets: centrality is reported as
# strength and expected influence (closeness and betweenness dropped), and the
# case-dropping bootstrap estimates CS-coefficients for both.
#
# Outputs
#   outputs/g9_13_01_edge_weights.csv
#   outputs/g9_13_02_centrality_strength_ei.csv
#   outputs/g9_13_03_cs_coefficients.csv
#   outputs/g9_13_04_edge_accuracy.csv
#   outputs/g9_13_05_comparison_with_original.csv
#   outputs/figures/FigS07_network_centrality.csv, FigS07_panel_c_stability.csv
#       (data for Supplementary Figure S7, drawn by fig_S07.R)
#   outputs/figures/display_item_map.csv            (S4 rows updated)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(qgraph)
  library(bootnet)
  library(patchwork)
  library(ggplotify)
})

OUT <- "outputs"
FIG_DIR <- file.path(OUT, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_13_%02d_%s.csv", n, name))

CONFIG <- list(n_boots_edge = 1000, n_boots_case = 500, gamma = 0.5, seed = 42)

read_required <- function(path) {
  if (!file.exists(path)) stop("required file not found: ", path, call. = FALSE)
  read_csv(path, show_col_types = FALSE)
}

clean_var <- function(x) ifelse(x < 0, NA, x)

# ------------------------------------------------------------------------------
# Factor definitions from the published CFA syntax
# ------------------------------------------------------------------------------

parse_cfa_syntax <- function(path) {
  if (!file.exists(path)) stop("CFA syntax not found: ", path, call. = FALSE)
  lines <- str_trim(readLines(path))
  lines <- lines[str_detect(lines, "=~")]
  items <- map(lines, ~ str_trim(str_split(str_split(.x, "=~")[[1]][2], "\\+")[[1]]))
  names(items) <- str_trim(map_chr(lines, ~ str_split(.x, "=~")[[1]][1]))
  items
}

FACTOR_ITEMS <- parse_cfa_syntax(file.path(OUT, "g2_efa_cfa_model_syntax.txt"))
stopifnot(setequal(names(FACTOR_ITEMS), paste0("F", 1:10)),
          sum(lengths(FACTOR_ITEMS)) == 54,
          !anyDuplicated(unlist(FACTOR_ITEMS)))

# Cross-check against the assignment table (54 rows, one factor per item)
assign_tbl <- read_required(file.path(OUT, "g2_efa_factor_assignments.csv"))
syntax_tbl <- enframe(FACTOR_ITEMS, name = "factor", value = "cfa_item") %>% unnest(cfa_item)
check <- assign_tbl %>% select(cfa_item, dominant_factor) %>%
  inner_join(syntax_tbl, by = "cfa_item")
stopifnot(nrow(check) == 54, all(paste0("F", check$dominant_factor) == check$factor))

# Old g7 item sets, kept only to document the difference
OLD_FACTOR_ITEMS <- list(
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
item_changes <- map_dfr(names(FACTOR_ITEMS), function(f) tibble(
  factor = f,
  identical = setequal(FACTOR_ITEMS[[f]], OLD_FACTOR_ITEMS[[f]]),
  added = paste(setdiff(FACTOR_ITEMS[[f]], OLD_FACTOR_ITEMS[[f]]), collapse = " "),
  removed = paste(setdiff(OLD_FACTOR_ITEMS[[f]], FACTOR_ITEMS[[f]]), collapse = " ")
))
cat("\nItem-set changes vs g7:\n"); print(item_changes, n = Inf)

# Node names: F-number -> display label; and the label used by g7 (for comparison)
FACTOR_LABEL <- c(F1 = "Depressed mood", F2 = "Fear", F3 = "Tremor", F4 = "Fatigue",
                  F5 = "Autonomic arousal", F6 = "Indifference & inertia", F7 = "Dizziness",
                  F8 = "Cognitive apathy", F9 = "Behavioural apathy", F10 = "Sleep/somatic")
BIO_LABEL <- c(Age = "Age", Edu = "Education", BMI = "BMI", Chronic = "Chronic disease")
G7_LABEL <- c(F1 = "Low mood", F2 = "Fear", F3 = "Tremor", F4 = "Fatigue", F5 = "Autonomic",
              F6 = "Indifference", F7 = "Dizziness", F8 = "Cog. apathy", F9 = "Beh. apathy",
              F10 = "Sleep", Age = "Age", Edu = "Education", BMI = "BMI", Chronic = "Chronic dis.")
NODE_DOMAIN <- c(F1 = "Depression", F2 = "Anxiety", F3 = "Anxiety", F4 = "Fatigue",
                 F5 = "Anxiety", F6 = "Apathy", F7 = "Anxiety", F8 = "Apathy", F9 = "Apathy",
                 F10 = "Depression", Age = "Demographic", Edu = "Demographic",
                 BMI = "Demographic", Chronic = "Demographic")

# ------------------------------------------------------------------------------
# Data (identical to g7 apart from the item sets)
# ------------------------------------------------------------------------------

prepare_items <- function(df, apathy_prefix, bai_prefix, ids_prefix) {
  old <- c(paste0(apathy_prefix, sprintf("%02d", 1:14)),
           paste0(bai_prefix, sprintf("%02d", 1:21)),
           paste0(ids_prefix, sprintf("%02d", 1:8)), paste0(ids_prefix, 10:28))
  new <- c(paste0("AS", sprintf("%02d", 1:14)),
           paste0("BAI", sprintf("%02d", 1:21)),
           paste0("IDS", sprintf("%02d", 1:8)), paste0("IDS", 10:28))
  present <- old %in% names(df)
  out <- df[, old[present]]
  names(out) <- new[present]
  mutate(out, across(everything(), ~ ifelse(. < 0, NA, .)))
}

compute_factors <- function(item_df, factor_items) {
  missing_items <- setdiff(unlist(factor_items), names(item_df))
  if (length(missing_items)) stop("items missing from data: ", paste(missing_items, collapse = ", "), call. = FALSE)
  as_tibble(map(factor_items, ~ rowMeans(item_df[, .x, drop = FALSE], na.rm = TRUE))) %>%
    mutate(across(everything(), ~ ifelse(is.nan(.), NA, .)))
}

baseline <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv")
nesdo_items <- prepare_items(baseline, "AAss", "ABai", "aids")
nesdo_bio <- tibble(
  Age     = as.numeric(difftime(as.Date("2008-06-01"), as.Date(baseline$Gebdat), units = "days")) / 365.25,
  Edu     = clean_var(baseline$Opleidin),
  BMI     = clean_var(baseline$abmi),
  Chronic = clean_var(baseline$anumdisease)
)

nesda_a <- read_required("../data_cleaned/nesda/b1_01_wave_A_baseline.csv")
nesda_e <- read_required("../data_cleaned/nesda/b1_05_wave_E_6year.csv")
nesda <- nesda_e %>% left_join(nesda_a %>% select(pident, Sexe, Age, aeducat), by = "pident")
nesda_items <- prepare_items(nesda, "eass", "ebai", "eids")
nesda_bio <- tibble(
  Age     = nesda$Age + 6,
  Edu     = clean_var(nesda$aeducat),
  BMI     = clean_var(nesda$ebmi),
  Chronic = clean_var(nesda$enumdisease)
)

build_network_data <- function(factor_items) {
  bind_rows(
    bind_cols(compute_factors(nesdo_items, factor_items), nesdo_bio),
    bind_cols(compute_factors(nesda_items, factor_items), nesda_bio)
  ) %>% filter(complete.cases(.))
}

net_data <- build_network_data(FACTOR_ITEMS)
old_def_n <- nrow(build_network_data(OLD_FACTOR_ITEMS))
cat(sprintf("\nComplete cases: new definitions N = %d; old definitions N = %d\n", nrow(net_data), old_def_n))

# ------------------------------------------------------------------------------
# Network estimation
# ------------------------------------------------------------------------------

network <- estimateNetwork(net_data, default = "EBICglasso", tuning = CONFIG$gamma, corMethod = "cor_auto")
graph <- network$graph
nodes <- colnames(net_data)
dimnames(graph) <- list(nodes, nodes)

edge_df <- as_tibble(as.data.frame(graph) %>% rownames_to_column("node"))
write_csv(edge_df %>% mutate(label = c(FACTOR_LABEL, BIO_LABEL)[node], .after = node),
          out_file(1, "edge_weights"))

# Centrality: strength = sum |w|; expected influence = sum w
centrality <- tibble(
  node = nodes,
  label = unname(c(FACTOR_LABEL, BIO_LABEL)[nodes]),
  domain = unname(NODE_DOMAIN[nodes]),
  strength = rowSums(abs(graph)),
  expected_influence = rowSums(graph)
) %>%
  mutate(strength_z = as.numeric(scale(strength)),
         expected_influence_z = as.numeric(scale(expected_influence)),
         n_negative_edges = rowSums(graph < 0)) %>%
  arrange(desc(strength))
write_csv(centrality, out_file(2, "centrality_strength_ei"))

# ------------------------------------------------------------------------------
# Bootstraps
# ------------------------------------------------------------------------------

set.seed(CONFIG$seed)
boot_edges <- bootnet(network, nBoots = CONFIG$n_boots_edge, type = "nonparametric", nCores = 1)
edge_accuracy <- summary(boot_edges, statistics = "edge") %>%
  as_tibble() %>%
  transmute(node1, node2,
            label1 = unname(c(FACTOR_LABEL, BIO_LABEL)[node1]),
            label2 = unname(c(FACTOR_LABEL, BIO_LABEL)[node2]),
            sample, boot_mean = mean, ci_lo = q2.5, ci_hi = q97.5,
            prop_nonzero = prop0)
write_csv(edge_accuracy, out_file(4, "edge_accuracy"))

set.seed(CONFIG$seed)
boot_case <- bootnet(network, nBoots = CONFIG$n_boots_case, type = "case", nCores = 1,
                     statistics = c("strength", "expectedInfluence"))
cs <- corStability(boot_case)
cs_df <- tibble(measure = names(cs), cs_coefficient = as.numeric(cs))
write_csv(cs_df, out_file(3, "cs_coefficients"))
print(cs_df)

# ------------------------------------------------------------------------------
# Comparison with the original g7 results
# ------------------------------------------------------------------------------

old_edges <- read_required(file.path(OUT, "g7_network_01_edge_weights.csv"))
old_mat <- as.matrix(old_edges[, -1]); rownames(old_mat) <- old_edges$Node
old_cent <- read_required(file.path(OUT, "g7_network_02_centrality_measures.csv"))

pairs <- which(upper.tri(graph), arr.ind = TRUE)
edge_comparison <- tibble(
  item = "edge",
  node1 = nodes[pairs[, 1]], node2 = nodes[pairs[, 2]],
  new = graph[pairs],
  old = map2_dbl(nodes[pairs[, 1]], nodes[pairs[, 2]], ~ old_mat[G7_LABEL[.x], G7_LABEL[.y]])
)
node_comparison <- centrality %>%
  transmute(item = "strength", node1 = node, node2 = NA_character_, new = strength,
            old = old_cent$Strength[match(G7_LABEL[node], old_cent$Label)])
n_row <- tibble(item = "N (complete cases)", node1 = NA, node2 = NA,
                new = nrow(net_data), old = NA_real_)
comparison <- bind_rows(n_row, edge_comparison, node_comparison) %>% mutate(diff = new - old)
write_csv(comparison, out_file(5, "comparison_with_original"))

# ------------------------------------------------------------------------------
# Key checks for the manuscript claims
# ------------------------------------------------------------------------------

apathy_nodes <- c("F6", "F8", "F9")
anxiety_nodes <- c("F2", "F3", "F5", "F7")
apathy_anxiety <- edge_comparison %>%
  filter((node1 %in% apathy_nodes & node2 %in% anxiety_nodes) |
         (node2 %in% apathy_nodes & node1 %in% anxiety_nodes)) %>%
  mutate(label1 = FACTOR_LABEL[node1], label2 = FACTOR_LABEL[node2])
cat("\nApathy-anxiety edges (new vs old):\n")
print(apathy_anxiety %>% select(label1, label2, new, old) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
cat("\nIndifference & inertia - Depressed mood edge: new",
    round(graph["F6", "F1"], 3), "old", round(old_mat["Indifference", "Low mood"], 3), "\n")
cat(sprintf("Non-zero edges: new %d, old %d (of %d)\n",
            sum(graph[upper.tri(graph)] != 0), sum(old_mat[upper.tri(old_mat)] != 0), nrow(pairs)))
cat("\nCentrality (new):\n"); print(centrality %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)

# ------------------------------------------------------------------------------
# Supplementary Figure S7: network (a) and centrality (b)
# ------------------------------------------------------------------------------

COLOURS <- c(Apathy = "#fed700", Anxiety = "#e63946", Depression = "#21b0fe",
             Fatigue = "#2E8B57", Demographic = "#A0A0A0")
WRAPPED <- c(F1 = "Depressed\nmood", F2 = "Fear", F3 = "Tremor", F4 = "Fatigue",
             F5 = "Autonomic\narousal", F6 = "Indifference\n& inertia", F7 = "Dizziness",
             F8 = "Cognitive\napathy", F9 = "Behavioural\napathy", F10 = "Sleep/\nsomatic",
             Age = "Age", Edu = "Education", BMI = "BMI", Chronic = "Chronic\ndisease")
is_factor <- nodes %in% names(FACTOR_LABEL)

set.seed(CONFIG$seed)                       # g7 layout settings
net_layout <- qgraph(graph, layout = "spring", repulsion = 1.8, DoNotPlot = TRUE)$layout

draw_network <- function() {
  qgraph(graph, layout = net_layout,
         labels = unname(WRAPPED[nodes]),
         color = unname(COLOURS[NODE_DOMAIN[nodes]]),
         label.color = "black", label.cex = 0.62, label.scale = FALSE, label.font = 1,
         posCol = "#2166ac", negCol = "#b2182b", negDashed = FALSE,
         edge.width = 0.8, esize = 10, maximum = max(abs(graph)), threshold = 0.02,
         fade = TRUE, trans = TRUE,
         vsize = ifelse(is_factor, 8, 6), shape = ifelse(is_factor, "circle", "square"),
         borders = FALSE, legend = FALSE, title = "", mar = c(3, 3, 3, 3))
}

theme_panel <- function(base = 10) {
  theme_classic(base_size = base) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          plot.tag = element_text(face = "bold", size = 13),
          legend.position = "bottom", legend.title = element_blank(),
          axis.text = element_text(colour = "black"))
}

panel_a <- as.ggplot(draw_network) + labs(tag = "a") +
  theme(plot.tag = element_text(face = "bold", size = 13))

cent_long <- centrality %>%
  mutate(label = fct_reorder(label, expected_influence_z)) %>%
  select(label, strength_z, expected_influence_z) %>%
  pivot_longer(-label, names_to = "index", values_to = "z") %>%
  mutate(index = factor(if_else(index == "strength_z", "Strength", "Expected influence"),
                        levels = c("Strength", "Expected influence"))) %>%
  arrange(index, label)                    # join points in axis order, not strength order

panel_b <- ggplot(cent_long, aes(z, label, colour = index, group = index)) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.4) +
  geom_path(linewidth = 0.5) +
  geom_point(size = 2) +
  scale_colour_manual(values = c(Strength = "grey20", "Expected influence" = "#21b0fe")) +
  labs(x = "Centrality (z score)", y = NULL, tag = "b") +
  theme_panel(10)

domain_key <- ggplot(tibble(domain = factor(names(COLOURS), levels = names(COLOURS)), x = 1, y = 1),
                     aes(x, y, fill = domain)) +
  geom_point(shape = 21, size = 3, stroke = 0) +
  scale_fill_manual(values = COLOURS,
                    labels = c("Apathy (SAS)", "Anxiety (BAI)", "Depression (IDS-SR)",
                               "Fatigue (IDS-SR + SAS)", "Demographic / health")) +
  theme_void() + theme(legend.position = "bottom", legend.title = element_blank())

# Supplementary Figure S7: network (a), centrality (b), centrality stability (c).
# Edge accuracy (bootstrap intervals for every edge) is reported as a table
# (outputs/g9_13_04_edge_accuracy.csv), not as a figure panel.
stab <- summary(boot_case, statistics = c("strength", "expectedInfluence")) %>%
  as_tibble() %>%
  mutate(index = if_else(type == "strength", "Strength", "Expected influence"),
         dropped = 1 - nPerson / nrow(net_data))
panel_c <- ggplot(stab, aes(dropped, mean, colour = index)) +
  geom_ribbon(aes(ymin = q2.5, ymax = q97.5, fill = index), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.2) +
  geom_hline(yintercept = 0.7, linetype = "dashed", colour = "grey60") +
  scale_colour_manual(values = c(Strength = "grey20", "Expected influence" = "#21b0fe")) +
  scale_fill_manual(values = c(Strength = "grey20", "Expected influence" = "#21b0fe")) +
  scale_x_continuous(labels = scales::percent) +
  labs(x = "Proportion of cases dropped", y = "Correlation with original centrality", tag = "c") +
  theme_panel(9) +
  theme(legend.position = "none")

fig_s4 <- wrap_elements(full = (panel_a | panel_b) + plot_layout(widths = c(1.35, 1))) /
  wrap_elements(full = (panel_c | plot_spacer()) + plot_layout(widths = c(1, 1.35))) /
  wrap_elements(full = cowplot::get_legend(domain_key)) +
  plot_layout(heights = c(1, 0.62, 0.07))
# The figure itself is drawn by fig_S07.R from the saved outputs
# (redesigned layout); this script only writes the data it needs.
write_csv(cent_long, file.path(FIG_DIR, "FigS07_network_centrality.csv"))
write_csv(stab, file.path(FIG_DIR, "FigS07_panel_c_stability.csv"))

old_s4b <- file.path(FIG_DIR, "FigS04b_network_stability.pdf")
if (file.exists(old_s4b)) file.remove(old_s4b)   # stability is drawn as panel c of the network figure

# ------------------------------------------------------------------------------
# Display-item map
# ------------------------------------------------------------------------------

map_file <- file.path(FIG_DIR, "display_item_map.csv")
cs_text <- paste(sprintf("CS(%s) = %.2f", cs_df$measure, cs_df$cs_coefficient), collapse = "; ")
new_rows <- tibble(
  new_item = "Supplementary Figure S7",
  file = "FigS07_network_centrality.pdf",
  old_item = "Supplementary Figure S4",
  script = "g9_13_network_efa_factors.R",
  data_source = "outputs/g9_13_01_edge_weights.csv; _02_centrality_strength_ei.csv; case-dropping bootstrap (500)",
  notes = sprintf("Re-estimated with EFA-consistent factor scores (54 items); N = %d; a network, b strength and expected influence, c centrality stability (dashed = 0.7); %s; edge accuracy in outputs/g9_13_04_edge_accuracy.csv",
                  nrow(net_data), cs_text)
)
map <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else
  tibble(new_item = character(), file = character(), old_item = character(),
         script = character(), data_source = character(), notes = character())
map <- map %>% filter(!new_item %in% c(new_rows$new_item, "Supplementary Figure S4b")) %>% bind_rows(new_rows)
write_csv(map, map_file)

cat("\nDone: outputs/g9_13_*.csv and", file.path(FIG_DIR, "FigS04*_*.pdf"), "\n")
