# ==============================================================================
# fig_S07.R
# Supplementary Figure S7 (network, centrality, centrality stability), redrawn
# ==============================================================================
#
# Plotting only: reads the saved outputs of g9_13_network_efa_factors.R,
# so the bootstraps are not rerun.
#   outputs/g9_13_01_edge_weights.csv         (EBICglasso edge weights)
#   outputs/g9_13_02_centrality_strength_ei.csv
#   outputs/g9_13_03_cs_coefficients.csv
#   outputs/figures/FigS07_panel_c_stability.csv (case-dropping bootstrap)
#
# Layout: a = network (square, domain and edge keys beside it);
#         b = strength and expected influence, c = centrality stability (same row,
#         equal height, shared key).
# Network layout: qgraph spring layout, repulsion 1.8, seed 42 (as g7/g9_13).
# Edges with |w| < 0.02 are not drawn (as before).
#
# Outputs: outputs/figures/FigS07_network_centrality.pdf / .png
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(qgraph)
  library(patchwork)
  library(ggrepel)
})

OUT <- "outputs"
FIG_DIR <- file.path(OUT, "figures")
SEED <- 42
EDGE_THRESHOLD <- 0.02
BASE_SIZE <- 10

read_required <- function(path) {
  if (!file.exists(path)) stop("required file not found: ", path, call. = FALSE)
  read_csv(path, show_col_types = FALSE)
}

# Domain colours: the project hues (yellow apathy, red anxiety, blue depression,
# green fatigue; outputs/manuscript/COLOR_SCHEME.md) in softer, print-friendly tones
DOMAIN_FILL <- c(Apathy = "#F2C14E", Anxiety = "#E07A5F", Depression = "#5B8FC9",
                 Fatigue = "#81B29A", Demographic = "#C9C9C9")
DOMAIN_LINE <- c(Apathy = "#B8860B", Anxiety = "#A84A33", Depression = "#2F5F94",
                 Fatigue = "#4E7F67", Demographic = "#7A7A7A")
DOMAIN_LABEL <- c(Apathy = "Apathy (SAS)", Anxiety = "Anxiety (BAI)",
                  Depression = "Depression (IDS-SR)", Fatigue = "Fatigue (IDS-SR + SAS)",
                  Demographic = "Demographic / health")
EDGE_COLOUR <- c(Positive = "#3E5C76", Negative = "#B5446E")
INDEX_COLOUR <- c(Strength = "#264653", "Expected influence" = "#E09F3E")

theme_panel <- function() {
  theme_classic(base_size = BASE_SIZE) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          axis.text = element_text(colour = "black"),
          plot.tag = element_text(face = "bold", size = BASE_SIZE + 3),
          legend.title = element_blank())
}

# ------------------------------------------------------------------------------
# Data
# ------------------------------------------------------------------------------

edges_wide <- read_required(file.path(OUT, "g9_13_01_edge_weights.csv"))
centrality <- read_required(file.path(OUT, "g9_13_02_centrality_strength_ei.csv"))
cs <- read_required(file.path(OUT, "g9_13_03_cs_coefficients.csv"))
stab <- read_required(file.path(FIG_DIR, "FigS07_panel_c_stability.csv")) %>%
  mutate(index = factor(index, levels = names(INDEX_COLOUR)))

graph <- as.matrix(edges_wide[, edges_wide$node])
dimnames(graph) <- list(edges_wide$node, edges_wide$node)
stopifnot(isSymmetric(unname(graph)), nrow(graph) == 14)

# F1 is named as in the manuscript text and the other figures (it includes the interest and
# pleasure items), so it is not confused with the 3-item depressed-mood composite of the CLPMs
F1_LABEL <- "Depressed mood & anhedonia"
nodes <- tibble(node = edges_wide$node,
                label = if_else(edges_wide$node == "F1", F1_LABEL, edges_wide$label)) %>%
  left_join(centrality %>% select(node, domain), by = "node") %>%
  mutate(domain = factor(domain, levels = names(DOMAIN_FILL)),
         is_factor = !node %in% c("Age", "Edu", "BMI", "Chronic"))
stopifnot(!anyNA(nodes$domain))

set.seed(SEED)
xy <- qgraph(graph, layout = "spring", repulsion = 1.8, DoNotPlot = TRUE)$layout
nodes <- nodes %>% mutate(x = xy[, 1], y = xy[, 2])

pairs <- which(upper.tri(graph) & abs(graph) >= EDGE_THRESHOLD, arr.ind = TRUE)
edges <- tibble(from = rownames(graph)[pairs[, 1]], to = colnames(graph)[pairs[, 2]],
                w = graph[pairs]) %>%
  left_join(nodes %>% select(from = node, x, y), by = "from") %>%
  left_join(nodes %>% select(to = node, xend = x, yend = y), by = "to") %>%
  mutate(sign = factor(if_else(w > 0, "Positive", "Negative"), levels = names(EDGE_COLOUR))) %>%
  arrange(abs(w))                                   # strongest edges drawn last

# ------------------------------------------------------------------------------
# a: network
# ------------------------------------------------------------------------------

pad <- 0.08 * diff(range(c(nodes$x, nodes$y)))
panel_a <- ggplot() +
  geom_segment(data = edges, aes(x, y, xend = xend, yend = yend, colour = sign,
                                 linewidth = abs(w), alpha = abs(w)), lineend = "round") +
  geom_point(data = nodes, aes(x, y, fill = domain, colour = domain, shape = is_factor),
             size = 7.5, stroke = 0.8, show.legend = FALSE) +
  geom_point(data = tibble(domain = factor(names(DOMAIN_FILL), levels = names(DOMAIN_FILL))),
             aes(x = Inf, y = Inf, fill = domain), shape = 21, size = 4, colour = NA) +
  geom_label_repel(data = nodes, aes(x, y, label = label), size = 3.4, colour = "black",
                   fill = scales::alpha("white", 0.85), label.size = NA, label.padding = 0.12,
                   point.size = 7.5, box.padding = 0.3, min.segment.length = Inf,
                   seed = SEED, max.overlaps = Inf) +
  scale_colour_manual(values = c(EDGE_COLOUR, DOMAIN_LINE), breaks = names(EDGE_COLOUR),
                      name = "Partial correlation") +
  scale_fill_manual(values = DOMAIN_FILL, labels = DOMAIN_LABEL, name = "Node") +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 22)) +
  scale_linewidth(range = c(0.2, 3.2), guide = "none") +
  scale_alpha(range = c(0.25, 0.95), guide = "none") +
  coord_equal(xlim = range(nodes$x) + c(-pad, pad), ylim = range(nodes$y) + c(-pad, pad),
              clip = "off") +
  guides(fill = guide_legend(order = 1, override.aes = list(size = 4, shape = 21)),
         colour = guide_legend(order = 2, override.aes = list(linewidth = 1.6, alpha = 1))) +
  labs(tag = "a") +
  theme_void(base_size = BASE_SIZE) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.tag = element_text(face = "bold", size = BASE_SIZE + 3),
        legend.position = "right", legend.justification = c(0, 0.5),
        legend.title = element_text(face = "bold", size = BASE_SIZE),
        legend.text = element_text(size = BASE_SIZE),
        legend.key.width = unit(0.9, "cm"), legend.spacing.y = unit(0.4, "cm"))

# ------------------------------------------------------------------------------
# b: centrality; c: stability
# ------------------------------------------------------------------------------

cent_long <- centrality %>%
  mutate(label = if_else(node == "F1", F1_LABEL, label),
         label = fct_reorder(label, expected_influence_z)) %>%
  select(label, strength_z, expected_influence_z) %>%
  pivot_longer(-label, names_to = "index", values_to = "z") %>%
  mutate(index = factor(if_else(index == "strength_z", "Strength", "Expected influence"),
                        levels = names(INDEX_COLOUR))) %>%
  arrange(index, label)                              # join points in axis order

panel_b <- ggplot(cent_long, aes(z, label, colour = index, group = index)) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.4) +
  geom_path(linewidth = 0.7) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = INDEX_COLOUR) +
  labs(x = "Centrality (z score)", y = NULL, tag = "b") +
  theme_panel()

cs_label <- cs %>%
  mutate(index = if_else(measure == "strength", "Strength", "Expected influence")) %>%
  with(paste0("CS (", tolower(index), ") = ", sprintf("%.2f", cs_coefficient), collapse = "\n"))

panel_c <- ggplot(stab, aes(dropped, mean, colour = index, fill = index)) +
  geom_hline(yintercept = 0.7, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = q2.5, ymax = q97.5), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.2) +
  annotate("text", x = min(stab$dropped), y = 0.72, label = cs_label, hjust = 0, vjust = 0,
           size = BASE_SIZE / .pt, lineheight = 1) +
  scale_colour_manual(values = INDEX_COLOUR) +
  scale_fill_manual(values = INDEX_COLOUR, guide = "none") +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(limits = c(0.68, 1.0), breaks = seq(0.7, 1, 0.1)) +
  labs(x = "Proportion of cases dropped", y = "Correlation with original centrality", tag = "c") +
  theme_panel() +
  theme(legend.position = "none")              # key shared with panel b

bottom <- (panel_b | panel_c) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = BASE_SIZE))

fig_s7 <- wrap_elements(full = panel_a) / wrap_elements(full = bottom) +
  plot_layout(heights = c(1.3, 1))

ggsave(file.path(FIG_DIR, "FigS07_network_centrality.pdf"), fig_s7,
       width = 8, height = 8.6, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "FigS07_network_centrality.png"), fig_s7,
       width = 8, height = 8.6, dpi = 300, bg = "white")
cat("Supplementary Figure S7 written:", file.path(FIG_DIR, "FigS07_network_centrality.pdf"), "(and .png)\n")
cat(sprintf("Edges drawn: %d of %d non-zero (|w| >= %.2f)\n", nrow(edges),
            sum(graph[upper.tri(graph)] != 0), EDGE_THRESHOLD))
