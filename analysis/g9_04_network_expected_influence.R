# ==============================================================================
# g9_04_network_expected_influence.R
# Strength and expected influence from the saved network
# ==============================================================================
#
# Uses the edge-weight matrix saved by g7_network_sfig4.R; the network is NOT
# re-estimated. Bringmann et al. (2019) recommend reporting strength and
# expected influence rather than closeness and betweenness. The network has
# negative edges, so expected influence (sum of signed edges) differs from
# strength (sum of absolute edges).
#
# Outputs: outputs/g9_04_01_strength_expected_influence.csv
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))

edges_file <- "outputs/g7_network_01_edge_weights.csv"
if (!file.exists(edges_file)) stop("run g7_network_sfig4.R first: ", edges_file, " not found")

w <- read.csv(edges_file, row.names = 1, check.names = FALSE) %>% as.matrix()
stopifnot(nrow(w) == ncol(w), isSymmetric(unname(w), tol = 1e-8))
diag(w) <- 0

centrality <- tibble(
  node               = rownames(w),
  strength           = rowSums(abs(w)),
  expected_influence = rowSums(w),
  n_negative_edges   = rowSums(w < 0)
) %>%
  mutate(
    strength_z           = as.numeric(scale(strength)),
    expected_influence_z = as.numeric(scale(expected_influence)),
    rank_strength        = rank(-strength),
    rank_ei              = rank(-expected_influence)
  ) %>%
  arrange(desc(expected_influence))

rank_agreement <- cor(centrality$strength, centrality$expected_influence, method = "spearman")

write_csv(centrality, "outputs/g9_04_01_strength_expected_influence.csv")
print(centrality %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
cat(sprintf("\nSpearman rank agreement, strength vs expected influence: %.2f\n", rank_agreement))
