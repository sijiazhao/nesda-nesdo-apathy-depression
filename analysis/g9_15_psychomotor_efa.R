# ==============================================================================
# g9_15_psychomotor_efa.R
# Psychomotor slowing vs symptom factors with EFA-consistent factor scores
# (correction; Supplementary Table S8)
# ==============================================================================
#
# Problem corrected: g3_psychomotor_stab2.R defined F4 (fatigue) as
# AS03, AS08, IDS04, IDS18, IDS28, which differs from the published EFA/CFA
# (AS08, IDS18, IDS23, IDS28; outputs/g2_efa_factor_assignments.csv).
# F1 (minus the target item), F6, F8 and F9 already matched the EFA.
#
# Approach: the original script is executed unchanged except that
#   1. its `factor_items` list is replaced by EFA-derived sets with the same
#      element names (F1 excludes data item IDS21 = official IDS-SR item 23,
#      "feeling slowed down", the target variable, as in the original)
#   2. its `output_dir` is redirected to a temporary folder
# so the sample (NESDO baseline), partial-correlation controls (age, MMSE,
# education), FDR correction and all other steps are identical.
#
# Outputs
#   outputs/g9_15_01_partial_correlations.csv
#   outputs/g9_15_02_comparison_with_original.csv
#   outputs/g9_15_03_zero_order_correlations.csv
#   outputs/figures/TableS08_psychomotor_partial_correlations.csv
# Note: the pooled file outputs/g3_psychomotor_03_pooled_partial_correlations.csv
# is not produced by any current script, so no pooled version is rerun here.
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
select <- dplyr::select   # ppcor (loaded by the original script) attaches MASS::select

ORIGINAL_SCRIPT  <- "g3_psychomotor_stab2.R"
ASSIGNMENTS      <- "outputs/g2_efa_factor_assignments.csv"
ORIGINAL_PARTIAL <- "outputs/g3_psychomotor_02_partial_correlations.csv"
OUT              <- "outputs"
FIG_DIR          <- file.path(OUT, "figures")
TARGET_ITEM      <- "IDS21"   # data numbering; official IDS-SR item 23 "feeling slowed down"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

for (f in c(ORIGINAL_SCRIPT, ASSIGNMENTS, ORIGINAL_PARTIAL)) {
  if (!file.exists(f)) stop("required file not found: ", f)
}

efa_items <- function(path) {
  a <- read_csv(path, show_col_types = FALSE)
  stopifnot(all(c("cfa_item", "dominant_factor") %in% names(a)), nrow(a) == 54)
  items <- split(a$cfa_item, paste0("F", a$dominant_factor))
  list(
    F6_Emotional   = items$F6,
    F8_Cognitive   = items$F8,
    F9_Behavioural = items$F9,
    F1_LowMood     = setdiff(items$F1, TARGET_ITEM),
    F4_Fatigue     = items$F4
  )
}

run_with_items <- function(script, items, tmp_dir) {
  code <- paste(readLines(script, warn = FALSE), collapse = "\n")
  items_pattern <- "(?s)factor_items <- list\\(.*?\\n\\)\\n"
  n_blocks <- sum(gregexpr(items_pattern, code, perl = TRUE)[[1]] > 0)
  if (n_blocks != 1) stop("expected exactly one factor_items block, found ", n_blocks)
  code <- sub(items_pattern, "factor_items <- .efa_items\n", code, perl = TRUE)
  if (grepl("factor_items <- list(", code, fixed = TRUE)) stop("factor_items substitution failed")

  outdir_pattern <- 'output_dir <- "outputs"'
  if (lengths(regmatches(code, gregexpr(outdir_pattern, code, fixed = TRUE))) != 1) {
    stop("expected exactly one output_dir assignment in ", script)
  }
  code <- sub(outdir_pattern, "output_dir <- .tmp_dir", code, fixed = TRUE)

  env <- new.env(parent = globalenv())
  env$.efa_items <- items
  env$.tmp_dir <- tmp_dir
  eval(parse(text = code), envir = env)
  if (!identical(env$factor_items, items)) stop("rerun did not use the EFA item sets")
  env
}

items <- efa_items(ASSIGNMENTS)
stopifnot(!TARGET_ITEM %in% unlist(items))
cat("Item sets used:\n")
iwalk(items, ~ cat(sprintf("  %-15s %s\n", .y, paste(.x, collapse = ", "))))

tmp_dir <- file.path(tempdir(), "g9_15")
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
invisible(run_with_items(ORIGINAL_SCRIPT, items, tmp_dir))

read_tmp <- function(name) {
  f <- file.path(tmp_dir, name)
  if (!file.exists(f)) stop("rerun did not produce ", name)
  read_csv(f, show_col_types = FALSE)
}
partial_new <- read_tmp("g3_psychomotor_02_partial_correlations.csv")
zero_new    <- read_tmp("g3_psychomotor_01_zero_order_correlations.csv")

write_csv(partial_new, file.path(OUT, "g9_15_01_partial_correlations.csv"))
write_csv(zero_new, file.path(OUT, "g9_15_03_zero_order_correlations.csv"))

partial_old <- read_csv(ORIGINAL_PARTIAL, show_col_types = FALSE)
comparison <- partial_old %>%
  select(Var1, Var2, rho_old = partial_rho, p_fdr_old = p_fdr, N_old = N) %>%
  full_join(partial_new %>% select(Var1, Var2, rho_new = partial_rho, p_fdr_new = p_fdr, N_new = N),
            by = c("Var1", "Var2")) %>%
  mutate(rho_change = rho_new - rho_old,
         involves_F4 = Var1 == "F4_Fatigue" | Var2 == "F4_Fatigue")
write_csv(comparison, file.path(OUT, "g9_15_02_comparison_with_original.csv"))

# Supplementary Table S8: psychomotor slowing (official IDS-SR item 23) vs each factor
LABELS <- c(F1_LowMood = "F1 Depressed mood & anhedonia (excluding item 23)",
            F4_Fatigue = "F4 Fatigue", F6_Emotional = "F6 Indifference & inertia",
            F8_Cognitive = "F8 Cognitive apathy", F9_Behavioural = "F9 Behavioural apathy")
table_s2 <- partial_new %>%
  filter(Var1 == "IDS21_SlowDown") %>%
  transmute(Factor = LABELS[Var2],
            `Zero-order ρ` = round(rho_zero_order, 2),
            `Partial ρ` = round(partial_rho, 2),
            `FDR p` = if_else(p_fdr < 0.001, "<0.001", sprintf("%.3f", p_fdr)),
            N = N,
            Controls = sub("mmse", "MMSE", controls)) %>%
  arrange(desc(`Partial ρ`))
write_csv(table_s2, file.path(FIG_DIR, "TableS08_psychomotor_partial_correlations.csv"))

map_file <- file.path(FIG_DIR, "display_item_map.csv")
map_row <- tibble(
  new_item = "Supplementary Table S8",
  file = "TableS08_psychomotor_partial_correlations.csv",
  old_item = "Supplementary Table S2",
  script = "analysis/g9_15_psychomotor_efa.R",
  data_source = "outputs/g9_15_01_partial_correlations.csv",
  notes = paste("NESDO baseline; partial Spearman controlling for age, MMSE, education; FDR.",
                "F4 now uses the EFA items (AS08, IDS18, IDS23, IDS28 in data numbering);",
                "psychomotor slowing = official IDS-SR item 23 (data IDS21).")
)
map <- if (file.exists(map_file)) read_csv(map_file, show_col_types = FALSE, col_types = cols(.default = "c")) else NULL
map <- bind_rows(if (!is.null(map)) filter(map, new_item != map_row$new_item), map_row)
write_csv(map, map_file)

cat("\nPsychomotor slowing vs factors, original vs EFA items:\n")
print(comparison %>% filter(Var1 == "IDS21_SlowDown") %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("\nAll pairs involving F4:\n")
print(comparison %>% filter(involves_F4) %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("\nDone.\n")
