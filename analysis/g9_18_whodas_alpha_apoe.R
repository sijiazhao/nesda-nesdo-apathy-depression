# ==============================================================================
# g9_18_whodas_alpha_apoe.R
# Reported values not saved by the other scripts
# ==============================================================================
#
# 1. WHO-DAS 2.0 internal consistency (Supplementary Section 1.2): Cronbach's alpha
#    of the 32 standard D1-D6 items (work items 26-29 excluded; the extra Dutch items
#    21 "controlling your emotions" and 38-39 "embarrassment", "discrimination" are
#    not part of D1-D6), complete cases, NESDO baseline and NESDA Wave E.
#    Raw item files: NESDO NO1_A158R.sav (awhod01-39), NESDA N1_E304R.sav (ewhod01-39).
# 2. NESDO APOE e4 carrier prevalence (Table 1, Supplementary Section 5.4): carriers
#    over participants with a valid genotype (one record holds "OVER", not a genotype).
#
# Outputs
#   outputs/g9_18_01_whodas_alpha.csv
#   outputs/g9_18_02_apoe_nesdo.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(readr)
  library(psych)
})

OUT <- "outputs"
WHODAS_ITEMS <- sprintf("%02d", c(1:20, 22:25, 30:37))
stopifnot(length(WHODAS_ITEMS) == 32)

read_required_sav <- function(path) {
  if (!file.exists(path)) stop("required file not found: ", path, call. = FALSE)
  read_sav(path)
}
clean <- function(x) { x <- as.numeric(x); ifelse(x < 0, NA, x) }

whodas_alpha <- function(raw, prefix, cohort, sample_ids) {
  items <- raw %>% filter(pident %in% sample_ids) %>% select(all_of(paste0(prefix, WHODAS_ITEMS)))
  items <- as.data.frame(lapply(items, clean))
  stopifnot(all(unlist(items) %in% c(1:5, NA)))
  cc <- items[complete.cases(items), ]
  tibble(cohort = cohort, n_items = ncol(cc), n_complete = nrow(cc),
         alpha = psych::alpha(cc, warnings = FALSE)$total$raw_alpha)
}

nesdo_bl <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
nesda_e <- read_csv("../data_cleaned/nesda/b1_05_wave_E_6year.csv", show_col_types = FALSE)

alpha_tbl <- bind_rows(
  whodas_alpha(read_required_sav("../data_nesdo_dap2676/NO1_A158R.sav"), "awhod", "NESDO baseline", nesdo_bl$pident),
  whodas_alpha(read_required_sav("../data_nesda_dap2543/N1_E304R.sav"), "ewhod", "NESDA Wave E", nesda_e$pident)
)
write_csv(alpha_tbl, file.path(OUT, "g9_18_01_whodas_alpha.csv"))
print(alpha_tbl)

geno <- nesdo_bl$Genotype
valid <- !is.na(geno) & grepl("^E[234]/E[234]$", geno, ignore.case = TRUE)
carrier <- valid & grepl("E4", geno, ignore.case = TRUE)
apoe_tbl <- tibble(
  cohort = "NESDO baseline", n_valid_genotype = sum(valid), n_e4_carriers = sum(carrier),
  pct_carriers = 100 * sum(carrier) / sum(valid),
  n_invalid_entries = sum(!is.na(geno) & geno != "" & !valid), n_missing = sum(is.na(geno) | geno == "")
)
write_csv(apoe_tbl, file.path(OUT, "g9_18_02_apoe_nesdo.csv"))
print(apoe_tbl)

# ------------------------------------------------------------------------------
# 3. EFA sample (NESDO baseline): participants with any of the 62 item responses,
#    and Bartlett's test / KMO with that n (correlations are pairwise, so the four
#    participants with no item data contribute nothing).
# Output: outputs/g9_18_03_efa_sample_bartlett.csv
# ------------------------------------------------------------------------------
efa_items <- c(paste0("AAss", sprintf("%02d", 1:14)), paste0("ABai", sprintf("%02d", 1:21)),
               paste0("aids", sprintf("%02d", 1:8)), paste0("aids", 10:28))
efa_items <- efa_items[efa_items %in% names(nesdo_bl)]
stopifnot(length(efa_items) == 62)
efa_data <- nesdo_bl %>% select(all_of(efa_items)) %>% mutate(across(everything(), clean))
n_items_any <- sum(rowSums(!is.na(efa_data)) > 0)
R_pair <- cor(efa_data, use = "pairwise.complete.obs")
bart <- psych::cortest.bartlett(R_pair, n = n_items_any)
efa_tbl <- tibble(n_rows = nrow(efa_data), n_with_item_data = n_items_any,
                  n_complete_all_items = sum(complete.cases(efa_data)),
                  bartlett_chisq = bart$chisq, bartlett_df = bart$df, bartlett_p = bart$p.value,
                  kmo = psych::KMO(R_pair)$MSA)
write_csv(efa_tbl, file.path(OUT, "g9_18_03_efa_sample_bartlett.csv"))
print(efa_tbl)
