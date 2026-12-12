# ==============================================================================
# g9_06_sample_composition.R
# Patient / comparison composition of the pooled analytic sample
# ==============================================================================
#
# The manuscript described the pooled sample (N = 2,482) as "adults with
# depressive or anxiety disorders". This script documents what the data allow:
#   NESDO: aframe02 at baseline (1 = comparison, 2 = patient), from the cohort
#   NESDA: no diagnostic-group or control indicator is included in data access
#          package DAP2543 (no CIDI diagnosis files; aframe01/aframe02 are the
#          recruitment frame: primary care, specialised care, general
#          population [NEMESIS], Ariadne). The recruitment frame is reported as
#          the best available description.
# Current depressive symptoms (IDS-SR >= 14, as used in the paper) are reported
# for both cohorts.
#
# The pooled sample is defined exactly as in g1_clinical_apathy_fig1_tab2_fig3.R:
# NESDA Wave E + NESDO baseline with a valid SAS total and age.
#
# Outputs: outputs/g9_06_<NN>_<description>.csv
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
out_file <- function(n, name) file.path(OUT, sprintf("g9_06_%02d_%s.csv", n, name))

clean <- function(x) ifelse(!is.na(x) & x < 0, NA_real_, x)
read_required <- function(path) {
  if (!file.exists(path)) stop("data file not found: ", path)
  read_csv(path, show_col_types = FALSE, guess_max = 5000)
}

nesda_e <- read_required("../data_cleaned/nesda/b1_05_wave_E_6year.csv")
nesda_a <- read_required("../data_cleaned/nesda/b1_01_wave_A_baseline.csv")
nesdo_a <- read_required("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv")

NESDA_FRAME <- c(`1` = "Primary care", `2` = "Specialised mental health care",
                 `3` = "General population (NEMESIS)", `4` = "Ariadne")
NESDO_GROUP <- c(`1` = "Comparison (non-depressed)", `2` = "Patient (depressive disorder)")

nesda <- nesda_e %>%
  left_join(nesda_a %>% select(pident, Age, aframe01), by = "pident") %>%
  transmute(Cohort = "NESDA", Apathy = clean(eassscal), Age = Age + 6,
            IDS_sev = clean(eidssev),
            group = unname(NESDA_FRAME[as.character(aframe01)]))

nesdo <- nesdo_a %>%
  transmute(Cohort = "NESDO", Apathy = clean(aAssscal),
            Age = as.numeric(difftime(Amat_dat, Gebdat, units = "days")) / 365.25,
            IDS_sev = clean(aidssev),
            group = unname(NESDO_GROUP[as.character(aframe02)])) %>%
  mutate(Age = ifelse(Age < 50 | Age > 100, NA_real_, Age))

pooled <- bind_rows(nesda, nesdo) %>% filter(!is.na(Apathy), !is.na(Age))
if (nrow(pooled) != 2482) stop("pooled sample is ", nrow(pooled), ", expected 2,482")
if (anyNA(pooled$group)) warning(sum(is.na(pooled$group)), " participants without a group/frame code")

composition <- pooled %>%
  count(Cohort, group, name = "n") %>%
  group_by(Cohort) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

current_depression <- pooled %>%
  mutate(current_depressive_symptoms = case_when(
    is.na(IDS_sev) ~ "IDS-SR missing",
    IDS_sev >= 1   ~ "IDS-SR >= 14",
    TRUE           ~ "IDS-SR < 14")) %>%
  count(Cohort, group, current_depressive_symptoms, name = "n") %>%
  group_by(Cohort, group) %>%
  mutate(pct_within_group = 100 * n / sum(n)) %>%
  ungroup()

write_csv(composition, out_file(1, "group_composition"))
write_csv(current_depression, out_file(2, "current_depressive_symptoms_by_group"))

cat("Pooled analytic sample N =", nrow(pooled), "\n\n")
print(composition %>% mutate(pct = round(pct, 1)))
cat("\n")
print(current_depression %>% mutate(pct_within_group = round(pct_within_group, 1)), n = Inf)
