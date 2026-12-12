# ==============================================================================
# g9_00_data.R
# Shared NESDO data build (g9_*)
# ==============================================================================
#
# Sourced by the g9_* scripts; it writes no files.
#
# Differences from g4_clpm_main_fig5_stab3_stab4.R:
#   - keeps ALL 510 baseline participants (left_join, not inner_join), with
#     wave-presence flags, so FIML can use everyone who has any follow-up data
#   - adds the baseline covariates needed for attrition and auxiliary-variable
#     models (sex, education, MMSE, IDS-SR and BAI totals, patient/comparison)
#   - provides both scaling options: within-wave z-scores (as the original
#     analysis) and z-scores on the baseline mean/SD (keeps mean change)
#
# Construct definitions are identical to the g4 scripts:
#   apathy     = SAS total
#   anhedonia  = IDS-SR item 21 "capacity for pleasure" (data column aids19)
#   anhedonia2 = mean of IDS-SR items 19 + 21 (aids17, aids19), sensitivity
#   sadness    = mean of IDS-SR items 5, 10, 18 (aids05, aids10, aids16)
#   anxiety    = mean of the nine BAI fear/worry items (EFA factor F2)
#
# Expected input: three NESDO files in ../data_cleaned/nesdo/, one row per
# participant, linked by pident. Baseline columns are named as below; at
# 2 years and 6 years the same names start with m / e in lower case
# (mass01, massscal, mids19, mbai04 ...). Values < 0 are treated as missing.
#   b1_01_wave_A_baseline.csv  pident, age, Sexe (2 = female),
#                              aframe02 (2 = patient), Opleidin (education, years),
#                              ammsescal (MMSE), aids_total, abaiscal,
#                              AAss01-AAss14, aAssscal (SAS items, total),
#                              aids05, aids10, aids16, aids17, aids19 (IDS-SR items),
#                              ABai04, 05, 09, 10, 11, 14, 15, 16, 17 (BAI items)
#   b1_02_wave_M_2year.csv     pident, massscal, mids*, mbai* (as above)
#   b1_03_wave_E_6year.csv     pident, eassscal, eids*, ebai* (as above)
# example/make_example_data.R writes simulated files in this format.
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))

NESDO_DIR <- "../data_cleaned/nesdo"

BAI_FEAR_ITEMS <- c("ABai04", "ABai05", "ABai09", "ABai10", "ABai11",
                    "ABai14", "ABai15", "ABai16", "ABai17")
IDS_ANHEDONIA_ITEM <- "aids19"
IDS_ANHEDONIA_2ITEM <- c("aids17", "aids19")
IDS_SADNESS_ITEMS <- c("aids05", "aids10", "aids16")

# SAS items of the three EFA apathy factors (g2_efa_cfa_model_syntax.txt)
SAS_F6_ITEMS <- sprintf("AAss%02d", 9:14)
SAS_F8_ITEMS <- sprintf("AAss%02d", c(1, 2, 6))
SAS_F9_ITEMS <- sprintf("AAss%02d", c(4, 5, 7))

WAVES <- c(t1 = "a", t2 = "m", t3 = "e")

clean_var <- function(x) ifelse(x < 0, NA, x)

compute_scale <- function(df, items, min_valid_prop = 0.5) {
  item_data <- df %>%
    select(any_of(items)) %>%
    mutate(across(everything(), clean_var))
  if (ncol(item_data) == 0) stop("none of the items found: ", paste(items, collapse = ", "))
  if (ncol(item_data) < length(items)) {
    warning("missing items: ", paste(setdiff(items, names(item_data)), collapse = ", "))
  }
  min_valid <- ceiling(ncol(item_data) * min_valid_prop)
  n_valid <- rowSums(!is.na(item_data))
  ifelse(n_valid >= min_valid, rowMeans(item_data, na.rm = TRUE), NA_real_)
}

# Rename baseline item names (ABai04, aids19) to another wave's prefix.
# Baseline columns keep their original case (ABai04); follow-up columns are lower case (mbai04).
wave_items <- function(items, prefix) {
  if (prefix == "a") return(items)
  tolower(sub("^[Aa]", prefix, items))
}

read_wave <- function(file) {
  path <- file.path(NESDO_DIR, file)
  if (!file.exists(path)) stop("data file not found: ", path)
  read_csv(path, show_col_types = FALSE, guess_max = 5000)
}

wave_scores <- function(df, prefix, suffix) {
  sas_col <- if (prefix == "a") "aAssscal" else paste0(prefix, "assscal")
  out <- tibble(
    pident     = df$pident,
    apathy     = clean_var(df[[sas_col]]),
    anhedonia  = compute_scale(df, wave_items(IDS_ANHEDONIA_ITEM, prefix)),
    anhedonia2 = compute_scale(df, wave_items(IDS_ANHEDONIA_2ITEM, prefix)),
    sadness    = compute_scale(df, wave_items(IDS_SADNESS_ITEMS, prefix)),
    anxiety    = compute_scale(df, wave_items(BAI_FEAR_ITEMS, prefix))
  )
  names(out)[-1] <- paste0(names(out)[-1], "_", suffix)
  out
}

baseline_covariates <- function(baseline) {
  tibble(
    pident       = baseline$pident,
    age          = baseline$age,
    female       = as.integer(baseline$Sexe == 2),
    patient      = as.integer(baseline$aframe02 == 2),   # 2 = patient, 1 = comparison
    education    = clean_var(baseline$Opleidin),
    mmse         = clean_var(baseline$ammsescal),
    ids_total    = clean_var(baseline$aids_total),
    bai_total    = clean_var(baseline$abaiscal),
    sas_f6       = compute_scale(baseline, SAS_F6_ITEMS),
    sas_f8       = compute_scale(baseline, SAS_F8_ITEMS),
    sas_f9       = compute_scale(baseline, SAS_F9_ITEMS)
  )
}

#' Build the NESDO wide data set for all baseline participants.
#' @return tibble, one row per baseline participant (N = 510)
build_nesdo_wide <- function() {
  baseline <- read_wave("b1_01_wave_A_baseline.csv")
  wave_m   <- read_wave("b1_02_wave_M_2year.csv")
  wave_e   <- read_wave("b1_03_wave_E_6year.csv")

  wide <- baseline_covariates(baseline) %>%
    left_join(wave_scores(baseline, "a", "t1"), by = "pident") %>%
    left_join(wave_scores(wave_m, "m", "t2"), by = "pident") %>%
    left_join(wave_scores(wave_e, "e", "t3"), by = "pident") %>%
    mutate(
      in_t2      = pident %in% wave_m$pident,
      in_t3      = pident %in% wave_e$pident,
      completer  = in_t2 & in_t3,                      # the original CLPM sample (N = 292)
      n_waves    = 1L + in_t2 + in_t3,
      dropout    = as.integer(!completer),
      education_z = as.numeric(scale(education))
    )

  stopifnot(nrow(wide) == nrow(baseline), !anyDuplicated(wide$pident))
  wide
}

CLPM_VARS <- c("apathy", "anhedonia", "anhedonia2", "sadness", "anxiety")

#' z-score the CLPM variables.
#' scaling = "within_wave": each wave on its own mean/SD (original analysis)
#' scaling = "baseline":    every wave on the baseline mean/SD (keeps mean change)
#' Moments are computed on `ref_rows` (default: everyone in `data`).
scale_clpm <- function(data, scaling = c("within_wave", "baseline"), ref_rows = NULL) {
  scaling <- match.arg(scaling)
  ref <- if (is.null(ref_rows)) data else data[ref_rows, ]
  out <- data
  for (v in CLPM_VARS) {
    t1 <- paste0(v, "_t1")
    for (t in c("t1", "t2", "t3")) {
      col <- paste0(v, "_", t)
      src <- if (scaling == "baseline") t1 else col
      m <- mean(ref[[src]], na.rm = TRUE)
      s <- sd(ref[[src]], na.rm = TRUE)
      out[[col]] <- (data[[col]] - m) / s
    }
  }
  out
}
