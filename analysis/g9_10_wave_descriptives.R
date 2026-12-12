# ==============================================================================
# g9_10_wave_descriptives.R
# Wave-by-wave indicators in the longitudinal NESDO sample
# ==============================================================================
#
# For baseline, 2 years and 6 years: n, mean (SD) and % above cut-off for
#   SAS total (>= 14), IDS-SR total (>= 14), BAI total (>= 10)
# and n, mean (SD) for the CLPM variables (anhedonia item, depressed-mood
# composite, anxiety F2 composite), in
#   (a) the 292 participants present at all three waves
#   (b) all available cases among the 510 baseline participants
#
# Output: outputs/g9_10_01_wave_descriptives.csv
# ==============================================================================

source("g9_00_data.R")

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)

wave_totals <- function() {
  read_totals <- function(file, prefix, suffix) {
    df <- read_wave(file)
    tibble(
      pident = df$pident,
      !!paste0("ids_", suffix) := clean_var(df[[paste0(prefix, "ids_total")]]),
      !!paste0("bai_", suffix) := clean_var(df[[paste0(prefix, "baiscal")]])
    )
  }
  read_totals("b1_01_wave_A_baseline.csv", "a", "t1") %>%
    left_join(read_totals("b1_02_wave_M_2year.csv", "m", "t2"), by = "pident") %>%
    left_join(read_totals("b1_03_wave_E_6year.csv", "e", "t3"), by = "pident")
}

wide <- build_nesdo_wide() %>%
  select(-ids_total, -bai_total) %>%
  left_join(wave_totals(), by = "pident")
stopifnot(nrow(wide) == 510)

MEASURES <- tribble(
  ~label,                         ~stem,        ~cutoff,
  "SAS total",                    "apathy",     14,
  "IDS-SR total",                 "ids",        14,
  "BAI total",                    "bai",        10,
  "Anhedonia item (IDS-SR 21)",   "anhedonia",  NA,
  "Depressed mood (IDS-SR 5/10/18)", "sadness", NA,
  "Anxiety (BAI F2 items)",       "anxiety",    NA
)
WAVE_LABELS <- c(t1 = "baseline", t2 = "2 years", t3 = "6 years")

describe <- function(data, sample_label) {
  pmap_dfr(MEASURES, function(label, stem, cutoff) {
    map_dfr(names(WAVE_LABELS), function(t) {
      x <- data[[paste0(stem, "_", t)]]
      x <- x[!is.na(x)]
      tibble(
        sample = sample_label, measure = label, wave = WAVE_LABELS[[t]],
        n = length(x), mean = mean(x), sd = sd(x),
        cutoff = cutoff,
        pct_at_or_above_cutoff = if (is.na(cutoff)) NA_real_ else 100 * mean(x >= cutoff)
      )
    })
  })
}

descriptives <- bind_rows(
  describe(filter(wide, completer), "completers (all three waves, N = 292)"),
  describe(wide, "all available cases (of N = 510)")
)
stopifnot(sum(wide$completer) == 292)

write_csv(descriptives, file.path(OUT, "g9_10_01_wave_descriptives.csv"))
print(descriptives %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = Inf, width = Inf)
