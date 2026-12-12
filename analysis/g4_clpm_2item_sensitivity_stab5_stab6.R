# ==============================================================================
# g4_clpm_2item_sensitivity_stab5_stab6.R
# Sensitivity CLPM using a 2-item anhedonia composite (IDS19 + IDS21).
# Outputs are written with a "_2item" suffix to keep the main 1-item
# manuscript outputs (from g4_clpm_main_fig5_stab3_stab4.R and g4_clpm_4variable_sfig6.R) intact.
#
# Rationale: the main analysis uses IDS21 alone (capacity for pleasure) as the
# canonical anhedonia indicator. As a sensitivity check, we ran the bivariate
# and 4-variable CLPMs with the 2-item composite (IDS19 General interest +
# IDS21 Capacity for pleasure), excluding IDS22 (interest in sex) per Zhao
# et al. 2026 JNNP showing IDS22 tracks pure depression.
# ==============================================================================

required_packages <- c("tidyverse", "lavaan")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE)

baseline <- read_csv("../data_cleaned/nesdo/b1_01_wave_A_baseline.csv", show_col_types = FALSE)
wave_m   <- read_csv("../data_cleaned/nesdo/b1_02_wave_M_2year.csv",   show_col_types = FALSE)
wave_e   <- read_csv("../data_cleaned/nesdo/b1_03_wave_E_6year.csv",   show_col_types = FALSE)

clean_var <- function(x) ifelse(x < 0, NA, x)

bai_fear_items <- c("ABai04","ABai05","ABai09","ABai10","ABai11",
                    "ABai14","ABai15","ABai16","ABai17")
ids_anhedonia_items <- c("aids17","aids19")          # 2-item composite
ids_sadness_items   <- c("aids05","aids10","aids16")

compute_scale <- function(df, items, min_valid_prop = 0.5) {
  item_data <- df %>% select(any_of(items)) %>% mutate(across(everything(), clean_var))
  n_items <- ncol(item_data)
  if (n_items == 0) return(rep(NA, nrow(df)))
  min_valid <- ceiling(n_items * min_valid_prop)
  apply(item_data, 1, function(row) {
    if (sum(!is.na(row)) >= min_valid) mean(row, na.rm = TRUE) else NA
  })
}

sem_data <- baseline %>%
  transmute(
    pident,
    apathy_t1    = clean_var(aAssscal),
    anxiety_t1   = compute_scale(baseline, bai_fear_items),
    anhedonia_t1 = compute_scale(baseline, ids_anhedonia_items),
    sadness_t1   = compute_scale(baseline, ids_sadness_items)
  ) %>%
  inner_join(
    wave_m %>% transmute(
      pident,
      apathy_t2    = clean_var(massscal),
      anxiety_t2   = compute_scale(wave_m, tolower(gsub("^A","m",bai_fear_items))),
      anhedonia_t2 = compute_scale(wave_m, gsub("^a","m",ids_anhedonia_items)),
      sadness_t2   = compute_scale(wave_m, gsub("^a","m",ids_sadness_items))
    ), by = "pident"
  ) %>%
  inner_join(
    wave_e %>% transmute(
      pident,
      apathy_t3    = clean_var(eassscal),
      anxiety_t3   = compute_scale(wave_e, tolower(gsub("^A","e",bai_fear_items))),
      anhedonia_t3 = compute_scale(wave_e, gsub("^a","e",ids_anhedonia_items)),
      sadness_t3   = compute_scale(wave_e, gsub("^a","e",ids_sadness_items))
    ), by = "pident"
  )

sem_data_z <- sem_data %>% mutate(across(-pident, ~scale(.)[,1]))
cat("SEM data (3 waves):", nrow(sem_data), "\n")

# Bivariate CLPM helper
fit_bivariate <- function(d, sym_root) {
  mod <- sprintf('
    apathy_t2  ~ a1*apathy_t1 + s1*%1$s_t1
    %1$s_t2    ~ b1*%1$s_t1 + c1*apathy_t1
    apathy_t3  ~ a2*apathy_t2 + s2*%1$s_t2
    %1$s_t3    ~ b2*%1$s_t2 + c2*apathy_t2
    apathy_t1 ~~ %1$s_t1
    apathy_t2 ~~ %1$s_t2
    apathy_t3 ~~ %1$s_t3
  ', sym_root)
  fit <- lavaan::sem(mod, data = d, missing = "fiml", std.lv = TRUE)
  pe <- lavaan::parameterEstimates(fit, standardized = TRUE)
  pe %>% filter(label %in% c("s1","c1","s2","c2")) %>%
    mutate(direction = ifelse(label %in% c("s1","s2"), "Symptom→Apathy", "Apathy→Symptom"),
           period    = ifelse(label %in% c("s1","c1"), "Baseline → 2yr", "2yr → 6yr"))
}

biv_anh <- fit_bivariate(sem_data_z, "anhedonia") %>% mutate(model = "Anhedonia (2-item)")
biv_sad <- fit_bivariate(sem_data_z, "sadness")   %>% mutate(model = "Low mood")
biv_anx <- fit_bivariate(sem_data_z, "anxiety")   %>% mutate(model = "Anxiety")

clpm_2item <- bind_rows(biv_anh, biv_sad, biv_anx) %>%
  transmute(Model = model, Direction = direction, Period = period,
            Beta = est, SE = se, p = pvalue,
            sig = case_when(pvalue < .001 ~ "***", pvalue < .01 ~ "**",
                            pvalue < .05 ~ "*", TRUE ~ ""))

write_csv(clpm_2item, file.path(output_dir, "g4_clpm_2item_sensitivity_01_clpm_2item_sensitivity.csv"))
cat("Saved: outputs/g4_clpm_2item_sensitivity_01_clpm_2item_sensitivity.csv\n")

# ---- Full 4-variable CLPM (2-item) -----------------------------------------

full_clpm <- '
  apathy_t2    ~ ap_ap1*apathy_t1 + an_ap1*anhedonia_t1 + sa_ap1*sadness_t1 + ax_ap1*anxiety_t1
  anhedonia_t2 ~ ap_an1*apathy_t1 + an_an1*anhedonia_t1 + sa_an1*sadness_t1 + ax_an1*anxiety_t1
  sadness_t2   ~ ap_sa1*apathy_t1 + an_sa1*anhedonia_t1 + sa_sa1*sadness_t1 + ax_sa1*anxiety_t1
  anxiety_t2   ~ ap_ax1*apathy_t1 + an_ax1*anhedonia_t1 + sa_ax1*sadness_t1 + ax_ax1*anxiety_t1

  apathy_t3    ~ ap_ap2*apathy_t2 + an_ap2*anhedonia_t2 + sa_ap2*sadness_t2 + ax_ap2*anxiety_t2
  anhedonia_t3 ~ ap_an2*apathy_t2 + an_an2*anhedonia_t2 + sa_an2*sadness_t2 + ax_an2*anxiety_t2
  sadness_t3   ~ ap_sa2*apathy_t2 + an_sa2*anhedonia_t2 + sa_sa2*sadness_t2 + ax_sa2*anxiety_t2
  anxiety_t3   ~ ap_ax2*apathy_t2 + an_ax2*anhedonia_t2 + sa_ax2*sadness_t2 + ax_ax2*anxiety_t2

  apathy_t1    ~~ anhedonia_t1 + sadness_t1 + anxiety_t1
  anhedonia_t1 ~~ sadness_t1 + anxiety_t1
  sadness_t1   ~~ anxiety_t1
  apathy_t2    ~~ anhedonia_t2 + sadness_t2 + anxiety_t2
  anhedonia_t2 ~~ sadness_t2 + anxiety_t2
  sadness_t2   ~~ anxiety_t2
  apathy_t3    ~~ anhedonia_t3 + sadness_t3 + anxiety_t3
  anhedonia_t3 ~~ sadness_t3 + anxiety_t3
  sadness_t3   ~~ anxiety_t3
'

fit_full <- lavaan::sem(full_clpm, data = sem_data_z, missing = "fiml", std.lv = TRUE)
pe <- lavaan::parameterEstimates(fit_full, standardized = TRUE)
cross <- pe %>% filter(label != "" & !grepl("ap_ap|an_an|sa_sa|ax_ax", label) & op == "~") %>%
  mutate(period = ifelse(grepl("1$", label), "T1->T2", "T2->T3"),
         from   = case_when(grepl("^ap_", label) ~ "Apathy",
                            grepl("^an_", label) ~ "Anhedonia",
                            grepl("^sa_", label) ~ "Sadness",
                            grepl("^ax_", label) ~ "Anxiety"),
         to     = case_when(grepl("_ap[12]$", label) ~ "Apathy",
                            grepl("_an[12]$", label) ~ "Anhedonia",
                            grepl("_sa[12]$", label) ~ "Sadness",
                            grepl("_ax[12]$", label) ~ "Anxiety"))
cross$fdr <- p.adjust(cross$pvalue, method = "BH")
write_csv(cross %>% select(period, from, to, est, se, pvalue, fdr, std.all),
          file.path(output_dir, "g4_clpm_2item_sensitivity_02_full_clpm_2item_cross_lagged.csv"))
cat("Saved: outputs/g4_clpm_2item_sensitivity_02_full_clpm_2item_cross_lagged.csv\n")

cat("\nDone.\n")
