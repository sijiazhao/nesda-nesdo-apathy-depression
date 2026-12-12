# ==============================================================================
# make_example_data.R
# Simulated NESDO-like data for trying out the cross-lagged panel models
# ==============================================================================
#
# FAKE DATA. This script was written with AI assistance (Claude, Anthropic) and
# generates random numbers only. It exists solely to demonstrate the code,
# because the NESDA and NESDO data cannot be shared.
#
# The NESDA and NESDO data cannot be shared. This script writes SIMULATED data
# with the same file names and columns as the cleaned NESDO files, so that the
# cross-lagged panel model scripts can be run end to end:
#
#   analysis/g9_03_clpm_all510.R      bivariate CLPMs (all participants, FIML)
#   analysis/fig_3.R                  Figure 3 from the saved CLPM output
#
# The numbers are random draws. Results obtained from them mean nothing.
#
# Usage (from the repository root):
#   source("example/make_example_data.R")
#   make_example_data()                       # writes data_cleaned/nesdo/*.csv
#   setwd("analysis"); source("g9_03_clpm_all510.R"); source("fig_3.R")
# ==============================================================================

#' Write simulated NESDO baseline, 2-year and 6-year files.
#' @param n          number of baseline participants
#' @param out_dir    folder for the three CSV files
#' @param seed       random seed
#' The defaults match the NESDO sample used in the paper: 510 at baseline, of
#' whom 292 took part in both follow-ups (g9_03_clpm_all510.R checks these counts).
#' @param n_both, n_m_only, n_e_only  numbers attending both / only one follow-up
make_example_data <- function(n = 510, out_dir = "data_cleaned/nesdo", seed = 2026,
                              n_both = 292, n_m_only = 80, n_e_only = 30) {
  set.seed(seed)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Latent symptom levels at three waves. Apathy at one wave predicts
  # anhedonia and low mood at the next (path 0.15), more than the reverse (0.05).
  waves <- c("a", "m", "e")
  lat <- list()
  lat$a <- MASS::mvrnorm(n, rep(0, 4), Sigma = matrix(c(1, .4, .4, .3,
                                                        .4, 1, .6, .4,
                                                        .4, .6, 1, .5,
                                                        .3, .4, .5, 1), 4))
  colnames(lat$a) <- c("apathy", "anhedonia", "sadness", "anxiety")
  for (k in 2:3) {
    prev <- lat[[waves[k - 1]]]
    cur <- prev * 0.6
    cur[, "anhedonia"] <- cur[, "anhedonia"] + 0.15 * prev[, "apathy"]
    cur[, "sadness"]   <- cur[, "sadness"]   + 0.15 * prev[, "apathy"]
    cur[, "apathy"]    <- cur[, "apathy"]    + 0.05 * prev[, "anhedonia"]
    lat[[waves[k]]] <- cur + matrix(rnorm(n * 4, sd = 0.7), n)
  }

  # Ordinal item responses from a latent level
  item <- function(z, max_score) {
    x <- round((pnorm(z + rnorm(length(z), sd = 0.8)) * (max_score + 1)) - 0.5)
    pmin(pmax(x, 0), max_score)
  }

  wave_file <- function(w) {
    L <- lat[[w]]
    up <- w == "a"                                    # baseline columns are capitalised
    sas_nm <- if (up) "AAss" else paste0(w, "ass")
    bai_nm <- if (up) "ABai" else paste0(w, "bai")
    d <- data.frame(pident = 1:n)
    for (i in 1:14) d[[sprintf("%s%02d", sas_nm, i)]] <- item(L[, "apathy"], 3)
    d[[if (up) "aAssscal" else paste0(w, "assscal")]] <- rowSums(d[, sprintf("%s%02d", sas_nm, 1:14)])
    for (i in 1:28) {
      src <- if (i %in% c(17, 19)) "anhedonia" else "sadness"
      d[[sprintf("%sids%02d", w, i)]] <- item(L[, src] * 0.8, 3)
    }
    d[[paste0(w, "ids_total")]] <- rowSums(d[, sprintf("%sids%02d", w, 1:28)])
    for (i in 1:21) d[[sprintf("%s%02d", bai_nm, i)]] <- item(L[, "anxiety"] - 0.8, 3)
    d[[paste0(w, "baiscal")]] <- rowSums(d[, sprintf("%s%02d", bai_nm, 1:21)])
    d
  }

  base <- wave_file("a")
  base$age       <- round(runif(n, 60, 90))
  base$Sexe      <- sample(1:2, n, replace = TRUE, prob = c(.35, .65))   # 2 = female
  base$aframe02  <- sample(1:2, n, replace = TRUE, prob = c(.25, .75))   # 2 = patient
  base$Opleidin  <- round(rnorm(n, 11, 3))
  base$ammsescal <- pmin(30, round(rnorm(n, 28, 1.5)))

  write.csv(base, file.path(out_dir, "b1_01_wave_A_baseline.csv"), row.names = FALSE)
  pattern <- sample(rep(c("both", "m", "e", "none"),
                         c(n_both, n_m_only, n_e_only, n - n_both - n_m_only - n_e_only)))
  for (w in c("m", "e")) {
    keep <- pattern %in% c("both", w)
    write.csv(wave_file(w)[keep, ],
              file.path(out_dir, sprintf("b1_0%d_wave_%s_%s.csv", match(w, waves),
                                         toupper(w), c(m = "2year", e = "6year")[[w]])),
              row.names = FALSE)
  }
  message("Simulated data written to ", normalizePath(out_dir))
  invisible(out_dir)
}
