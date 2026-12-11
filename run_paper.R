# run_paper.R
# Rebuilds every table in "Stability of Volatility Forecast Rankings in BRICS
# Equity Markets" (Lawa and Sheefeni). Fresh R session, working directory =
# this folder.
#
# Default: the LSTM forecasts saved in R_output/ are used, so no network is
# retrained. Run time is roughly 3 to 5 hours, mostly the MCS sensitivity grid
# (11, section C) and the rolling re-estimation (11, section F).
#
# Set REESTIMATE_LSTM <- TRUE before sourcing to retrain every LSTM as well
# (five seeds per market in 04bg, 10g and 11 section G; add several hours).

## The data files are not in the public repository (see "Obtaining the data"
## in README.md). Put them in this folder, or in a folder named data_private
## next to it, before running.
stopifnot(file.exists("00_setup.R"))
for (f in c("brics_panel_clean.csv", "ohlc_panel.csv")) {
  alt <- file.path("..", "data_private", f)
  if (!file.exists(f) && file.exists(alt)) file.copy(alt, f)
}
if (!file.exists("brics_panel_clean.csv"))
  stop("brics_panel_clean.csv not found. See 'Obtaining the data' in README.md.")
if (!file.exists("ohlc_panel.csv"))
  message("ohlc_panel.csv not found: the range-based proxy (Table 16) will be skipped.")
if (!exists("REESTIMATE_LSTM")) REESTIMATE_LSTM <- FALSE
t_start <- Sys.time()
step <- function(f) { cat("\n\n########", f, "########\n"); source(f, echo = FALSE) }

## Table 2: pre-estimation diagnostics
step("02_table2_diagnostics.R")

## Table 5 and the MSM forecasts, all five markets
if (exists("MARKETS_RUN")) rm(MARKETS_RUN)
step("05g_msm.R")

## LSTM forecasts (optional; saved forecasts are used otherwise)
if (REESTIMATE_LSTM) {
  MARKETS_RUN <- c("BR", "RU", "IN", "CN", "SA")
  step("04bg_lstm.R")
  rm(MARKETS_RUN)
}

## Tables 6 to 8 (08_forecast_panel.R sources 06g itself) and the forecast file
if (exists("ONLY")) rm(ONLY)
step("08_forecast_panel.R")

## Table 10 and the outcome-conditioned split of Table 11
step("09_tables_10_11.R")

## Tables 3, 4 and 9. Table 9 includes an LSTM column, which needs retraining
## on the common window, so 10g runs only when the LSTM is re-estimated. Its
## saved outputs are in R_output/chapter_tables_10g.
if (REESTIMATE_LSTM) step("10g_tables_43_44_49.R")

## Revision analyses: Tables 4, 5 (robust SEs, AIC), 11 to 19 and the DM tests
if (!REESTIMATE_LSTM) RUN_OVERRIDE <- list(G_train = FALSE)
step("11_faba_revision.R")

cat("\nDone in", format(round(difftime(Sys.time(), t_start, units = "mins"))), "\n")
sessionInfo()
