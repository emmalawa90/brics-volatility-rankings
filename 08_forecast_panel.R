# =====================================================================
# 08_forecast_panel.R
# Collects the out-of-sample variance forecasts of the nine models and the
# squared-return target for every market into one file, used by
# 09_tables_10_11.R and 11_faba_revision.R.
#
# Sources 06g_tables_46_49_gaussian.R, which estimates the GARCH-class
# models, reads the saved MSM and LSTM forecasts, and prints Tables 6 to 8.
# Output: R_output/forecasts_full.rds
#   list by market (Brazil, Russia, India, China, South Africa) of
#   cand = named list of nine forecast vectors (unfloored), tgt = squared returns
# =====================================================================
source("00_setup.R")
source("06g_tables_46_49_gaussian.R")     # provides forecasts_for()

INDIV <- c("GARCH(1,1)", "EGARCH", "EGARCH-IV", "TGARCH", "FIGARCH",
           "MSM", "LSTM", "EWMA(0.94)", "Unconditional")
FULL <- list()
for (mk in MK) {
  z <- forecasts_for(mk); tgt <- z$target; L <- z$fc
  have <- intersect(INDIV, names(L))
  if (length(have) < length(INDIV))
    cat(sprintf("  %s: missing %s\n", LAB[mk], paste(setdiff(INDIV, have), collapse = ", ")))
  FULL[[LAB[mk]]] <- list(cand = lapply(L[have], function(h) as.numeric(h[seq_along(tgt)])),
                          tgt = tgt)
}
saveRDS(FULL, file.path(OUT_DIR, "forecasts_full.rds"))
cat("Saved forecasts_full.rds\n")
