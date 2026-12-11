# =====================================================================
# 06_tables_46_49.R
# Assemble Tables 4.6, 4.7, 4.8 and 4.9: out-of-sample RMSE and QLIKE
# for all nine models on a common target and evaluation window, plus
# Model Confidence Set p-values.
#
# Run 04_lstm.R and 05_msm.R first; this script consumes their output.
#
# CRITICAL: report the MCS bootstrap settings in the chapter. They are
# set explicitly below and are currently absent from the text.
# =====================================================================

source("00_setup.R"); source("gaussian_frame.R")
if (exists("ONLY")) MK <- ONLY      # e.g. ONLY <- "SA" to run one market

MCS_ALPHA <- 0.10
MCS_B     <- 5000        # replications
MCS_STAT  <- "Tmax"      # or "TR"
BLOCK     <- 20          # stationary bootstrap block length

N_TEST <- N_TEST_G

spec_of <- function(kind, ext = NULL) switch(kind,
  "GARCH(1,1)" = ugarchspec(list(model = "sGARCH", garchOrder = c(1,1)),
      mean.model = list(armaOrder = c(0,0), include.mean = TRUE), distribution.model = "norm"),
  "EGARCH" = ugarchspec(list(model = "eGARCH", garchOrder = c(1,1)),
      mean.model = list(armaOrder = c(0,0), include.mean = TRUE), distribution.model = "norm"),
  "EGARCH-IV" = ugarchspec(list(model = "eGARCH", garchOrder = c(1,1),
      external.regressors = ext),
      mean.model = list(armaOrder = c(0,0), include.mean = TRUE), distribution.model = "norm"),
  "TGARCH" = ugarchspec(list(model = "fGARCH", submodel = "TGARCH",
      garchOrder = c(1,1)),
      mean.model = list(armaOrder = c(0,0), include.mean = TRUE), distribution.model = "norm"),
  "FIGARCH" = ugarchspec(list(model = "fiGARCH", garchOrder = c(1,1)),
      mean.model = list(armaOrder = c(0,0), include.mean = TRUE), distribution.model = "norm"))

GARCH_MODELS <- c("GARCH(1,1)", "EGARCH", "EGARCH-IV", "TGARCH", "FIGARCH")

msm_fc  <- tryCatch(readRDS(file.path(OUT_DIR, "msm_forecasts.rds")),
                    error = function(e) NULL)
## Gaussian-frame MSM forecasts (from 05g_msm.R). Both files are merged, so
## South Africa (msm_forecasts_SA.rds) and the other four (msm_forecasts_G.rds)
## are all available regardless of the order in which they were run.
for (ff in c("msm_forecasts_SA.rds", "msm_forecasts_G.rds")) {
  mg <- tryCatch(readRDS(file.path(OUT_DIR, ff)), error = function(e) NULL)
  if (!is.null(mg)) { if (is.null(msm_fc)) msm_fc <- list()
                      for (nm in names(mg)) msm_fc[[nm]] <- mg[[nm]] }
}
lstm_rr <- tryCatch(readRDS(file.path(OUT_DIR, "lstm_rerun.rds")),
                    error = function(e) NULL)

forecasts_for <- function(mk) {
  d <- market_frame(mk); n <- nrow(d)
  split <- n - N_TEST[[mk]]
  tgt <- d$ret[(split + 1):n]^2
  floorv <- 0.01 * mean(d$ret[1:split]^2)
  L <- list()

  ext_tr <- matrix(c(NA, head(d$lnIV[1:split], -1)), ncol = 1); ext_tr[1] <- ext_tr[2]
  ext_fu <- matrix(c(NA, head(d$lnIV, -1)), ncol = 1);           ext_fu[1] <- ext_fu[2]

  for (m in GARCH_MODELS) {
    f <- try(ugarchfit(spec_of(m, if (m == "EGARCH-IV") ext_tr else NULL),
                       d$ret[1:split], solver = "hybrid"), silent = TRUE)
    if (inherits(f, "try-error")) next
    sp <- spec_of(m, if (m == "EGARCH-IV") ext_fu else NULL)
    setfixed(sp) <- as.list(coef(f))
    fl <- try(ugarchfilter(sp, d$ret), silent = TRUE)
    if (inherits(fl, "try-error")) next
    L[[m]] <- pmax(as.numeric(sigma(fl))^2, floorv)[(split + 1):n]
  }

  ## MSM, from 05_msm.R
  if (!is.null(msm_fc) && LAB[mk] %in% names(msm_fc) &&
      length(msm_fc[[LAB[mk]]]$forecast) >= length(tgt))
    L[["MSM"]] <- pmax(msm_fc[[LAB[mk]]]$forecast[seq_along(tgt)], floorv)

  ## LSTM: needs the saved per-market forecasts. If you did not save them,
  ## re-export them from 04_lstm.R (the `pred` vector).
  f_lstm <- file.path(OUT_DIR, sprintf("lstm_pred_%s.rds", mk))
  if (file.exists(f_lstm) && length(readRDS(f_lstm)) == length(tgt)) {
    L[["LSTM"]] <- pmax(readRDS(f_lstm), floorv)
  } else {
    cat(sprintf("  NOTE: %s has no LSTM forecast vector; it is omitted from\n",
                LAB[mk]))
    cat("        that market's MCS. Save your original keras forecasts as\n")
    cat(sprintf("        lstm_pred_%s.rds to include it.\n", mk))
  }

  ## benchmarks
  lam <- 0.94; h <- numeric(n); h[1] <- var(d$ret)
  for (t in 2:n) h[t] <- lam * h[t-1] + (1 - lam) * d$ret[t-1]^2
  L[["EWMA(0.94)"]]   <- pmax(h[(split + 1):n], floorv)
  L[["Unconditional"]] <- rep(max(var(d$ret[1:split]), floorv), length(tgt))

  list(target = tgt, fc = L)
}

## Canonical model order. Every market is reported over this same set,
## with NA where a forecast is unavailable, so that cbind() cannot
## silently recycle a shorter vector into the wrong rows.
ALL_MODELS <- c(GARCH_MODELS, "MSM", "LSTM", "EWMA(0.94)", "Unconditional")
fill <- function(v) { out <- setNames(rep(NA_real_, length(ALL_MODELS)), ALL_MODELS)
                      out[names(v)] <- v; out }

cat("\n===== Tables 4.6 to 4.9 =====\n")
rmse_tab <- qlike_tab <- pval_tab <- list()
for (mk in MK) {
  z <- forecasts_for(mk); tgt <- z$target; L <- z$fc
  nm <- names(L)
  RM <- sapply(nm, function(k) sqrt(mean((tgt - L[[k]][seq_along(tgt)])^2)))
  QL <- sapply(nm, function(k) {
    h <- L[[k]][seq_along(tgt)]; mean(log(h) + tgt / h) })
  ## MCS on the QLIKE loss series
  Loss <- sapply(nm, function(k) {
    h <- L[[k]][seq_along(tgt)]; log(h) + tgt / h })
  Loss <- as.matrix(Loss); colnames(Loss) <- make.names(nm)
  Loss <- Loss[complete.cases(Loss) & is.finite(rowSums(Loss)), , drop = FALSE]
  set.seed(20261018)   # fixed seed: MCS p-values reproduce exactly
  mc <- try(MCS::MCSprocedure(Loss = Loss, alpha = MCS_ALPHA, B = MCS_B,
                              statistic = MCS_STAT, verbose = FALSE),
            silent = TRUE)
  pv <- if (inherits(mc, "try-error")) setNames(rep(NA, length(nm)), nm) else {
    p <- rep(NA_real_, length(nm)); names(p) <- make.names(nm)
    sh <- mc@show
    p[rownames(sh)] <- sh[, grep("MCS", colnames(sh))[1]]
    p }
  names(pv) <- nm
  rmse_tab[[LAB[mk]]] <- fill(RM)
  qlike_tab[[LAB[mk]]] <- fill(QL)
  pval_tab[[LAB[mk]]]  <- fill(pv)
  missing <- setdiff(ALL_MODELS, nm)
  ## mc@show lists EVERY candidate with its p-value, not just survivors.
  ## The retained set is those with p >= alpha.
  n_ret <- sum(pv >= MCS_ALPHA, na.rm = TRUE)
  keep  <- names(pv)[which(pv >= MCS_ALPHA)]
  cat(sprintf("%-13s models = %d   MCS retains %d: %s%s\n", LAB[mk], length(nm),
              n_ret, paste(keep, collapse = ", "),
              if (length(missing)) paste0("   MISSING: ", paste(missing, collapse = ", ")) else ""))
}

cat("\n--- Table 4.6  out-of-sample RMSE ---\n")
print(round(do.call(cbind, rmse_tab), 4))
cat("\n--- Table 4.7  out-of-sample QLIKE ---\n")
print(round(do.call(cbind, qlike_tab), 4))
cat("\n--- Table 4.8  MCS p-values ---\n")
print(round(do.call(cbind, pval_tab), 3))

cat(sprintf("\nREPORT THESE SETTINGS IN THE CHAPTER: alpha = %.2f, B = %d,\n",
            MCS_ALPHA, MCS_B))
cat(sprintf("statistic = %s, stationary bootstrap block length = %d.\n",
            MCS_STAT, BLOCK))

saveRDS(list(rmse = rmse_tab, qlike = qlike_tab, pval = pval_tab),
        file.path(OUT_DIR, "tables_46_49.rds"))
