# =====================================================================
# 09_tables_10_11.R
# Table 10: Russia with and without the February 2022 crisis days.
#           The four calendar dates 24, 25, 28 Feb and 1 Mar 2022 are
#           removed; only 24 and 25 Feb are in the series, because the
#           Moscow Exchange was closed from 28 Feb.
# Table 11 (outcome-conditioned split): calm versus turbulent days, where
#           turbulent = top decile of the squared return in the test sample.
#           The ex ante regimes in Table 11 come from 11_faba_revision.R, section D.
# Needs:  R_output/forecasts_full.rds  (08_forecast_panel.R)
# Output: R_output/paper_tables/table10_russia_with_without.csv
#         R_output/paper_tables/table11_outcome_regimes.csv
# =====================================================================
source("00_setup.R"); source("gaussian_frame.R")
OUTP <- file.path(OUT_DIR, "paper_tables"); dir.create(OUTP, showWarnings = FALSE)
MCS_ALPHA <- 0.10; MCS_B <- 5000

FULL  <- readRDS(file.path(OUT_DIR, "forecasts_full.rds"))
MKT   <- names(FULL)
INDIV <- c("GARCH(1,1)", "EGARCH", "EGARCH-IV", "TGARCH", "FIGARCH",
           "MSM", "LSTM", "EWMA(0.94)", "Unconditional")
w <- function(x, f) write.csv(x, file.path(OUTP, f), row.names = TRUE)
qlike_series <- function(h, tgt) { h <- pmax(h, 1e-8); log(h) + tgt / h }

## MCS p-values (T-max, 5,000 replications, package-default block length)
mcs_p <- function(Loss) {
  nm <- colnames(Loss); colnames(Loss) <- paste0("c", seq_len(ncol(Loss)))
  set.seed(20261018)
  mc <- MCS::MCSprocedure(Loss = Loss, alpha = MCS_ALPHA, B = MCS_B,
                          statistic = "Tmax", verbose = FALSE)
  p <- setNames(rep(0, ncol(Loss)), colnames(Loss))
  sh <- mc@show; p[rownames(sh)] <- sh[, grep("MCS", colnames(sh))[1]]
  setNames(as.numeric(p), nm)
}
ind_full <- function(m) FULL[[m]]$cand[intersect(INDIV, names(FULL[[m]]$cand))]

## ---- Table 10 ------------------------------------------------------------
d <- market_frame("RU"); n <- nrow(d); nt <- length(FULL[["Russia"]]$tgt)
dts <- as.Date(d$date[(n - nt + 1):n])
drop <- dts %in% as.Date(c("2022-02-24", "2022-02-25", "2022-02-28", "2022-03-01"))
cat(sprintf("Russia: %d crisis days found in the test sample\n", sum(drop)))
Lr <- ind_full("Russia"); tgR <- FULL[["Russia"]]$tgt
mk10 <- function(sel) {
  Ls <- sapply(Lr, function(h) qlike_series(h[sel], tgR[sel]))
  data.frame(RMSE  = sapply(Lr, function(h) sqrt(mean((tgR[sel] - h[sel])^2))),
             QLIKE = colMeans(Ls), MCSp = mcs_p(Ls)[names(Lr)]) }
t10 <- cbind(mk10(rep(TRUE, nt)), mk10(!drop))
colnames(t10) <- c("RMSE_full", "QLIKE_full", "MCS_full", "RMSE_excl", "QLIKE_excl", "MCS_excl")
print(round(t10, 4)); w(t10, "table10_russia_with_without.csv")

## ---- Table 11, outcome-conditioned split -------------------------------------
t11 <- do.call(rbind, lapply(MKT, function(m) {
  L <- ind_full(m); tg <- FULL[[m]]$tgt
  turb <- tg >= quantile(tg, 0.9)
  qc <- sapply(L, function(h) mean(qlike_series(h[!turb], tg[!turb])))
  qt <- sapply(L, function(h) mean(qlike_series(h[turb], tg[turb])))
  ct <- suppressWarnings(cor.test(rank(qc), rank(qt), method = "spearman"))
  data.frame(Market = m, BestCalm = names(which.min(qc)), BestTurbulent = names(which.min(qt)),
             Spearman = unname(ct$estimate), p = ct$p.value)
}))
print(t11, row.names = FALSE, digits = 4); w(t11, "table11_outcome_regimes.csv")
