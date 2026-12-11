# =====================================================================
# 10g_tables_43_44_49.R
# Puts Tables 4.3, 4.4 and 4.9 on the SAME specification as Tables 4.6 to 4.8:
# constant mean, Gaussian innovations, rugarch hybrid solver, training sample =
# first 80 per cent (Table 4.1 test sizes), MSM with k = 8, LSTM as in 04bg.
#
#   Table 4.3 : AIC per observation of the five GARCH-class models, training sample
#   Table 4.4 : parameter estimates (all models, all markets; pick the best)
#   Table 4.9 : out-of-sample QLIKE and MCS p-values on the common window
#               2011-11-10 to 2022-02-10 (first 80 per cent training, last 20 per cent test)
#
# Fresh R session, working directory = this folder.
# It can run in a second R window while 08_forecast_panel.R is running.
# The LSTM part (five seeds x five markets) is the slow bit, roughly 1 to 3 hours.
# To skip it for now:   LSTM_SEEDS <- NULL   before sourcing (Table 4.9 then has no LSTM column).
# Output: R_output/chapter_tables_10g/*.csv  (zip that folder and send it back)
# =====================================================================
source("00_setup.R"); source("gaussian_frame.R")
suppressPackageStartupMessages(library(rugarch))
if (!exists("LSTM_SEEDS")) LSTM_SEEDS <- c(1, 7, 23, 42, 99)
OUTD <- file.path(OUT_DIR, "chapter_tables_10g"); dir.create(OUTD, showWarnings = FALSE)
WIN_START <- as.Date("2011-11-10"); WIN_END <- as.Date("2022-02-10")
MCS_ALPHA <- 0.10; MCS_B <- 5000; MCS_STAT <- "Tmax"
GARCH_MODELS <- c("GARCH(1,1)", "EGARCH", "EGARCH-IV", "TGARCH", "FIGARCH")
ALL_MODELS <- c(GARCH_MODELS, "MSM", "LSTM", "EWMA(0.94)", "Unconditional")

## ---- reuse the function definitions (only) from the earlier scripts ----------
grab_functions <- function(file, keep = NULL) {
  for (e in parse(file)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
        identical(e[[3]][[1]], as.name("function")) &&
        (is.null(keep) || as.character(e[[2]]) %in% keep)) eval(e, envir = globalenv())
  }
}
grab_functions("05g_msm.R", c("msm8_setup", "msm8_state_var", "msm8_ll", "msm8_fit", "msm8_forecast"))
grab_functions("06g_tables_46_49_gaussian.R", "spec_of")

## ---- Tables 4.3 and 4.4 --------------------------------------------------------
cat("\n===== Tables 4.3 and 4.4 (Gaussian, constant mean, training sample) =====\n")
aic <- NULL; coefs <- NULL
for (mk in MK) {
  d <- market_frame(mk); n <- nrow(d); split <- n - N_TEST_G[[mk]]
  ext_tr <- matrix(c(NA, head(d$lnIV[1:split], -1)), ncol = 1); ext_tr[1] <- ext_tr[2]
  for (m in GARCH_MODELS) {
    f <- try(ugarchfit(spec_of(m, if (m == "EGARCH-IV") ext_tr else NULL),
                       d$ret[1:split], solver = "hybrid"), silent = TRUE)
    if (inherits(f, "try-error")) { cat(sprintf("  %s %s failed\n", LAB[mk], m)); next }
    ic <- infocriteria(f)
    aic <- rbind(aic, data.frame(Market = LAB[mk], Model = m, AIC_per_obs = ic[1],
                                 BIC_per_obs = ic[2], LogLik = likelihood(f), N = split))
    mc <- f@fit$robust.matcoef
    coefs <- rbind(coefs, data.frame(Market = LAB[mk], Model = m, Param = rownames(mc),
                                     Estimate = mc[, 1], RobustSE = mc[, 2],
                                     t = mc[, 3], p = mc[, 4], row.names = NULL))
  }
  cat(sprintf("  %s done\n", LAB[mk]))
}
write.csv(aic, file.path(OUTD, "table_4_3_aic.csv"), row.names = FALSE)
write.csv(coefs, file.path(OUTD, "table_4_4_all_coefficients.csv"), row.names = FALSE)
wide <- reshape(aic[, c("Market", "Model", "AIC_per_obs")], idvar = "Market",
                timevar = "Model", direction = "wide")
print(wide, digits = 5, row.names = FALSE)

## ---- LSTM for the common window (same network as 04bg_lstm.R) -------------------
lstm_oos <- function(target, split, seed) {
  library(torch)
  LOOKBACK <- 120; BATCH <- 32; VAL_SPLIT <- 0.1; EPOCHS <- 50; PATIENCE <- 10; UNITS <- 50
  net <- nn_module(
    initialize = function(units) { self$lstm <- nn_lstm(1, units, batch_first = TRUE); self$fc <- nn_linear(units, 1) },
    forward = function(x) { o <- self$lstm(x)[[1]]; self$fc(o[, dim(o)[2], ]) })
  torch_manual_seed(seed); set.seed(seed)
  n <- length(target); lo <- min(target[1:split]); hi <- max(target[1:split])
  sc <- (target - lo) / (hi - lo)
  m <- n - LOOKBACK; X <- matrix(NA_real_, m, LOOKBACK)
  for (i in seq_len(m)) X[i, ] <- sc[i:(i + LOOKBACK - 1)]
  Y <- sc[(LOOKBACK + 1):n]
  ntr <- split - LOOKBACK
  nval <- floor(VAL_SPLIT * ntr); ntrain <- ntr - nval
  to3 <- function(M) torch_tensor(array(M, dim = c(nrow(M), ncol(M), 1)))
  xt <- to3(X[1:ntrain, , drop = FALSE]); yt <- torch_tensor(Y[1:ntrain])
  xv <- to3(X[(ntrain + 1):ntr, , drop = FALSE]); yv <- torch_tensor(Y[(ntrain + 1):ntr])
  xe <- to3(X[(ntr + 1):nrow(X), , drop = FALSE])
  model <- net(UNITS); opt <- optim_adam(model$parameters)
  best <- Inf; bad <- 0; best_state <- NULL
  for (ep in 1:EPOCHS) {
    model$train(); idx <- sample(ntrain)
    for (st in seq(1, ntrain, by = BATCH)) {
      b <- idx[st:min(st + BATCH - 1, ntrain)]
      opt$zero_grad()
      loss <- nnf_mse_loss(model(xt[b, , , drop = FALSE])$squeeze(2), yt[b])
      loss$backward(); opt$step()
    }
    model$eval()
    with_no_grad({ vl <- as.numeric(nnf_mse_loss(model(xv)$squeeze(2), yv)) })
    if (vl < best - 1e-12) { best <- vl; bad <- 0; best_state <- lapply(model$state_dict(), function(z) z$clone()) }
    else { bad <- bad + 1; if (bad >= PATIENCE) break }
  }
  if (!is.null(best_state)) model$load_state_dict(best_state)
  model$eval(); with_no_grad({ ps <- as.numeric(model(xe)$squeeze(2)) })
  ps * (hi - lo) + lo
}

## ---- Table 4.9 -----------------------------------------------------------------
cat("\n===== Table 4.9: common window", format(WIN_START), "to", format(WIN_END), "=====\n")
S <- msm8_setup(); QL9 <- list(); PV9 <- list(); RM9 <- list(); LS9 <- list()
for (mk in MK) {
  d <- market_frame(mk); d <- d[d$date >= WIN_START & d$date <= WIN_END, ]
  n <- nrow(d); split <- floor(0.8 * n); tgt <- d$ret[(split + 1):n]^2
  floorv <- 0.01 * mean(d$ret[1:split]^2); L <- list()
  ext_tr <- matrix(c(NA, head(d$lnIV[1:split], -1)), ncol = 1); ext_tr[1] <- ext_tr[2]
  ext_fu <- matrix(c(NA, head(d$lnIV, -1)), ncol = 1);           ext_fu[1] <- ext_fu[2]
  for (m in GARCH_MODELS) {
    f <- try(ugarchfit(spec_of(m, if (m == "EGARCH-IV") ext_tr else NULL), d$ret[1:split], solver = "hybrid"), silent = TRUE)
    if (inherits(f, "try-error")) next
    sp <- spec_of(m, if (m == "EGARCH-IV") ext_fu else NULL); setfixed(sp) <- as.list(coef(f))
    fl <- try(ugarchfilter(sp, d$ret), silent = TRUE)
    if (inherits(fl, "try-error")) next
    L[[m]] <- pmax(as.numeric(sigma(fl))^2, floorv)[(split + 1):n]
  }
  fm <- msm8_fit(d$ret[1:split], S); L[["MSM"]] <- pmax(msm8_forecast(fm$par, d$ret, split, S), floorv)
  h <- numeric(n); h[1] <- var(d$ret)
  for (t in 2:n) h[t] <- 0.94 * h[t - 1] + 0.06 * d$ret[t - 1]^2
  L[["EWMA(0.94)"]] <- pmax(h[(split + 1):n], floorv)
  L[["Unconditional"]] <- rep(max(var(d$ret[1:split]), floorv), length(tgt))
  if (length(LSTM_SEEDS)) {
    cat(sprintf("  %s: LSTM, %d seeds ...\n", LAB[mk], length(LSTM_SEEDS)))
    ps <- lapply(LSTM_SEEDS, function(s) pmax(lstm_oos(d$ret^2, split, s), floorv))
    qs <- sapply(ps, function(p) mean(log(p) + tgt / p))
    L[["LSTM"]] <- ps[[order(qs)[ceiling(length(qs) / 2)]]]            # median seed by QLIKE
    LS9[[LAB[mk]]] <- qs
  }
  nm <- names(L)
  QL <- sapply(nm, function(k) mean(log(L[[k]]) + tgt / L[[k]]))
  RM <- sapply(nm, function(k) sqrt(mean((tgt - L[[k]])^2)))
  Loss <- sapply(nm, function(k) log(L[[k]]) + tgt / L[[k]]); colnames(Loss) <- make.names(nm)
  set.seed(20261018)
  mc <- MCS::MCSprocedure(Loss = Loss, alpha = MCS_ALPHA, B = MCS_B, statistic = MCS_STAT, verbose = FALSE)
  p <- rep(NA_real_, length(nm)); names(p) <- make.names(nm)
  sh <- mc@show; p[rownames(sh)] <- sh[, grep("MCS", colnames(sh))[1]]; names(p) <- nm
  fillv <- function(v) { o <- setNames(rep(NA_real_, length(ALL_MODELS)), ALL_MODELS); o[names(v)] <- v; o }
  QL9[[LAB[mk]]] <- fillv(QL); PV9[[LAB[mk]]] <- fillv(p); RM9[[LAB[mk]]] <- fillv(RM)
  cat(sprintf("  %-13s test days = %d, MCS retains %d of %d\n", LAB[mk], length(tgt), sum(p >= MCS_ALPHA, na.rm = TRUE), length(nm)))
}
w <- function(M, f) write.csv(do.call(cbind, M), file.path(OUTD, f))
w(QL9, "table_4_9_qlike.csv"); w(PV9, "table_4_9_mcs_p.csv"); w(RM9, "table_4_9_rmse.csv")
if (length(LS9)) write.csv(do.call(cbind, LS9), file.path(OUTD, "table_4_9_lstm_seed_qlike.csv"))
cat("\n--- Table 4.9 QLIKE ---\n"); print(round(do.call(cbind, QL9), 4))
cat("\n--- Table 4.9 MCS p ---\n"); print(round(do.call(cbind, PV9), 3))
cat("\nDone. Zip the folder ", OUTD, " and send it back.\n")
