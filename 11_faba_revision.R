# =====================================================================
# 11_faba_revision.R
# Additional analyses for the FABA revision ("Stability of Volatility
# Forecast Rankings in BRICS Equity Markets"), built on the final thesis
# run of 18 October 2026 (Gaussian frame, Table 4.1 test sizes).
#
# Working directory: the repository folder.
# Needs: R_output/forecasts_full.rds, R_output/lstm_pred_XX_seedN.rds,
#        brics_panel_clean.csv, 00_setup.R, gaussian_frame.R
# Writes: R_output/faba_revision/*.csv and console_log.txt
#
# Sections (switch any off in RUN below):
#   S0  Reproduction check against thesis Table 4.7
#   A   RMSE, MAE and QLIKE; squared vs demeaned squared returns; floor use  (R2.5)
#   B   Diebold-Mariano: prespecified benchmarks vs ex post winner,
#       sample-variance and Newey-West long-run variance, bandwidth stated (R2.6)
#   C   Model Confidence Set sensitivity: block length, replications, statistic (R2.6)
#   D   Regimes known at t-1, outcome-conditioned split kept as descriptive,
#       block bootstrap of the regime rankings (R1, R2.3, R2.6)
#   E   Feasible switching rule and equal-weight average (R2.9)
#   F   Evaluation sub-windows, and rolling / expanding re-estimation (R1, R2.6)
#   G   LSTM: floor sensitivity, strictly positive output, QLIKE training (R2.4)
#   H   Data audit: Russia Feb to Apr 2022, IV alignment and carry-forward (R2.2, R2.7)
#   I   EGARCH-IV coefficients with robust standard errors; MSM AIC per obs (R1, R2.9)
#   K   IV level forecasts, one step ahead, timing explicit, ARFIMA corrected (R1, R2.7)
#   J   Range-based proxy (runs only if ohlc_panel.csv is present)         (R1)
#
# Approximate run time on a laptop: S0 to E and H to K under 30 minutes,
# C about 1 to 2 hours, F about 1 to 2 hours, G several hours (run overnight).
# =====================================================================

if (!exists("FABA_TEST")) {
  source("00_setup.R"); source("gaussian_frame.R")
  suppressPackageStartupMessages({ library(rugarch); library(forecast) })
}

RUN <- list(S0 = TRUE, A = TRUE, B = TRUE, C = TRUE, D = TRUE, E = TRUE,
            F_windows = TRUE, F_roll = TRUE, G_floor = TRUE, G_train = TRUE,
            H = TRUE, I = TRUE, K = TRUE, J = TRUE)
if (exists("RUN_OVERRIDE")) for (nm in names(RUN_OVERRIDE)) RUN[[nm]] <- RUN_OVERRIDE[[nm]]

SEED       <- 20261211
MCS_ALPHA  <- 0.10
MCS_B      <- 5000          # baseline, as in the thesis
MCS_B_GRID <- 2000          # replications for the sensitivity grid
BOOT_R     <- if (exists("BOOT_R_TEST")) 200 else 2000          # block bootstrap replications for regime rankings
BOOT_BLOCK <- 20
BURN       <- 200           # same burn-in as the thesis combination exercise
MIN_STATE  <- 30            # minimum earlier days in a state before switching on it
REFIT_EVERY <- 20           # rolling / expanding re-estimation frequency (days)
MSM_REFIT   <- 250          # MSM re-estimation frequency in the expanding scheme
LSTM_SEEDS  <- c(1, 7, 23, 42, 99)
FLOORS      <- c(0.001, 0.01, 0.05)   # shares of the training mean squared return

INDIV <- c("GARCH(1,1)", "EGARCH", "EGARCH-IV", "TGARCH", "FIGARCH",
           "MSM", "LSTM", "EWMA(0.94)", "Unconditional")
CRED  <- setdiff(INDIV, c("LSTM", "Unconditional"))
GARCH_MODELS <- c("GARCH(1,1)", "EGARCH", "EGARCH-IV", "TGARCH", "FIGARCH")

OUTF <- file.path(OUT_DIR, "faba_revision"); dir.create(OUTF, showWarnings = FALSE)
wcsv <- function(x, f) write.csv(x, file.path(OUTF, f), row.names = FALSE)
if (!exists("FABA_TEST")) sink(file.path(OUTF, "console_log.txt"), split = TRUE)
stamp <- function(s) cat(sprintf("\n########## %s   [%s] ##########\n", s, format(Sys.time(), "%H:%M:%S")))
safely <- function(label, expr) {
  t0 <- Sys.time(); stamp(label)
  r <- tryCatch(expr, error = function(e) { cat("  FAILED:", conditionMessage(e), "\n"); NULL })
  cat(sprintf("  [%s finished in %.1f min]\n", label, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(r)
}

## ---------------------------------------------------------------------
## Shared helpers
## ---------------------------------------------------------------------
qlike <- function(h, y) log(h) + y / h

## Diebold-Mariano for one-step forecasts. Positive statistic: model a has
## the higher loss. Reports (i) the sample-variance form used in the thesis
## with the Harvey-Leybourne-Newbold factor for h = 1, and (ii) a
## Newey-West (Bartlett) long-run variance with bandwidth
## L = floor(4 (n/100)^(2/9)), with the same small-sample factor.
nw_lrv <- function(d, L) {
  n <- length(d); u <- d - mean(d); g0 <- sum(u * u) / n; s <- g0
  if (L > 0) for (j in 1:L) s <- s + 2 * (1 - j / (L + 1)) * sum(u[(j + 1):n] * u[1:(n - j)]) / n
  s
}
dm_full <- function(la, lb) {
  d <- la - lb; d <- d[is.finite(d)]; n <- length(d); hln <- sqrt((n - 1) / n)
  L <- floor(4 * (n / 100)^(2 / 9))
  s0 <- mean(d) / sqrt(var(d) / n) * hln
  lrv <- nw_lrv(d, L); s1 <- mean(d) / sqrt(lrv / n) * hln
  c(mean_diff = mean(d), n = n, DM_var = s0, p_var = 2 * pt(-abs(s0), n - 1),
    bandwidth = L, DM_NW = s1, p_NW = 2 * pt(-abs(s1), n - 1))
}

## Model Confidence Set p-values with the block length set explicitly.
## k = NULL reproduces the thesis call, which did not pass a block length
## to MCSprocedure (the package then chooses it).
mcs_p <- function(Loss, k = NULL, B = MCS_B, stat = "Tmax", seed = 20261018) {
  nm <- colnames(Loss); U <- Loss; colnames(U) <- paste0("c", seq_len(ncol(U)))
  set.seed(seed)
  args <- list(Loss = U, alpha = MCS_ALPHA, B = B, statistic = stat, verbose = FALSE)
  if (!is.null(k)) args$k <- k
  mc <- do.call(MCS::MCSprocedure, args)
  sh <- mc@show
  col <- if (stat == "Tmax") "MCS_M" else "MCS_R"
  if (!col %in% colnames(sh)) col <- grep("MCS", colnames(sh))[1]
  p <- setNames(rep(0, ncol(U)), colnames(U))
  p[rownames(sh)] <- sh[, col]
  setNames(as.numeric(p), nm)
}

## Moving block bootstrap index of length n.
mbb_index <- function(n, b) {
  starts <- sample.int(n - b + 1, ceiling(n / b), replace = TRUE)
  idx <- as.vector(sapply(starts, function(s) s:(s + b - 1)))
  idx[1:n]
}

## Per-market objects from the saved thesis run.
FULL <- readRDS(file.path(OUT_DIR, "forecasts_full.rds"))
get_mkt <- function(mk) {
  z <- FULL[[LAB[mk]]]
  d <- market_frame(mk); n <- nrow(d); nt <- length(z$tgt); split <- n - nt
  stopifnot(nt == N_TEST_G[[mk]], isTRUE(all.equal(z$tgt, d$ret[(split + 1):n]^2)))
  FC <- z$cand[INDIV]
  list(mk = mk, lab = LAB[[mk]], d = d, n = n, nt = nt, split = split,
       ret = d$ret[(split + 1):n], y = z$tgt, dates = as.Date(d$date[(split + 1):n]),
       FC = FC, floorv = 0.01 * mean(d$ret[1:split]^2), mu = mean(d$ret[1:split]))
}
M <- lapply(MK, get_mkt); names(M) <- MK
loss_mat <- function(m, sel = rep(TRUE, m$nt), models = INDIV, y = m$y)
  sapply(m$FC[models], function(h) qlike(h[sel], y[sel]))

## ---------------------------------------------------------------------
## S0. Reproduction check
## ---------------------------------------------------------------------
if (RUN$S0) safely("S0 reproduction of thesis Table 4.7", {
  T47 <- cbind(
    Brazil = c(0.9911, 0.9662, 0.9815, 0.9799, 0.9494, 0.9944, 0.9860, 0.9183, 1.3085),
    Russia = c(2.2082, 2.2063, 2.1536, 2.2149, 2.1794, 2.3434, 2.3717, 2.2314, 3.9664),
    India  = c(0.4207, 0.4766, 0.4232, 0.4682, 0.4451, 0.4198, 0.5880, 0.4382, 0.6842),
    China  = c(1.4782, 1.4909, 1.4930, 1.4892, 1.5094, 1.4264, 1.4268, 1.4917, 1.5443),
    "South Africa" = c(0.8068, 0.7660, 0.7524, 0.7628, 0.8166, 0.7955, 0.8838, 0.8314, 0.9109))
  rownames(T47) <- INDIV
  Q <- sapply(M, function(m) colMeans(loss_mat(m))); colnames(Q) <- LAB
  print(round(Q, 4))
  dev <- max(abs(Q - T47[, LAB]))
  cat(sprintf("Largest absolute deviation from thesis Table 4.7: %.5f  [%s]\n", dev,
              ifelse(dev < 0.0006, "MATCH", "CHECK: saved forecasts differ from the thesis run")))
  wcsv(data.frame(Model = INDIV, round(Q, 5), check.names = FALSE), "S0_qlike_reproduced.csv")
})

## ---------------------------------------------------------------------
## A. Loss table: RMSE, MAE, QLIKE on two targets; floor use
## ---------------------------------------------------------------------
if (RUN$A) safely("A losses, targets and floor use", {
  out <- NULL
  for (m in M) {
    e2 <- (m$ret - m$mu)^2
    for (tg in c("squared return", "demeaned squared return")) {
      y <- if (tg == "squared return") m$y else e2
      for (k in INDIV) {
        h <- m$FC[[k]]
        out <- rbind(out, data.frame(Market = m$lab, Target = tg, Model = k,
          RMSE = sqrt(mean((y - h)^2)), MAE = mean(abs(y - h)), QLIKE = mean(qlike(h, y)),
          AtFloor = sum(h <= m$floorv * (1 + 1e-9)), N = m$nt))
      }
    }
    cat(sprintf("%-13s training mean return = %.4f  (mean squared return %.4f; ratio mu^2/E[r^2] = %.4f)\n",
                m$lab, m$mu, mean(m$d$ret[1:m$split]^2), m$mu^2 / mean(m$d$ret[1:m$split]^2)))
  }
  wcsv(out, "A_losses_rmse_mae_qlike_two_targets.csv")
  ## ranking agreement between the two targets
  agr <- do.call(rbind, lapply(split(out, out$Market), function(x) {
    a <- x[x$Target == "squared return", ]; b <- x[x$Target != "squared return", ]
    data.frame(Market = x$Market[1],
               Spearman_QLIKE = cor(rank(a$QLIKE), rank(b$QLIKE), method = "spearman"),
               Spearman_MAE = cor(rank(a$MAE), rank(b$MAE), method = "spearman"),
               Best_QLIKE_sq = a$Model[which.min(a$QLIKE)], Best_QLIKE_demeaned = b$Model[which.min(b$QLIKE)],
               Best_MAE_sq = a$Model[which.min(a$MAE)])
  }))
  print(agr, row.names = FALSE, digits = 3)
  wcsv(agr, "A_target_ranking_agreement.csv")
  cat("Note: forecasts are floored before every loss is computed, so the floor affects RMSE, MAE and QLIKE alike.\n")
})

## ---------------------------------------------------------------------
## B. Diebold-Mariano
## ---------------------------------------------------------------------
if (RUN$B) safely("B Diebold-Mariano with long-run variance", {
  out <- NULL
  for (m in M) {
    Lq <- loss_mat(m); best <- colnames(Lq)[which.min(colMeans(Lq))]
    refs <- list("EWMA(0.94)" = "prespecified benchmark",
                 "GARCH(1,1)" = "prespecified benchmark")
    refs[[best]] <- if (best %in% names(refs)) refs[[best]] else "ex post winner (selected on the test sample; p-values not adjusted for selection)"
    for (rf in names(refs)) for (k in setdiff(INDIV, rf)) {
      r <- dm_full(Lq[, k], Lq[, rf])
      out <- rbind(out, data.frame(Market = m$lab, Reference = rf, Type = refs[[rf]],
                                   Model = k, t(r), check.names = FALSE))
    }
  }
  wcsv(out, "B_diebold_mariano.csv")
  cat("Loss: QLIKE. Loss differential d_t = L(model) - L(reference). Long-run variance: Newey-West,\n",
      "Bartlett kernel, bandwidth floor(4 (n/100)^(2/9)). Small-sample factor sqrt((n-1)/n) (HLN, h = 1).\n")
  print(head(out[out$Market == "Brazil" & out$Reference == "EWMA(0.94)", c("Model", "DM_var", "p_var", "DM_NW", "p_NW", "bandwidth")]), digits = 3)
})

## ---------------------------------------------------------------------
## C. MCS sensitivity
## ---------------------------------------------------------------------
if (RUN$C) safely("C MCS sensitivity", {
  grid <- rbind(
    data.frame(k = NA, B = MCS_B, stat = "Tmax", label = "thesis call (block length not passed)"),
    data.frame(k = 20, B = MCS_B, stat = "Tmax", label = "block 20, as stated in the paper"),
    expand.grid(k = c(5, 10, 40), B = MCS_B_GRID, stat = "Tmax", label = "block sensitivity", stringsAsFactors = FALSE),
    data.frame(k = 20, B = MCS_B_GRID, stat = "TR", label = "range statistic"),
    data.frame(k = 20, B = 1000, stat = "Tmax", label = "replication sensitivity"),
    data.frame(k = 20, B = 10000, stat = "Tmax", label = "replication sensitivity"))
  out <- NULL
  for (m in M) {
    Lq <- loss_mat(m)
    for (g in seq_len(nrow(grid))) {
      kk <- if (is.na(grid$k[g])) NULL else grid$k[g]
      p <- tryCatch(mcs_p(Lq, k = kk, B = grid$B[g], stat = grid$stat[g]),
                    error = function(e) setNames(rep(NA, ncol(Lq)), colnames(Lq)))
      out <- rbind(out, data.frame(Market = m$lab, Block = ifelse(is.na(grid$k[g]), "default", grid$k[g]),
                                   B = grid$B[g], Statistic = grid$stat[g], Setting = grid$label[g],
                                   Model = names(p), p = p, InMCS = p >= MCS_ALPHA))
      cat(sprintf("  %-13s block %-7s B %5d %-4s  set size %d\n", m$lab,
                  ifelse(is.na(grid$k[g]), "default", grid$k[g]), grid$B[g], grid$stat[g],
                  sum(p >= MCS_ALPHA, na.rm = TRUE)))
    }
  }
  wcsv(out, "C_mcs_sensitivity_long.csv")
  sz <- aggregate(InMCS ~ Market + Block + B + Statistic, data = out, FUN = sum)
  wcsv(sz, "C_mcs_set_sizes.csv")
  lstm <- out[out$Model == "LSTM", c("Market", "Block", "B", "Statistic", "p", "InMCS")]
  wcsv(lstm, "C_mcs_lstm_membership.csv")
})

## ---------------------------------------------------------------------
## D. Regimes
## ---------------------------------------------------------------------
ewma_full <- function(r, lam = 0.94) {
  h <- numeric(length(r)); h[1] <- var(r)
  for (t in 2:length(r)) h[t] <- lam * h[t - 1] + (1 - lam) * r[t - 1]^2
  h
}
## State definitions, each a logical vector over the test sample (TRUE = turbulent).
regime_states <- function(m) {
  r <- m$d$ret; n <- m$n; s <- m$split; te <- (s + 1):n
  ## (1) Ex ante, the RegimeEW rule from the thesis: the EWMA
  ##     forecast for day t (which uses returns up to t-1) exceeds the median of
  ##     the EWMA forecasts of all earlier test days. Day 1 is classed as calm.
  h <- m$FC[["EWMA(0.94)"]]
  st1 <- c(FALSE, sapply(2:m$nt, function(t) h[t] > median(h[1:(t - 1)])))
  ## (2) Ex ante, top-decile analogue: trailing 20-day realised variance (returns
  ##     t-20 to t-1) above the 90th percentile of the same measure over the
  ##     previous 500 trading days.
  rv <- as.numeric(stats::filter(r^2, rep(1 / 20, 20), sides = 1))   # rv[t] uses r[t-19..t]
  rv_lag <- c(NA, head(rv, -1))                                      # known at t-1
  st2 <- sapply(te, function(t) rv_lag[t] > quantile(rv_lag[max(1, t - 500):(t - 1)], 0.9, na.rm = TRUE))
  ## (3) Outcome-conditioned (thesis Table 4.11): top decile of r_t^2 in the test sample.
  st3 <- m$y >= quantile(m$y, 0.9)
  list("ex ante: EWMA above expanding median (thesis RegimeEW state)" = st1,
       "ex ante: 20-day realised variance above its trailing 500-day 90th pct" = st2,
       "outcome-conditioned: top decile of squared return (descriptive)" = st3)
}
regime_stats <- function(L, st) {
  qc <- colMeans(L[!st, , drop = FALSE]); qt <- colMeans(L[st, , drop = FALSE])
  c(rho = suppressWarnings(cor(rank(qc), rank(qt), method = "spearman")),
    bestC = which.min(qc), bestT = which.min(qt))
}
if (RUN$D) safely("D regimes known at t-1, with block bootstrap", {
  set.seed(SEED)
  summ <- NULL; perm <- NULL
  for (m in M) {
    L <- loss_mat(m); S <- regime_states(m)
    lvl <- sapply(m$FC[INDIV], function(h) mean(log(h)))
    for (sn in names(S)) {
      st <- S[[sn]]; ok <- !is.na(st); Lk <- L[ok, ]; sk <- st[ok]
      if (sum(sk) < 10 || sum(!sk) < 10) { cat("  ", m$lab, sn, ": too few days in a state, skipped\n"); next }
      qc <- colMeans(Lk[!sk, ]); qt <- colMeans(Lk[sk, ])
      ct <- suppressWarnings(cor.test(rank(qc), rank(qt), method = "spearman"))
      ## Does the turbulent-period ranking simply track the level of the forecast?
      lv <- suppressWarnings(cor(rank(-lvl), rank(qt), method = "spearman"))
      ## moving block bootstrap: rows of the loss matrix and the state vector together
      bs <- replicate(BOOT_R, { i <- mbb_index(length(sk), BOOT_BLOCK)
                                if (length(unique(sk[i])) < 2) return(c(NA, NA, NA))
                                regime_stats(Lk[i, ], sk[i]) })
      rho_b <- bs[1, ]; bc <- table(factor(colnames(L)[bs[2, ]], levels = INDIV))
      bt <- table(factor(colnames(L)[bs[3, ]], levels = INDIV))
      summ <- rbind(summ, data.frame(Market = m$lab, Regime = sn, TurbulentShare = mean(sk),
        TurbulentDays = sum(sk), BestCalm = names(which.min(qc)), BestTurbulent = names(which.min(qt)),
        Spearman = unname(ct$estimate), p_asymptotic = ct$p.value,
        Boot_CI_low = quantile(rho_b, 0.025, na.rm = TRUE), Boot_CI_high = quantile(rho_b, 0.975, na.rm = TRUE),
        Boot_share_negative = mean(rho_b < 0, na.rm = TRUE),
        BestCalm_boot_freq = max(bc) / sum(bc), BestTurb_boot_freq = max(bt) / sum(bt),
        LevelVsTurbRank = lv))
      perm <- rbind(perm, data.frame(Market = m$lab, Regime = sn, Model = INDIV,
        QLIKE_calm = qc, QLIKE_turbulent = qt, Rank_calm = rank(qc), Rank_turbulent = rank(qt),
        MeanLogForecast = lvl, BootFreqBestCalm = as.numeric(bc) / sum(bc),
        BootFreqBestTurbulent = as.numeric(bt) / sum(bt)))
    }
  }
  print(summ[, c("Market", "Regime", "TurbulentShare", "BestCalm", "BestTurbulent", "Spearman",
                 "p_asymptotic", "Boot_CI_low", "Boot_CI_high", "LevelVsTurbRank")], digits = 3, row.names = FALSE)
  wcsv(summ, "D_regime_summary.csv"); wcsv(perm, "D_regime_by_model.csv")
  cat("LevelVsTurbRank: Spearman correlation between a model's average log forecast (higher = larger\n",
      "forecasts) and its turbulent-period rank. Values near +1 mean the turbulent ranking mostly\n",
      "reflects forecast level, which is the mechanical effect Reviewer 2 describes.\n")
})

## ---------------------------------------------------------------------
## E. Feasible switching rule and equal-weight average
## ---------------------------------------------------------------------
if (RUN$E) safely("E switching rule and equal-weight average", {
  out <- NULL; dmo <- NULL; picks <- NULL
  for (m in M) {
    L <- loss_mat(m); st <- regime_states(m)[[1]]; nt <- m$nt
    H <- sapply(m$FC[INDIV], identity)
    eq <- rowMeans(H[, CRED])                              # equal weights, variance level
    sw_reg <- sw_all <- rep(NA_real_, nt); ch <- rep(NA_character_, nt)
    for (t in (BURN + 1):nt) {
      past <- 1:(t - 1)
      cand <- colnames(L)
      a <- which.min(colMeans(L[past, cand, drop = FALSE])); sw_all[t] <- H[t, a]
      same <- past[st[past] == st[t]]
      b <- if (length(same) >= MIN_STATE) which.min(colMeans(L[same, cand, drop = FALSE])) else a
      sw_reg[t] <- H[t, b]; ch[t] <- cand[b]
    }
    k <- (BURN + 1):nt; y <- m$y[k]
    cands <- c(list("Regime switch (t-1 EWMA state)" = sw_reg[k], "Best-so-far switch" = sw_all[k],
                    "Equal-weight average (7 econometric models)" = eq[k]),
               lapply(m$FC[INDIV], function(h) h[k]))
    Lc <- sapply(cands, function(h) qlike(h, y))
    q <- colMeans(Lc)
    out <- rbind(out, data.frame(Market = m$lab, Candidate = names(q), QLIKE = q,
                                 Rank = rank(q), EvalDays = length(k)))
    bestind <- names(which.min(q[INDIV]))
    for (rf in unique(c("EWMA(0.94)", "GARCH(1,1)", bestind)))
      for (cc in names(cands)[1:3]) dmo <- rbind(dmo, data.frame(Market = m$lab, Candidate = cc,
        Reference = rf, RefType = ifelse(rf == bestind & !rf %in% c("EWMA(0.94)", "GARCH(1,1)"),
                                         "ex post best individual", "prespecified benchmark"),
        t(dm_full(Lc[, cc], Lc[, rf])), check.names = FALSE))
    picks <- rbind(picks, data.frame(Market = m$lab, as.data.frame(table(Model = ch[k]))))
    cat(sprintf("%-13s regime switch %.4f | best-so-far %.4f | equal weight %.4f | best individual %s %.4f | EWMA %.4f\n",
                m$lab, q[1], q[2], q[3], bestind, min(q[INDIV]), q["EWMA(0.94)"]))
  }
  wcsv(out, "E_switching_qlike.csv"); wcsv(dmo, "E_switching_dm.csv"); wcsv(picks, "E_switching_model_choices.csv")
})

## ---------------------------------------------------------------------
## F1. Evaluation sub-windows (fixed parameters)
## ---------------------------------------------------------------------
if (RUN$F_windows) safely("F1 evaluation sub-windows", {
  out <- NULL; cor_out <- NULL
  for (m in M) {
    L <- loss_mat(m); cuts <- split(seq_len(m$nt), cut(seq_len(m$nt), 3, labels = FALSE))
    Q <- sapply(cuts, function(ix) colMeans(L[ix, ]))
    colnames(Q) <- sapply(cuts, function(ix) paste(format(m$dates[range(ix)]), collapse = " to "))
    for (j in seq_along(cuts)) out <- rbind(out, data.frame(Market = m$lab, Window = colnames(Q)[j],
      Model = INDIV, QLIKE = Q[, j], Rank = rank(Q[, j])))
    cp <- combn(3, 2)
    for (j in 1:ncol(cp)) cor_out <- rbind(cor_out, data.frame(Market = m$lab,
      WindowA = colnames(Q)[cp[1, j]], WindowB = colnames(Q)[cp[2, j]],
      Spearman = cor(Q[, cp[1, j]], Q[, cp[2, j]], method = "spearman"),
      BestA = INDIV[which.min(Q[, cp[1, j]])], BestB = INDIV[which.min(Q[, cp[2, j]])]))
  }
  wcsv(out, "F1_subwindow_qlike.csv"); wcsv(cor_out, "F1_subwindow_rank_correlation.csv")
  print(cor_out, digits = 3, row.names = FALSE)
})

## ---------------------------------------------------------------------
## F2. Rolling and expanding re-estimation
## ---------------------------------------------------------------------
spec_of <- function(kind, ext = NULL) {
  vm <- switch(kind,
    "GARCH(1,1)" = list(model = "sGARCH", garchOrder = c(1, 1)),
    "EGARCH"     = list(model = "eGARCH", garchOrder = c(1, 1)),
    "EGARCH-IV"  = list(model = "eGARCH", garchOrder = c(1, 1), external.regressors = ext),
    "TGARCH"     = list(model = "fGARCH", submodel = "TGARCH", garchOrder = c(1, 1)),
    "FIGARCH"    = list(model = "fiGARCH", garchOrder = c(1, 1)))
  ugarchspec(vm, mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
             distribution.model = "norm")
}
## MSM (copied from 05g_msm.R so this script does not re-run that file)
msm8_setup <- function(kbar = 8, b = 2, gamma_k = 0.5) {
  B <- as.matrix(expand.grid(rep(list(0:1), kbar)))
  gam <- 1 - (1 - gamma_k)^(b^((1:kbar) - kbar))
  A <- matrix(1, nrow(B), nrow(B))
  for (i in 1:kbar) { same <- outer(B[, i], B[, i], "=="); A <- A * ifelse(same, 1 - gam[i] / 2, gam[i] / 2) }
  list(B = B, A = A, nones = rowSums(B), kbar = kbar, gam = gam)
}
msm8_state_var <- function(par, S) par[2]^2 * par[1]^S$nones * (2 - par[1])^(S$kbar - S$nones)
msm8_ll <- function(par, x, S, return_filter = FALSE) {
  m0 <- par[1]; sigma <- par[2]
  if (m0 <= 1 || m0 >= 2 || sigma <= 0) return(if (return_filter) NULL else 1e10)
  sd <- sqrt(msm8_state_var(par, S)); ns <- length(sd); pi <- rep(1 / ns, ns); ll <- 0
  filt <- if (return_filter) matrix(NA_real_, length(x), ns) else NULL
  for (t in seq_along(x)) {
    pf <- as.numeric(pi %*% S$A) * dnorm(x[t], 0, sd); s <- sum(pf)
    if (!is.finite(s) || s <= 0) return(if (return_filter) NULL else 1e10)
    ll <- ll + log(s); pi <- pf / s; if (return_filter) filt[t, ] <- pi
  }
  if (return_filter) list(ll = ll, filt = filt) else -ll
}
msm8_fit <- function(x, S, starts) {
  best <- NULL
  for (s0 in starts) {
    o <- optim(s0, msm8_ll, x = x, S = S, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-10))
    if (is.null(best) || o$value < best$value) best <- o
  }
  best$par
}
CL <- NULL
roll_garch <- function(m, kind, window) {
  d <- m$d; ext <- if (kind == "EGARCH-IV") { e <- matrix(c(NA, head(d$lnIV, -1)), ncol = 1); e[1] <- e[2]; e } else NULL
  sp <- spec_of(kind, ext)
  ro <- ugarchroll(sp, data = d$ret, n.ahead = 1, forecast.length = m$nt, refit.every = REFIT_EVERY,
                   refit.window = window, window.size = if (window == "moving") m$split else NULL,
                   solver = "hybrid", calculate.VaR = FALSE, keep.coef = FALSE, cluster = CL)
  if (convergence(ro) != 0) ro <- resume(ro, solver = "gosolnp")
  s <- as.data.frame(ro)$Sigma
  if (length(s) != m$nt || any(!is.finite(s))) stop(sprintf("%s %s: incomplete roll", kind, window))
  pmax(s^2, m$floorv)
}
roll_msm <- function(m, S, par0) {
  r <- m$d$ret; out <- numeric(m$nt); pars <- NULL
  starts_at <- seq(1, m$nt, by = MSM_REFIT)
  for (j0 in starts_at) {
    j1 <- min(j0 + MSM_REFIT - 1, m$nt); g0 <- m$split + j0; g1 <- m$split + j1
    par0 <- msm8_fit(r[1:(g0 - 1)], S, starts = list(par0, c(1.3, sd(r[1:(g0 - 1)]))))
    f <- msm8_ll(par0, r[1:(g1 - 1)], S, return_filter = TRUE)
    pred <- as.numeric((f$filt %*% S$A) %*% msm8_state_var(par0, S))   # pred[t] forecasts t+1
    out[j0:j1] <- pred[(g0 - 1):(g1 - 1)]
    pars <- rbind(pars, data.frame(Market = m$lab, FromTestDay = j0, m0 = par0[1], sigma = par0[2]))
  }
  list(fc = pmax(out, m$floorv), pars = pars)
}
if (RUN$F_roll) safely("F2 rolling and expanding re-estimation", {
  CL <<- if (requireNamespace("parallel", quietly = TRUE))
    parallel::makeCluster(max(1, parallel::detectCores() - 1)) else NULL
  S <- msm8_setup(); res <- NULL; msm_pars <- NULL; fc_store <- list()
  for (m in M) {
    for (window in c("recursive", "moving")) {
      FCr <- list()
      for (kind in GARCH_MODELS) {
        t0 <- Sys.time()
        FCr[[kind]] <- tryCatch(roll_garch(m, kind, window), error = function(e) {
          cat("   ", m$lab, kind, window, "FAILED:", conditionMessage(e), "\n"); NULL })
        cat(sprintf("   %-13s %-10s %-9s %.1f min\n", m$lab, kind, window,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      }
      if (window == "recursive") {
        z <- tryCatch(roll_msm(m, S, par0 = c(1.3, sd(m$d$ret[1:m$split]))),
                      error = function(e) { cat("    MSM FAILED:", conditionMessage(e), "\n"); NULL })
        if (!is.null(z)) { FCr[["MSM"]] <- z$fc; msm_pars <- rbind(msm_pars, z$pars) }
        FCr[["Unconditional"]] <- pmax(sapply((m$split + 1):m$n, function(t) var(m$d$ret[1:(t - 1)])), m$floorv)
      } else {
        FCr[["MSM"]] <- NULL
        FCr[["Unconditional"]] <- pmax(sapply((m$split + 1):m$n, function(t) var(m$d$ret[(t - m$split):(t - 1)])), m$floorv)
      }
      FCr[["EWMA(0.94)"]] <- m$FC[["EWMA(0.94)"]]   # no estimated parameters
      FCr[["LSTM"]] <- m$FC[["LSTM"]]               # not re-estimated (fixed weights)
      FCr <- FCr[!sapply(FCr, is.null)]
      fc_store[[paste(m$lab, window)]] <- FCr
      L <- sapply(FCr, function(h) qlike(h, m$y)); q <- colMeans(L)
      qf <- colMeans(loss_mat(m))[names(q)]
      p <- tryCatch(mcs_p(L, k = 20), error = function(e) rep(NA, length(q)))
      res <- rbind(res, data.frame(Market = m$lab, Scheme = ifelse(window == "recursive", "expanding", "rolling"),
                                   Model = names(q), QLIKE = q, Rank = rank(q), QLIKE_fixed = qf,
                                   Rank_fixed = rank(qf), MCS_p = p, InMCS = p >= MCS_ALPHA))
    }
  }
  wcsv(res, "F2_reestimation_qlike.csv"); if (!is.null(msm_pars)) wcsv(msm_pars, "F2_msm_refit_parameters.csv")
  saveRDS(fc_store, file.path(OUTF, "F2_reestimation_forecasts.rds"))
  agr <- do.call(rbind, lapply(split(res, list(res$Market, res$Scheme), drop = TRUE), function(x)
    data.frame(Market = x$Market[1], Scheme = x$Scheme[1],
               Spearman_vs_fixed = cor(x$QLIKE, x$QLIKE_fixed, method = "spearman"),
               Best = x$Model[which.min(x$QLIKE)], Best_fixed = x$Model[which.min(x$QLIKE_fixed)],
               MCS_size = sum(x$InMCS, na.rm = TRUE), Models = nrow(x))))
  print(agr, digits = 3, row.names = FALSE); wcsv(agr, "F2_reestimation_summary.csv")
  ## Regime reversal under re-estimation (expanding scheme, ex ante EWMA state)
  rr <- NULL
  for (m in M) {
    FCr <- fc_store[[paste(m$lab, "recursive")]]; if (is.null(FCr)) next
    L <- sapply(FCr, function(h) qlike(h, m$y))
    for (sn in names(regime_states(m))[c(1, 3)]) {
      st <- regime_states(m)[[sn]]; ok <- !is.na(st)
      qc <- colMeans(L[ok & !st, ]); qt <- colMeans(L[ok & st, ])
      ct <- suppressWarnings(cor.test(rank(qc), rank(qt), method = "spearman"))
      rr <- rbind(rr, data.frame(Market = m$lab, Regime = sn, Spearman = unname(ct$estimate), p = ct$p.value,
                                 BestCalm = names(which.min(qc)), BestTurbulent = names(which.min(qt))))
    }
  }
  wcsv(rr, "F2_reestimation_regimes.csv"); print(rr, digits = 3, row.names = FALSE)
})
if (exists("CL") && !is.null(CL)) { parallel::stopCluster(CL); CL <- NULL }

## ---------------------------------------------------------------------
## G1. LSTM floor sensitivity, thesis network (raw forecasts, all seeds)
## ---------------------------------------------------------------------
if (RUN$G_floor) safely("G1 LSTM floor sensitivity", {
  out <- NULL
  for (m in M) for (sd_ in LSTM_SEEDS) {
    f <- file.path(OUT_DIR, sprintf("lstm_pred_%s_seed%d.rds", m$mk, sd_))
    if (!file.exists(f)) { cat("  missing", f, "\n"); next }
    raw <- readRDS(f); if (length(raw) != m$nt) { cat("  length mismatch", f, "\n"); next }
    base <- mean(m$d$ret[1:m$split]^2)
    for (fl in FLOORS) { h <- pmax(raw, fl * base)
      out <- rbind(out, data.frame(Market = m$lab, Model = "LSTM", Seed = sd_, Floor = fl, NonPositive = sum(raw <= 0),
        BelowFloor = sum(raw < fl * base), QLIKE = mean(qlike(h, m$y)), RMSE = sqrt(mean((m$y - h)^2)))) }
  }
  ## the same floors applied to every other model, for comparison
  for (m in M) for (fl in FLOORS) for (k in setdiff(INDIV, "LSTM")) {
    h <- pmax(m$FC[[k]], fl * mean(m$d$ret[1:m$split]^2))
    out <- rbind(out, data.frame(Market = m$lab, Model = k, Seed = NA, Floor = fl, NonPositive = NA,
      BelowFloor = sum(m$FC[[k]] < fl * mean(m$d$ret[1:m$split]^2)), QLIKE = mean(qlike(h, m$y)),
      RMSE = sqrt(mean((m$y - h)^2))))
  }
  wcsv(out, "G1_lstm_floor_sensitivity.csv")
  print(aggregate(cbind(QLIKE, BelowFloor) ~ Market + Floor, data = out[!is.na(out$Seed), ],
                  FUN = function(v) round(c(min = min(v), med = median(v), max = max(v)), 3)))
})

## ---------------------------------------------------------------------
## G2. LSTM with strictly positive output (softplus): MSE and QLIKE training
## ---------------------------------------------------------------------
make_seq <- function(x, lookback) {
  n <- length(x) - lookback; X <- matrix(NA_real_, n, lookback)
  for (i in seq_len(n)) X[i, ] <- x[i:(i + lookback - 1)]
  list(X = X, Y = x[(lookback + 1):length(x)])
}
run_lstm_pos <- function(m, seed, objective = c("mse", "qlike"), LOOKBACK = 120, UNITS = 50,
                         BATCH = 32, EPOCHS = 50, PATIENCE = 10, VAL = 0.1) {
  objective <- match.arg(objective); library(torch)
  torch_manual_seed(seed); set.seed(seed)
  target <- m$d$ret^2; split <- m$split
  ## scale only (no shift), training portion: keeps zero at zero and the forecast positive
  sc_f <- mean(target[1:split]); sc <- target / sc_f
  s <- make_seq(sc, LOOKBACK); ntr <- split - LOOKBACK
  Xtr <- s$X[1:ntr, , drop = FALSE]; Ytr <- s$Y[1:ntr]
  Xte <- s$X[(ntr + 1):nrow(s$X), , drop = FALSE]
  nval <- floor(VAL * ntr); ntrain <- ntr - nval
  to3 <- function(Mx) torch_tensor(array(Mx, dim = c(nrow(Mx), ncol(Mx), 1)))
  xt <- to3(Xtr[1:ntrain, , drop = FALSE]); yt <- torch_tensor(Ytr[1:ntrain])
  xv <- to3(Xtr[(ntrain + 1):ntr, , drop = FALSE]); yv <- torch_tensor(Ytr[(ntrain + 1):ntr])
  net <- nn_module(initialize = function(u) { self$lstm <- nn_lstm(1, u, batch_first = TRUE); self$fc <- nn_linear(u, 1) },
                   forward = function(x) { o <- self$lstm(x)[[1]]; nnf_softplus(self$fc(o[, dim(o)[2], ])) + 1e-6 })
  lossf <- if (objective == "mse") function(h, y) nnf_mse_loss(h, y) else function(h, y) torch_mean(torch_log(h) + y / h)
  model <- net(UNITS); opt <- optim_adam(model$parameters)
  best <- Inf; bad <- 0; best_state <- NULL; best_ep <- 0
  for (ep in 1:EPOCHS) {
    model$train(); idx <- sample(ntrain)
    for (st in seq(1, ntrain, by = BATCH)) {
      b <- idx[st:min(st + BATCH - 1, ntrain)]; opt$zero_grad()
      l <- lossf(model(xt[b, , , drop = FALSE])$squeeze(2), yt[b]); l$backward(); opt$step()
    }
    model$eval(); vl <- with_no_grad(as.numeric(lossf(model(xv)$squeeze(2), yv)))
    if (vl < best - 1e-12) { best <- vl; bad <- 0; best_ep <- ep
      best_state <- lapply(model$state_dict(), function(z) z$clone()) } else { bad <- bad + 1; if (bad >= PATIENCE) break }
  }
  if (!is.null(best_state)) model$load_state_dict(best_state)
  model$eval(); pred <- with_no_grad(as.numeric(model(to3(Xte))$squeeze(2))) * sc_f
  stopifnot(length(pred) == m$nt)
  list(pred = pred, best_epoch = best_ep, epochs_run = ep, val_loss = best)
}
if (RUN$G_train) safely("G2 LSTM with strictly positive output", {
  if (!requireNamespace("torch", quietly = TRUE)) stop("torch not installed")
  out <- NULL
  for (m in M) for (obj in c("mse", "qlike")) for (sd_ in LSTM_SEEDS) {
    t0 <- Sys.time(); z <- run_lstm_pos(m, sd_, obj)
    saveRDS(z$pred, file.path(OUTF, sprintf("G2_lstm_softplus_%s_%s_seed%d.rds", obj, m$mk, sd_)))
    h <- pmax(z$pred, m$floorv)
    out <- rbind(out, data.frame(Market = m$lab, Objective = obj, Seed = sd_, MinForecast = min(z$pred),
      BelowFloor = sum(z$pred < m$floorv), QLIKE = mean(qlike(h, m$y)), RMSE = sqrt(mean((m$y - h)^2)),
      MAE = mean(abs(m$y - h)), BestEpoch = z$best_epoch, EpochsRun = z$epochs_run,
      QLIKE_thesis_LSTM = mean(qlike(m$FC[["LSTM"]], m$y)), QLIKE_EWMA = mean(qlike(m$FC[["EWMA(0.94)"]], m$y))))
    cat(sprintf("   %-13s %-5s seed %2d  QLIKE %.4f  below floor %d  best epoch %d  (%.1f min)\n", m$lab, obj, sd_,
                tail(out$QLIKE, 1), tail(out$BelowFloor, 1), z$best_epoch, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  wcsv(out, "G2_lstm_softplus.csv")
  ## MCS with the median-seed variant added to the nine models
  mc <- NULL
  for (m in M) for (obj in c("mse", "qlike")) {
    sub <- out[out$Market == m$lab & out$Objective == obj, ]; if (!nrow(sub)) next
    med <- sub$Seed[order(sub$QLIKE)][ceiling(nrow(sub) / 2)]
    h <- pmax(readRDS(file.path(OUTF, sprintf("G2_lstm_softplus_%s_%s_seed%d.rds", obj, m$mk, med))), m$floorv)
    L <- cbind(loss_mat(m), qlike(h, m$y)); colnames(L)[ncol(L)] <- paste0("LSTM-softplus-", obj)
    p <- tryCatch(mcs_p(L, k = 20), error = function(e) rep(NA, ncol(L)))
    mc <- rbind(mc, data.frame(Market = m$lab, Objective = obj, MedianSeed = med, Model = colnames(L),
                               QLIKE = colMeans(L), MCS_p = p))
  }
  wcsv(mc, "G2_lstm_softplus_mcs.csv")
})

## ---------------------------------------------------------------------
## H. Data audit
## ---------------------------------------------------------------------
if (RUN$H) safely("H data audit", {
  p <- read.csv("brics_panel_clean.csv"); p$date <- as.Date(p$date)
  ru <- p[p$date >= as.Date("2022-02-14") & p$date <= as.Date("2022-04-08"), c("date", "RU_index", "RU_iv")]
  d <- market_frame("RU"); ru$ret_used <- d$ret[match(ru$date, as.Date(d$date))]
  ru$iv_used <- d$iv[match(ru$date, as.Date(d$date))]
  ru$in_sample <- ru$date %in% as.Date(d$date)
  print(ru, row.names = FALSE); wcsv(ru, "H_russia_feb_apr_2022.csv")
  aud <- NULL
  for (mk in MK) {
    w <- WIN[[mk]]; q <- p[p$date >= as.Date(w[1]) & p$date <= as.Date(w[2]), ]
    idx <- q[[paste0(mk, "_index")]]; iv <- q[[paste0(mk, "_iv")]]
    trade <- !is.na(idx) & idx > 0
    miss <- trade & is.na(iv); runs <- rle(miss)
    m <- M[[mk]]; te_dates <- m$dates
    te_fill <- sum(q$date %in% te_dates & miss)
    aud <- rbind(aud, data.frame(Market = LAB[mk], IndexDays = sum(trade),
      ZeroOrMissingPrice = sum(!is.na(idx) & idx <= 0), IV_missing_on_index_days = sum(miss),
      IV_filled_forward_in_test = te_fill, Longest_IV_gap_days = max(c(0, runs$lengths[runs$values])),
      IV_on_non_index_days = sum(!trade & !is.na(iv)), First = min(q$date[trade]), Last = max(q$date[trade])))
  }
  print(aud, row.names = FALSE); wcsv(aud, "H_data_treatment_by_market.csv")
  cat("RTSVX values on days the RTS index has no price (Feb to Apr 2022) should be checked against the\n",
      "Bloomberg or Moscow Exchange source: see H_russia_feb_apr_2022.csv.\n")
})

## ---------------------------------------------------------------------
## I. EGARCH-IV coefficients and MSM AIC per observation
## ---------------------------------------------------------------------
if (RUN$I) safely("I EGARCH-IV coefficients and MSM AIC", {
  out <- NULL
  for (m in M) {
    d <- m$d; s <- m$split
    ext_tr <- matrix(c(NA, head(d$lnIV[1:s], -1)), ncol = 1); ext_tr[1] <- ext_tr[2]
    f <- ugarchfit(spec_of("EGARCH-IV", ext_tr), d$ret[1:s], solver = "hybrid")
    rc <- f@fit$robust.matcoef; mc <- f@fit$matcoef
    out <- rbind(out, data.frame(Market = m$lab, Parameter = rownames(rc), Estimate = rc[, 1],
      SE = mc[, 2], p = mc[, 4], RobustSE = rc[, 2], Robust_p = rc[, 4],
      AIC_per_obs = infocriteria(f)[1], Converged = f@fit$convergence == 0))
  }
  out$Parameter[out$Parameter == "vxreg1"] <- "theta_IV"
  print(out[out$Parameter == "theta_IV", ], digits = 4, row.names = FALSE)
  wcsv(out, "I_egarch_iv_coefficients.csv")
  f5 <- file.path(OUT_DIR, "table_4_5_msm.csv")
  if (file.exists(f5)) { t5 <- read.csv(f5)
    t5$N_train <- sapply(t5$Country, function(cn) M[[names(LAB)[match(cn, LAB)]]]$split)
    t5$AIC_per_obs <- t5$AIC / t5$N_train; t5$BIC_per_obs <- t5$BIC / t5$N_train
    print(t5, digits = 5, row.names = FALSE); wcsv(t5, "I_msm_aic_per_obs.csv") }
})

## ---------------------------------------------------------------------
## K. Implied-volatility level forecasts, one step ahead
## Target IV_t; forecast origin t-1. Parameters are estimated on the
## training sample and held fixed; the state (lagged IV, lagged residual,
## fractional filter) is updated with every observation up to t-1.
## Asymmetric regressors are r+_{t-1} = max(r_{t-1}, 0) and
## r-_{t-1} = min(r_{t-1}, 0), so both are known at the origin.
## ---------------------------------------------------------------------
frac_filter <- function(x, d) {            # (1-L)^d x, truncated at the sample start
  n <- length(x); w <- numeric(n); w[1] <- 1
  for (k in 2:n) w[k] <- w[k - 1] * (k - 2 - d) / (k - 1)
  as.numeric(stats::filter(c(rep(0, n - 1), x), w, sides = 1))[n:(2 * n - 1)]
}
iv_forecasts <- function(m) {
  y <- m$d$iv; r <- m$d$ret; n <- m$n; tr <- m$split; te <- (tr + 1):n
  X <- cbind(pos = c(0, pmax(head(r, -1), 0)), neg = c(0, pmin(head(r, -1), 0)))
  a1 <- forecast::Arima(y[1:tr], order = c(1, 0, 1))
  f_arima <- as.numeric(fitted(forecast::Arima(y, model = a1)))[te]
  a2 <- forecast::Arima(y[1:tr], order = c(1, 0, 1), xreg = X[1:tr, ])
  f_arima_x <- as.numeric(fitted(forecast::Arima(y, model = a2, xreg = X)))[te]
  ## ARFIMA: d by maximum likelihood on the training sample only; series centred on the
  ## training mean (fracdiff::diffseries centres on the full-sample mean, which leaks).
  dd <- forecast::arfima(y[1:tr], drange = c(0, 0.5))$d
  mu <- mean(y[1:tr]); u <- frac_filter(y - mu, dd)
  b1 <- forecast::Arima(u[1:tr], order = c(1, 0, 1))
  e1 <- as.numeric(residuals(forecast::Arima(u, model = b1)))
  f_arfima <- (y - e1)[te]           # y_t - one-step error of the ARMA on the filtered series
  b2 <- forecast::Arima(u[1:tr], order = c(1, 0, 1), xreg = X[1:tr, ])
  e2 <- as.numeric(residuals(forecast::Arima(u, model = b2, xreg = X)))
  f_arfima_x <- (y - e2)[te]
  list(actual = y[te], d = dd, fc = list("ARIMA(1,0,1)" = f_arima, "ARIMA+Asymm" = f_arima_x,
       "ARFIMA(1,d,1)" = f_arfima, "ARFIMA+Asymm" = f_arfima_x, "Random Walk" = y[te - 1]),
       coef_x = coef(a2))
}
if (RUN$K) safely("K implied-volatility forecasts, one step ahead", {
  out <- NULL; co <- NULL
  for (m in M) {
    z <- tryCatch(iv_forecasts(m), error = function(e) { cat("  ", m$lab, "FAILED:", conditionMessage(e), "\n"); NULL })
    if (is.null(z)) next
    se <- lapply(z$fc, function(f) (z$actual - f)^2); ae <- lapply(z$fc, function(f) abs(z$actual - f))
    for (k in names(z$fc)) {
      r1 <- if (k == "Random Walk") rep(NA, 7) else dm_full(se[[k]], se[["Random Walk"]])
      r2 <- if (k == "Random Walk") rep(NA, 7) else dm_full(ae[[k]], ae[["Random Walk"]])
      out <- rbind(out, data.frame(Market = m$lab, Model = k, d_ML_train = z$d,
        RMSE = sqrt(mean(se[[k]])), MAE = mean(ae[[k]]),
        DM_SE_NW = r1[6], p_SE_NW = r1[7], DM_AE_NW = r2[6], p_AE_NW = r2[7], Bandwidth = r1[5]))
    }
    co <- rbind(co, data.frame(Market = m$lab, Parameter = names(z$coef_x), Estimate = z$coef_x))
  }
  print(out[, c("Market", "Model", "RMSE", "MAE", "DM_SE_NW", "p_SE_NW")], digits = 4, row.names = FALSE)
  wcsv(out, "K_iv_forecasts.csv"); wcsv(co, "K_iv_asymmetry_coefficients.csv")
  cat("Negative DM: lower loss than the Random Walk. Thesis Table 4.12 ARFIMA errors (about twice the\n",
      "Random Walk) came from an inversion that returned y[t-1] minus the residual; corrected here.\n")
})

## ---------------------------------------------------------------------
## J. Range-based proxy (only if OHLC data are supplied)
## ohlc_panel.csv: date, then for each market XX_open, XX_high, XX_low, XX_close
## Proxy: overnight squared return plus Rogers-Satchell intraday variance, in %^2.
## ---------------------------------------------------------------------
if (RUN$J) safely("J range-based proxy", {
  if (!file.exists("ohlc_panel.csv")) cat("  ohlc_panel.csv not found: skipped.\n") else {
  o <- read.csv("ohlc_panel.csv"); o$date <- as.Date(o$date); out <- NULL
  for (m in M) {
    mk <- m$mk; cols <- paste0(mk, c("_open", "_high", "_low", "_close"))
    if (!all(cols %in% names(o))) { cat("  columns missing for", m$lab, "\n"); next }
    q <- o[!is.na(o[[cols[4]]]), c("date", cols)]; names(q) <- c("date", "O", "H", "Lo", "C")
    q$Cprev <- c(NA, head(q$C, -1))
    q$rs <- 1e4 * (log(q$H / q$C) * log(q$H / q$O) + log(q$Lo / q$C) * log(q$Lo / q$O))
    q$on <- 1e4 * log(q$O / q$Cprev)^2
    q$proxy <- q$rs + q$on; q$pk <- 1e4 * log(q$H / q$Lo)^2 / (4 * log(2)) + q$on
    y <- q$proxy[match(m$dates, q$date)]; yp <- q$pk[match(m$dates, q$date)]
    ok <- is.finite(y) & y > 0
    cat(sprintf("  %-13s matched %d of %d test days; mean proxy %.3f vs mean r^2 %.3f\n", m$lab, sum(ok), m$nt, mean(y[ok]), mean(m$y[ok])))
    L <- sapply(m$FC[INDIV], function(h) qlike(h[ok], y[ok])); Lp <- sapply(m$FC[INDIV], function(h) qlike(h[ok], yp[ok]))
    p <- tryCatch(mcs_p(L, k = 20), error = function(e) rep(NA, ncol(L)))
    out <- rbind(out, data.frame(Market = m$lab, Model = INDIV, QLIKE_RS = colMeans(L), Rank_RS = rank(colMeans(L)),
      QLIKE_Parkinson = colMeans(Lp), QLIKE_sq = colMeans(loss_mat(m, ok)), Rank_sq = rank(colMeans(loss_mat(m, ok))),
      MCS_p_RS = p, MatchedDays = sum(ok)))
  }
  wcsv(out, "J_range_proxy.csv"); print(out, digits = 4, row.names = FALSE)
  }
})

stamp("ALL DONE")
cat("Outputs in", OUTF, "\nZip that folder and send it back.\n")
if (!exists("FABA_TEST")) sink()
