# =====================================================================
# 05g_msm.R
# Calvet-Fisher binomial Markov-Switching Multifractal, THESIS SPECIFICATION
# (Section 4.3.4): k = 8 multipliers (2^8 = 256 states), b = 2, gamma_k pinned
# at 0.5, so only m0 and sigma are estimated. Exact Hamilton filter.
# Estimated on the training sample only (first 80 per cent), filtered forward
# through the test sample; forecasts are E[sigma^2_{t+1} | F_t].
#
# Set MARKETS_RUN before sourcing (default: all five). Results are merged into
# R_output/msm_forecasts_G.rds. Table 4.5 is printed for comparison.
# =====================================================================
source("00_setup.R"); source("gaussian_frame.R")
if (!exists("MARKETS_RUN")) MARKETS_RUN <- c("BR", "RU", "IN", "CN", "SA")
MARKETS <- MARKETS_RUN

msm8_setup <- function(kbar = 8, b = 2, gamma_k = 0.5) {
  B <- as.matrix(expand.grid(rep(list(0:1), kbar)))          # 1 = high-volatility multiplier m0
  gam <- 1 - (1 - gamma_k)^(b^((1:kbar) - kbar))              # switching probabilities, gam[1] slowest
  A <- matrix(1, nrow(B), nrow(B))
  for (i in 1:kbar) {
    same <- outer(B[, i], B[, i], "==")
    A <- A * ifelse(same, 1 - gam[i] / 2, gam[i] / 2)
  }
  list(B = B, A = A, nones = rowSums(B), kbar = kbar, gam = gam)
}
msm8_state_var <- function(par, S) par[2]^2 * par[1]^S$nones * (2 - par[1])^(S$kbar - S$nones)
msm8_ll <- function(par, x, S, return_filter = FALSE) {
  m0 <- par[1]; sigma <- par[2]
  if (m0 <= 1 || m0 >= 2 || sigma <= 0) return(if (return_filter) NULL else 1e10)
  sd <- sqrt(msm8_state_var(par, S)); ns <- length(sd)
  pi <- rep(1 / ns, ns); ll <- 0
  filt <- if (return_filter) matrix(NA_real_, length(x), ns) else NULL
  for (t in seq_along(x)) {
    pf <- as.numeric(pi %*% S$A) * dnorm(x[t], 0, sd)
    s <- sum(pf)
    if (!is.finite(s) || s <= 0) return(if (return_filter) NULL else 1e10)
    ll <- ll + log(s); pi <- pf / s
    if (return_filter) filt[t, ] <- pi
  }
  if (return_filter) list(ll = ll, filt = filt) else -ll
}
msm8_fit <- function(x, S, starts = list(c(1.3, sd(x)), c(1.5, sd(x)), c(1.2, 0.8 * sd(x)))) {
  best <- NULL
  for (s0 in starts) {
    o <- optim(s0, msm8_ll, x = x, S = S, method = "Nelder-Mead",
               control = list(maxit = 2000, reltol = 1e-10))
    if (is.null(best) || o$value < best$value) best <- o
  }
  list(par = best$par, loglik = -best$value, aic = 2 * best$value + 4,
       bic = 2 * best$value + 2 * log(length(x)))
}
msm8_forecast <- function(par, x_full, n_train, S) {
  f <- msm8_ll(par, x_full, S, return_filter = TRUE)
  pred <- as.numeric((f$filt %*% S$A) %*% msm8_state_var(par, S))   # pred[t] forecasts t+1
  pred[n_train:(length(x_full) - 1)]
}

cat("\n===== Calvet-Fisher MSM, k = 8 (256 states) =====\n")
S <- msm8_setup()
out <- list(); t5 <- NULL
for (mk in MARKETS) {
  d <- market_frame(mk); r <- d$ret; n <- length(r)
  n_test <- N_TEST_G[[mk]]; split <- n - n_test
  f <- msm8_fit(r[1:split], S)
  fc <- msm8_forecast(f$par, r, split, S)
  tgt <- r[(split + 1):n]^2
  fl  <- 0.01 * mean(r[1:split]^2)
  h   <- pmax(fc, fl)
  out[[LAB[mk]]] <- list(par = f$par, fit = f, forecast = fc,
                         rmse = sqrt(mean((tgt - h)^2)), qlike = mean(log(h) + tgt / h))
  saveRDS(fc, file.path(OUT_DIR, sprintf("msm_pred_%s.rds", mk)))
  t5 <- rbind(t5, data.frame(Country = LAB[mk], m0 = f$par[1], sigma = f$par[2],
                             LogLik = f$loglik, AIC = f$aic, BIC = f$bic))
  cat(sprintf("%-13s train = %d  m0 = %.4f  sigma = %.4f  logL = %.1f   test RMSE = %.4f  QLIKE = %.4f\n",
              LAB[mk], split, f$par[1], f$par[2], f$loglik, out[[LAB[mk]]]$rmse, out[[LAB[mk]]]$qlike))
}
cat("\n--- Table 4.5 (training sample only) ---\n"); print(t5, row.names = FALSE, digits = 5)
fG <- file.path(OUT_DIR, "msm_forecasts_G.rds")
old <- if (file.exists(fG)) readRDS(fG) else list()
for (nm in names(out)) old[[nm]] <- out[[nm]]
saveRDS(old, fG)
write.csv(t5, file.path(OUT_DIR, "table_4_5_msm.csv"), row.names = FALSE)
if ("SA" %in% MARKETS) saveRDS(out["South Africa"], file.path(OUT_DIR, "msm_forecasts_SA.rds"))
