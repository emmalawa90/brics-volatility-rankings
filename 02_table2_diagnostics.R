# =====================================================================
# 02_table2_diagnostics.R
# Table 2: pre-estimation diagnostics of daily returns, full sample of
# each market (returns on the market's own trading days, gaussian_frame.R).
#   ADF      augmented Dickey-Fuller statistic, linear trend,
#            lag order trunc((n-1)^(1/3))  (tseries::adf.test default)
#   JB       Jarque-Bera statistic
#   Skew, ExKurt   sample skewness and excess kurtosis
#   LB sq.   Ljung-Box p-value on squared returns, lag 10
#   ARCH-LM  Engle's LM statistic, lag 10 (n * R^2)
#   Hurst    on squared returns: slope of log sd(differences of the cumulated demeaned
#            series) on log lag, lags 2 to 99
# Output: R_output/paper_tables/table2_diagnostics.csv
# =====================================================================
source("00_setup.R"); source("gaussian_frame.R")
OUTP <- file.path(OUT_DIR, "paper_tables"); dir.create(OUTP, showWarnings = FALSE)

skew   <- function(x) { z <- x - mean(x); mean(z^3) / mean(z^2)^1.5 }
exkurt <- function(x) { z <- x - mean(x); mean(z^4) / mean(z^2)^2 - 3 }
arch_lm <- function(x, lags = 10) {
  e <- embed(x^2, lags + 1)
  f <- lm(e[, 1] ~ e[, -1])
  summary(f)$r.squared * length(residuals(f))
}
hurst <- function(x) {
  y <- cumsum(x - mean(x)); lags <- 2:99
  tau <- sapply(lags, function(l) sd(y[-(1:l)] - head(y, -l)))
  unname(coef(lm(log(tau) ~ log(lags)))[2])
}

t2 <- do.call(rbind, lapply(MK, function(mk) {
  r <- market_frame(mk)$ret
  data.frame(Country = LAB[mk], N = length(r),
             ADF     = unname(suppressWarnings(tseries::adf.test(r))$statistic),
             JB      = unname(tseries::jarque.bera.test(r)$statistic),
             Skew    = skew(r), ExKurt = exkurt(r),
             LBsq_p  = Box.test(r^2, lag = 10, type = "Ljung-Box")$p.value,
             ARCH_LM = arch_lm(r), Hurst = hurst(r^2))
}))
print(t2, row.names = FALSE, digits = 5)
write.csv(t2, file.path(OUTP, "table2_diagnostics.csv"), row.names = FALSE)
