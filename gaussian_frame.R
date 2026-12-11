# gaussian_frame.R
# Frame used by the thesis tables: every index-price day is kept, returns are
# 100 * diff(log(price)) on the market's OWN trading days, implied volatility
# is carried forward over missing days. Test sizes follow Table 4.1.
market_frame <- function(mk) {
  d <- load_market(mk)
  d <- d[!is.na(d[[paste0(mk, "_index")]]), ]
  ret <- 100 * diff(log(d[[paste0(mk, "_index")]]))
  d <- d[-1, ]
  ivf <- d[[paste0(mk, "_iv")]]
  for (i in seq_along(ivf)) if (is.na(ivf[i]) && i > 1) ivf[i] <- ivf[i-1]
  first <- which(!is.na(ivf))[1]; ivf[is.na(ivf)] <- ivf[first]
  data.frame(date = d$date, ret = ret, absret = abs(ret), iv = ivf,
             lnIV = log(ivf))
}
N_TEST_G <- c(BR = 706, RU = 632, IN = 706, CN = 519, SA = 720)
