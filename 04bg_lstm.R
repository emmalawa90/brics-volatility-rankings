# =====================================================================
# 04b_lstm_torch.R
# LSTM re-run using the R `torch` package.
#
# WHY THIS EXISTS: torch for R downloads libtorch directly and needs no
# Python, conda or reticulate. On Windows that avoids the TensorFlow
# environment problem entirely.
#
#   install.packages("torch")
#   torch::install_torch()        # one-off, downloads libtorch
#
# CAVEAT: this is a different framework from your original keras model.
# Use it if fixing TensorFlow proves painful, and say so in the text.
# The architecture below mirrors the keras one: one LSTM layer, a dense
# output, Adam, MSE loss, early stopping on a 10 per cent validation cut.
# =====================================================================

source("00_setup.R"); source("gaussian_frame.R")

if (!exists("MARKETS_RUN")) MARKETS_RUN <- "SA"
MARKETS   <- MARKETS_RUN   # Gaussian frame, Table 4.1 test sizes
LOOKBACK  <- 120
BATCH     <- 32
VAL_SPLIT <- 0.1
EPOCHS    <- 50
PATIENCE  <- 10
UNITS     <- 50               # set to your original value
SEEDS     <- c(1, 7, 23, 42, 99)
ORIG_TEST <- N_TEST_G

if (!requireNamespace("torch", quietly = TRUE))
  stop("install.packages('torch'); torch::install_torch()")
library(torch)
if (!torch::torch_is_installed())
  stop("run torch::install_torch() once, then restart R")
cat("torch is available\n")

make_seq <- function(x, lookback) {
  n <- length(x) - lookback
  X <- matrix(NA_real_, n, lookback)
  for (i in seq_len(n)) X[i, ] <- x[i:(i + lookback - 1)]
  list(X = X, Y = x[(lookback + 1):length(x)])
}

lstm_net <- nn_module(
  initialize = function(units) {
    self$lstm <- nn_lstm(input_size = 1, hidden_size = units, batch_first = TRUE)
    self$fc   <- nn_linear(units, 1)
  },
  forward = function(x) {
    out <- self$lstm(x)[[1]]
    self$fc(out[ , dim(out)[2], ])
  }
)

run_one <- function(mk, seed) {
  torch_manual_seed(seed); set.seed(seed)
  d <- market_frame(mk); r <- d$ret
  target <- r^2; n <- length(target)
  split <- n - ORIG_TEST[[mk]]
  lo <- min(target[1:split]); hi <- max(target[1:split])
  sc <- (target - lo) / (hi - lo)

  s <- make_seq(sc, LOOKBACK)
  ntr <- split - LOOKBACK
  Xtr <- s$X[1:ntr, , drop = FALSE]; Ytr <- s$Y[1:ntr]
  Xte <- s$X[(ntr + 1):nrow(s$X), , drop = FALSE]
  Yte <- s$Y[(ntr + 1):length(s$Y)]

  nval <- floor(VAL_SPLIT * ntr); ntrain <- ntr - nval
  to3 <- function(M) torch_tensor(array(M, dim = c(nrow(M), ncol(M), 1)))
  xt <- to3(Xtr[1:ntrain, , drop = FALSE]); yt <- torch_tensor(Ytr[1:ntrain])
  xv <- to3(Xtr[(ntrain + 1):ntr, , drop = FALSE]); yv <- torch_tensor(Ytr[(ntrain + 1):ntr])
  xe <- to3(Xte)

  model <- lstm_net(UNITS)
  opt <- optim_adam(model$parameters)
  best <- Inf; bad <- 0; best_state <- NULL; best_ep <- 0
  for (ep in 1:EPOCHS) {
    model$train()
    idx <- sample(ntrain)
    for (st in seq(1, ntrain, by = BATCH)) {
      b <- idx[st:min(st + BATCH - 1, ntrain)]
      opt$zero_grad()
      loss <- nnf_mse_loss(model(xt[b, , , drop = FALSE])$squeeze(2), yt[b])
      loss$backward(); opt$step()
    }
    model$eval()
    with_no_grad({
      vl <- as.numeric(nnf_mse_loss(model(xv)$squeeze(2), yv))
    })
    if (vl < best - 1e-12) {
      best <- vl; bad <- 0; best_ep <- ep
      best_state <- lapply(model$state_dict(), function(z) z$clone())
    } else {
      bad <- bad + 1
      if (bad >= PATIENCE) break
    }
  }
  if (!is.null(best_state)) model$load_state_dict(best_state)

  model$eval()
  with_no_grad({ pred_s <- as.numeric(model(xe)$squeeze(2)) })
  pred <- pred_s * (hi - lo) + lo
  act  <- Yte * (hi - lo) + lo
  floorv <- 0.01 * mean(target[1:split])
  pf <- pmax(pred, floorv)

  saveRDS(pred, file.path(OUT_DIR, sprintf("lstm_pred_%s_seed%d.rds", mk, seed)))
  data.frame(Market = LAB[mk], Seed = seed,
             RMSE = sqrt(mean((pred - act)^2)),
             MAE = mean(abs(pred - act)),
             DA = mean(sign(diff(pred)) == sign(diff(act))),
             R2 = 1 - sum((pred - act)^2) / sum((act - mean(act))^2),
             QLIKE = mean(log(pf) + act / pf),
             BelowFloor = sum(pred < floorv), TestN = length(act),
             BestEpoch = best_ep)
}

cat("\n===== LSTM re-run (torch) =====\n")
res <- do.call(rbind, lapply(MARKETS, function(mk)
  do.call(rbind, lapply(SEEDS, function(s) {
    cat(sprintf("  %s seed %d ...\n", LAB[mk], s)); run_one(mk, s) }))))
print(res, row.names = FALSE, digits = 4)

cat("\n--- seed distribution ---\n")
for (v in c("RMSE", "MAE", "DA", "R2", "QLIKE", "BelowFloor"))
  cat(sprintf("  %-11s mean %8.4f   min %8.4f   max %8.4f\n", v,
              mean(res[[v]]), min(res[[v]]), max(res[[v]])))

saveRDS(res, file.path(OUT_DIR, "lstm_rerun_torch_G.rds"))
write.csv(res, file.path(OUT_DIR, "lstm_rerun_torch_G.csv"), row.names = FALSE)
## Promote the median-QLIKE seed to the canonical forecast for each market,
## so 06g_tables_46_49_gaussian.R and 08_forecast_panel.R can find it.
for (mk in unique(res$Market)) {
  code <- names(LAB)[match(mk, LAB)]
  sub  <- res[res$Market == mk, ]
  med  <- sub$Seed[order(sub$QLIKE)][ceiling(nrow(sub) / 2)]
  file.copy(file.path(OUT_DIR, sprintf("lstm_pred_%s_seed%d.rds", code, med)),
            file.path(OUT_DIR, sprintf("lstm_pred_%s.rds", code)),
            overwrite = TRUE)
  cat(sprintf("  %-13s median-QLIKE seed %d promoted to lstm_pred_%s.rds\n",
              mk, med, code))
}
cat("\nAll five markets now have a canonical LSTM forecast vector.\n")
cat("Run 08_forecast_panel.R next.\n")
