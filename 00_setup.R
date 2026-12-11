# =====================================================================
# 00_setup.R
# Paths, packages, data loading and the validation gates.
# Run this first. Every other script sources it.
# =====================================================================

## ---- 1. PATHS -------------------------------------------------------
## Folder holding brics_panel_clean.csv; falls back to the working directory.
DATA_DIR <- getwd()   # run every script with this folder as the working directory

## Fall back to the current working directory if that path is unavailable
## (OneDrive unsynced, folder moved, different machine).
if (!dir.exists(DATA_DIR)) {
  message("DATA_DIR not found:\n  ", DATA_DIR)
  if (file.exists("brics_panel_clean.csv")) {
    DATA_DIR <- getwd()
    message("Using the current working directory instead:\n  ", DATA_DIR)
  } else {
    stop("Cannot locate the data.\n",
         "Either fix DATA_DIR at the top of 00_setup.R, or setwd() to the\n",
         "folder containing brics_panel_clean.csv before sourcing this file.\n",
         "Current working directory: ", getwd())
  }
} else {
  setwd(DATA_DIR)
}
OUT_DIR <- file.path(DATA_DIR, "R_output")
dir.create(OUT_DIR, showWarnings = FALSE)

if (!file.exists("brics_panel_clean.csv"))
  stop("brics_panel_clean.csv not found in ", DATA_DIR)

## ---- 2. PACKAGES ----------------------------------------------------
need <- c("rugarch", "MCS", "forecast", "fracdiff", "tseries")
miss <- need[!sapply(need, requireNamespace, quietly = TRUE)]
if (length(miss)) {
  message("Installing: ", paste(miss, collapse = ", "))
  install.packages(miss, dependencies = TRUE)
}
invisible(lapply(c("rugarch", "forecast", "fracdiff", "tseries", "MCS"),
                 library, character.only = TRUE))
## The LSTM scripts also need the 'torch' package (see README).

## ---- 3. CONSTANTS ---------------------------------------------------
MK  <- c("BR", "RU", "IN", "CN", "SA")
LAB <- c("Brazil", "Russia", "India", "China", "South Africa")
IDX <- c("IBOV", "RTSI", "NIFTY", "CSI300", "JALSH")
IVN <- c("VXEWZ", "RTSVX", "IndiaVIX", "VXFXI", "SAVI")
names(LAB) <- names(IDX) <- names(IVN) <- MK

## ---- 4. LOADERS -----------------------------------------------------
## Everything can be derived from brics_panel_clean.csv alone. If the
## panels/ folder is present it is used; if not, the per-market and
## Chapter 5 panels are rebuilt on the fly from the full panel.

load_panel <- function() {
  d <- read.csv("brics_panel_clean.csv")
  d$date <- as.Date(d$date); d
}

## Windows matching Table 4.1 of the thesis.
WIN <- list(
  BR = c("2011-06-29", "2025-09-23"),
  RU = c("2011-11-10", "2024-06-19"),
  IN = c("2011-06-23", "2025-09-23"),
  CN = c("2011-06-10", "2022-02-10"),
  SA = c("2011-04-26", "2025-09-22"))

build_market <- function(mk) {
  p <- load_panel()
  w <- WIN[[mk]]
  p <- p[p$date >= as.Date(w[1]) & p$date <= as.Date(w[2]), ]
  cols <- c(paste0(mk, c("_index", "_iv", "_ret", "_absret", "_dIV")),
            "VIX", "VXEEM", "dVIX", "dVXEEM")
  p <- p[, c("date", cols)]
  p[!is.na(p[[paste0(mk, "_index")]]), ]
}

load_market <- function(mk) {
  f <- file.path("panels", sprintf("ch4_%s.csv", mk))
  if (file.exists(f)) { d <- read.csv(f); d$date <- as.Date(d$date); d }
  else build_market(mk)
}

build_ch5 <- function() {
  p <- load_panel()
  p <- p[p$date >= as.Date("2011-08-16") & p$date <= as.Date("2022-02-10"), ]
  need <- c(paste0(MK, "_index"), paste0(MK, "_iv"), "VIX", "VXEEM")
  p[complete.cases(p[, need]), ]
}

load_ch5 <- function() {
  f <- file.path("panels", "ch5_common_panel.csv")
  if (file.exists(f)) { d <- read.csv(f); d$date <- as.Date(d$date); d }
  else build_ch5()
}

## Per-market frame with returns, |returns|, dIV and the global indices.
market_frame <- function(mk) {
  d <- load_market(mk)
  keep <- complete.cases(d[, c(paste0(mk, "_ret"), paste0(mk, "_iv"),
                               paste0(mk, "_dIV"), "VIX", "VXEEM")])
  d <- d[keep, ]
  data.frame(date    = d$date,
             ret     = d[[paste0(mk, "_ret")]],
             absret  = d[[paste0(mk, "_absret")]],
             iv      = d[[paste0(mk, "_iv")]],
             dIV     = d[[paste0(mk, "_dIV")]],
             lnIV    = log(d[[paste0(mk, "_iv")]]),
             lnVIX   = log(d$VIX),
             lnVXEEM = log(d$VXEEM))
}

## ---- 5. VALIDATION GATES --------------------------------------------
## Run these before anything else. If GATE 3 fails, stop.
run_gates <- function() {
  p <- load_panel()
  cat("\n============ VALIDATION GATES ============\n")

  v <- p$VIX[p$date == as.Date("2020-03-16")]
  cat(sprintf("GATE 1  VIX 2020-03-16 = %.2f  [%s]\n", v,
              ifelse(abs(v - 82.69) < 0.05, "PASS", "FAIL")))

  cat("GATE 2  COVID troughs (expect 19-24 March 2020)\n")
  y <- p[format(p$date, "%Y") == "2020", ]
  for (mk in MK) {
    s <- y[!is.na(y[[paste0(mk, "_index")]]), ]
    dt <- s$date[which.min(s[[paste0(mk, "_index")]])]
    ok <- dt >= as.Date("2020-03-16") & dt <= as.Date("2020-03-27")
    cat(sprintf("        %-13s %s  [%s]\n", LAB[mk], dt,
                ifelse(ok, "PASS", "FAIL")))
  }

  cat("GATE 3  leverage effect  (THE DECISIVE TEST)\n")
  ok_all <- TRUE
  for (mk in MK) {
    cc <- cor(p[[paste0(mk, "_ret")]], p[[paste0(mk, "_dIV")]],
              use = "complete.obs")
    ok <- cc < -0.15; ok_all <- ok_all && ok
    cat(sprintf("        %-13s corr = %+0.3f  [%s]\n", LAB[mk], cc,
                ifelse(ok, "PASS", "CHECK")))
  }
  cat("        corrupted file gave +0.013 -0.015 -0.071 +0.047 -0.065\n")
  cat("        China is legitimately weaker: VXFXI prices a US-listed ETF\n")
  cat("==========================================\n\n")
  invisible(ok_all)
}

## ---- 6. HELPERS -----------------------------------------------------
## 80/20 split index, matching the Python implementation.
split_at <- function(n) floor(0.8 * n)

## QLIKE loss with the same variance floor used throughout.
qlike <- function(actual_sq, varfc, floor_val) {
  v <- pmax(varfc, floor_val)
  mean(log(v) + actual_sq / v)
}

## Diebold-Mariano on squared-error losses.
dm_test <- function(l1, l2, h = 1) {
  d <- l1 - l2; n <- length(d); db <- mean(d)
  g <- sum((d - db)^2) / n; lrv <- g
  if (h > 1) for (k in 1:(h - 1)) {
    gk <- sum((d[-(1:k)] - db) * (d[1:(n - k)] - db)) / n
    lrv <- lrv + 2 * (1 - k / h) * gk
  }
  db / sqrt(lrv / n)
}

cat("00_setup.R loaded. Data dir:\n  ", DATA_DIR, "\n")
if (!dir.exists("panels"))
  cat("panels/ not found: per-market panels will be rebuilt from\n",
      "  brics_panel_clean.csv automatically. No action needed.\n")
cat("Run  run_gates()  before anything else.\n")
