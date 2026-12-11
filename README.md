# Stability of Volatility Forecast Rankings in BRICS Equity Markets

Replication package for Lawa, E. and Sheefeni, J.P.S., *Stability of Volatility Forecast Rankings in BRICS Equity Markets* (revised submission to FABA).

The package holds the R code and every intermediate file (forecasts, loss matrices and table outputs) behind the tables in the paper. The price and implied-volatility data are not included because the providers' licences do not allow redistribution; "Obtaining the data" below explains how to rebuild the two input files. Every table's output is already saved in `R_output/`, so you can check the numbers without running anything. Re-estimating everything from the prices takes several hours.

## Folder layout

All scripts expect this folder to be the R working directory. Do not move files into subfolders.

```
.
├── 00_setup.R                   packages, constants, data loaders; sourced by every script
├── gaussian_frame.R             return construction and test-window sizes (Table 1)
├── 02_table2_diagnostics.R      pre-estimation diagnostics (Table 2)
├── 05g_msm.R                    Calvet-Fisher MSM, k = 8 (Table 5 and MSM forecasts)
├── 04bg_lstm.R                  LSTM, five seeds per market (LSTM forecasts)
├── 06g_tables_46_49_gaussian.R  GARCH family, EWMA, benchmark; RMSE, QLIKE, MCS (Tables 6 to 8)
├── 08_forecast_panel.R          collects the nine models' forecasts into forecasts_full.rds
├── 09_tables_10_11.R            Russia with and without the crisis days, outcome-based regimes (Tables 10, 11)
├── 10g_tables_43_44_49.R        AIC, parameter estimates, common overlap window (Tables 3, 4, 9)
├── 11_faba_revision.R           robustness analyses (Tables 4, 5, 11 to 19 and the DM tests)
├── run_paper.R                  runs everything in order
├── make_figures.py              Figures 1 and 2 (Python, matplotlib)
└── R_output/
    ├── forecasts_full.rds       test-sample forecasts of the nine models and the squared-return target
    ├── lstm_pred_XX_seedN.rds   LSTM forecasts by market and seed; lstm_pred_XX.rds is the median-QLIKE seed
    ├── lstm_rerun_torch_*.csv   LSTM training summary by seed
    ├── msm_forecasts_G.rds, msm_forecasts_SA.rds   MSM forecasts and filtered probabilities
    ├── table_4_5_msm.csv        Table 5
    ├── tables_46_49.rds         Tables 6 to 8
    ├── paper_tables/            Tables 2, 10 and 11 (outcome split)
    ├── figures/                 Figures 1 and 2 (PNG, 300 dpi)
    ├── chapter_tables_10g/      Tables 3, 4 and 9
    └── faba_revision/           output of 11_faba_revision.R, with console_log.txt
```

The data files `brics_panel_clean.csv` and `ohlc_panel.csv` are not included (see "Obtaining the data").

Some file names and code comments carry the numbering of the first author's doctoral thesis, from which the estimation code comes (for example `06g_tables_46_49_gaussian.R` produces thesis Tables 4.6 to 4.8, which are Tables 6 to 8 here). The table map below gives the paper's numbering.

Market codes: BR Brazil, RU Russia, IN India, CN China, SA South Africa.

## Obtaining the data

The series come from Bloomberg, Investing.com, the Moscow Exchange and the Chicago Board Options Exchange (table below). Their licences do not allow redistribution, so the two input files are not in this repository. The cleaned files are available from the authors on request, subject to the providers' terms.

To rebuild them, download daily closing values for the series below and save two comma-separated files in this folder (or in a folder named `data_private` next to it; `run_paper.R` copies them across).

| Market | Equity index (identifier, source) | Implied volatility (identifier, source) | Local close |
|---|---|---|---|
| Brazil (BR) | Ibovespa (IBOV Index, Bloomberg) | VXEWZ (VXEWZ Index, Bloomberg; published by Cboe) | 17:00 or 18:00 São Paulo |
| Russia (RU) | RTS Index (RTSI$ Index, Bloomberg) | RTSVX (RTSVX Index, Moscow Exchange) | 18:50 Moscow |
| India (IN) | NIFTY 50 (NIFTY Index, Bloomberg) | India VIX (INVIXN Index, Investing.com) | 15:30 Mumbai |
| China (CN) | CSI 300 (000300, Investing.com) | VXFXI (VXFXI Index, Bloomberg; published by Cboe) | 15:00 Shanghai |
| South Africa (SA) | FTSE/JSE All Share (JALSH Index, Bloomberg) | SAVI (SAVIT40 Index, Investing.com) | 17:00 Johannesburg |

VXEWZ and VXFXI are set at the United States close.

**`brics_panel_clean.csv`**: one row per calendar date from 2006-12-29 to 2025-09-23, dates as `YYYY-MM-DD`, missing values left blank. Columns, in this order:

```
date, BR_index, RU_index, IN_index, CN_index, SA_index,
BR_iv, RU_iv, IN_iv, CN_iv, SA_iv, VXEEM, VIX,
BR_ret, BR_absret, BR_dIV, RU_ret, RU_absret, RU_dIV, IN_ret, IN_absret, IN_dIV,
CN_ret, CN_absret, CN_dIV, SA_ret, SA_absret, SA_dIV, dVIX, dVXEEM
```

`XX_index` is the closing index level and `XX_iv` the implied-volatility index. `VIX` and `VXEEM` are the Cboe VIX and Cboe Emerging Markets ETF Volatility Index, used by the validation gates in `00_setup.R`. The remaining columns are derived: `XX_ret` is 100 times the log change in `XX_index`, `XX_absret` its absolute value, and `XX_dIV`, `dVIX` and `dVXEEM` the daily changes in the implied-volatility series. The forecasting results use only `XX_index` and `XX_iv`: `gaussian_frame.R` recomputes returns on each market's own trading days and carries implied volatility forward over missing days.

**`ohlc_panel.csv`**: one row per date from 2011-01-03, with columns

```
date, BR_open, BR_high, BR_low, BR_close, RU_open, RU_high, RU_low, RU_close,
IN_open, IN_high, IN_low, IN_close, SA_open, SA_high, SA_low, SA_close,
CN_open, CN_high, CN_low, CN_close
```

We took these from Investing.com. Blank any row whose high is below the open or close, or whose low is above them (three Russian and four South African rows in our data). In our data these closes match `XX_index` to within 0.1% on every matched test day; check this before running. Section J of `11_faba_revision.R` is skipped if the file is absent.

`00_setup.R` runs three validation gates when it loads the panel. If gate 3 (the leverage effect) fails, the panel is misaligned and nothing downstream can be trusted. The expected values are printed in the script.

### Sample

Returns are 100 times the log price change on each market's own trading days. The last 20% of each market's sample is the test sample: 706, 632, 706, 519 and 720 days.

## Software

R 4.x with `rugarch`, `MCS`, `forecast`, `fracdiff` and `tseries`; `torch` for the LSTM (run `torch::install_torch()` once after installing the package). `00_setup.R` installs any missing package. Record your versions with `sessionInfo()`.

## How to run

Open R, set the working directory to this folder and run:

```r
source("run_paper.R")
```

By default `run_paper.R` re-estimates every model except the LSTM and rebuilds the tables, using the saved LSTM forecasts in `R_output/` (about 3 to 5 hours, mostly the MCS sensitivity grid and the rolling re-estimation). Set `REESTIMATE_LSTM <- TRUE` before sourcing to retrain the LSTM as well (several more hours).

To run a single step, source the script directly in a fresh R session. The order is:

1. `02_table2_diagnostics.R`
2. `05g_msm.R` (MSM, minutes)
3. `04bg_lstm.R` with `MARKETS_RUN <- c("BR","RU","IN","CN","SA")` (hours; optional, forecasts are saved)
4. `08_forecast_panel.R` (runs `06g_tables_46_49_gaussian.R` first)
5. `09_tables_10_11.R`
6. `10g_tables_43_44_49.R` (retrains the LSTM on the common window, 1 to 3 hours; `run_paper.R` skips it unless `REESTIMATE_LSTM` is `TRUE`, and its saved outputs are in `R_output/chapter_tables_10g`)
7. `11_faba_revision.R`

Section S0 of `11_faba_revision.R` checks the saved QLIKE values against Table 7 and prints the largest deviation (0.00005 in our run). Switch sections on or off in the `RUN` list at the top of the script. Sections C (MCS sensitivity), F2 (re-estimation) and G2 (LSTM retraining) are the slow ones.

## Random seeds

| Step | Seed |
|---|---|
| LSTM, every script | 1, 7, 23, 42, 99 (`torch_manual_seed` and `set.seed`); the median-QLIKE seed is reported |
| Model Confidence Set bootstrap | 20261018 |
| Revision analyses (block bootstrap of regime rankings) | 20261211 |

## Where each table comes from

| Paper table | Script | Output file |
|---|---|---|
| 1 Sample periods and windows | `gaussian_frame.R` | `N_TEST_G` |
| 2 Pre-estimation diagnostics | `02_table2_diagnostics.R` | `paper_tables/table2_diagnostics.csv` |
| 3 AIC per observation | `10g_tables_43_44_49.R` | `chapter_tables_10g/table_4_3_aic.csv` |
| 4 EGARCH-IV estimates | `10g_tables_43_44_49.R`, `11` section I | `table_4_4_all_coefficients.csv`, `faba_revision/I_egarch_iv_coefficients.csv` |
| 5 MSM estimates | `05g_msm.R`, `11` section I | `table_4_5_msm.csv`, `faba_revision/I_msm_aic_per_obs.csv` |
| 6 to 8 RMSE, QLIKE, MCS p-values | `06g_tables_46_49_gaussian.R` (via `08_forecast_panel.R`) | `tables_46_49.rds`; check in `faba_revision/S0_qlike_reproduced.csv` |
| 9 Common overlap window | `10g_tables_43_44_49.R` | `chapter_tables_10g/table_4_9_*.csv` |
| 10 Russia with and without the closure days | `09_tables_10_11.R` | `paper_tables/table10_russia_with_without.csv` |
| 11 Calm and turbulent rankings | `11` section D (`09_tables_10_11.R` for the outcome-based split) | `faba_revision/D_regime_*.csv`, `paper_tables/table11_outcome_regimes.csv` |
| 12 Implied-volatility forecasts | `11` section K | `faba_revision/K_iv_*.csv` |
| 13 LSTM seeds, floor, positive output | `10g`, `11` section G | `table_4_9_lstm_seed_qlike.csv`, `faba_revision/G1_*.csv`, `G2_*.csv` |
| 14 MAE | `11` section A | `faba_revision/A_losses_rmse_mae_qlike_two_targets.csv` |
| 15 Re-estimation and sub-windows | `11` section F | `faba_revision/F1_*.csv`, `F2_*.csv` |
| 16 Range-based proxy | `11` section J | `faba_revision/J_range_proxy.csv` |
| 17 MCS sensitivity | `11` section C | `faba_revision/C_mcs_*.csv` |
| 18 Switching rule and equal-weight average | `11` section E | `faba_revision/E_switching_*.csv` |
| 19 Russia around the 2022 closure | `11` section H | `faba_revision/H_russia_feb_apr_2022.csv` |
| 20 Data sources and alignment | `11` section H | `faba_revision/H_data_treatment_by_market.csv` |
| Figure 1 Returns and test samples | `make_figures.py` | `figures/figure1_returns.png` |
| Figure 2 Regime rank correlations | `make_figures.py` (from section D of `11`) | `figures/figure2_regimes.png` |
| Diebold-Mariano tests in the text | `11` section B | `faba_revision/B_diebold_mariano.csv` |

## Notes

- The MCS uses `MCS::MCSprocedure` with the T-max statistic, 5,000 replications and the package's default block length. Section C reports other choices.

## Citation

Lawa, E. and Sheefeni, J.P.S. Stability of volatility forecast rankings in BRICS equity markets. Revised submission, FABA.
