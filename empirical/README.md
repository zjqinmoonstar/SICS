# Empirical replication

There are three distinct tasks: **prepare** the historical predictor panel, **fit** a model from that panel, or **replay** Tables 4–5 from the bundled forecasts. For a quick reproducibility check, start with the frozen-forecast replay below; it does not require downloading the raw FRED-MD vintage or refitting any model.

Use the [September 2025 FRED-MD vintage](https://www.stlouisfed.org/-/media/project/frbstl/stlouisfed/research/fred-md/historical-vintages-of-fred-md-2015-01-to-2025-12.zip) (member `FRED-MD_2025m09.csv`). The panel covers July 1962–December 2024 and uses retrospective interpolation for the two April 2020 gaps; this is not a live-vintage forecast exercise. To match the actual production input, code 5 is log level (the historical project rule, not the generic FRED-MD prescription); code 6 is log difference. Transformations are rounded to ten significant digits before interpolation. The rebuilt calendar, column order, and all 92,250 numeric cells matched the archived production calendar.

```sh
python -m pip install -r empirical/requirements.txt
python empirical/prepare_panel.py /path/to/FRED-MD_2025m09.csv outputs/panel.csv
python empirical/fit_ar1.py outputs/panel.csv outputs/ar1.csv
python empirical/pcr_rw/run.py outputs/panel.csv outputs/pcr_rw.csv
python empirical/far/run.py outputs/panel.csv outputs/far.csv
python empirical/score_forecasts.py /path/to/paired_forecasts.csv outputs/scores
```

Table 4 groups results by **forecast-origin year**, not target year. For the December 2023 origin, horizons 2 and 3 use January and February 2024 targets. The scorer preserves these origin groups.

The scoring CSV has columns `method,rolling_origin,h,target,actual,prediction`. Supply Ours and the eleven manuscript benchmarks at all 408 common monthly origins (January 1990–December 2023) for each horizon. It outputs RMAE × 100 and HLZ one-sided p-values (50,000 draws, fixed seed). Scoring does not fit the models. `reproduce_tables45.py` is the archive-specific verification driver, not the portable scorer.

Historical producer code is indexed by method: [Ours](ours/), [MS/TX](ms_tx/), [PCR/SW and rolling OLS](pcr_rw/), [FAR](far/), [adaptive group lasso](aglasso/). The PCR, rolling OLS, and FAR commands above refit the reported specifications only: no-intercept PCR and rolling OLS, and no-intercept FAR with one lagged response. Some other historical scripts use original working directories or require inputs and packages beyond the portable utilities. The MS/TX reconstruction can refit the final regressions from the historical calendar and archived supports and breaks: `python empirical/ms_tx/reconstruct.py /path/to/calendar_interpolated.csv /path/to/combined_results.json outputs/ms_tx.csv`. It does not reselect variables or breaks. The frozen forecast matrix is bundled below for scoring replay. Large fit caches, machine-specific launch infrastructure, and some third-party refit dependencies are not bundled.

Ours uses the fixed 104-column dictionary. Widths 1/5/10 are used for screening; widths 5/10 for joint CV. Both CV and final fitting omit IC1. CV uses the historical 0.50 ratio configuration; final prediction retains the selected tuning and applies the 0.75 threshold with the no-break fallback. The response-variance-scaled stabilizer and regime-specific IC2 penalty follow the application settings. The final OLS has an intercept. The AGLASSO row uses eight groups, gamma = 1, a Moore–Penrose pilot, BIC, and direct no-intercept forecasts.

## Replay the published Tables 4–5 from frozen model forecasts

Use CPython 3.12 x86-64 (verified with 3.12.7 and the NumPy/pandas/SciPy versions in `requirements.txt`). Keep assertions enabled.

```sh
python -m pip install -r empirical/requirements.txt
python empirical/verify_frozen_tables45.py
python empirical/score_forecasts.py empirical/replay/paired_forecasts.csv outputs/scores
```

`replay/paired_forecasts.csv` is the archived 14,688-row long-form forecast matrix, covering 12 methods, 408 origins and three horizons. It combines the historical verified rows other than AR(1), the current AR(1) intercept forecasts and the current gamma-1 coarse-grid AGLASSO forecasts. It contains published-study forecasts and realized CPI log differences, not the source FRED-MD predictor panel.

The verifier checks the exact archived input hash, all 144 labeled printed RMAE cells, all 33 printed one-sided p-values, and the 33 integer lower-tail counts taken from the original historical/AR(1)/AGLASSO score bundles. It uses the independently defined portable scorer and the archived expected values. Optionally pass the manuscript TeX path to check the two table labels directly. This re-scores archived forecasts; it does not refit all 12 models.

The compact calendar fingerprint can be checked with `python empirical/verify_calendar.py /path/to/FRED-MD_2025m09.csv`. The portable AR(1) entry point was also freshly refit at all 1,224 origin/horizon pairs; maximum absolute prediction difference to the saved forecasts was 1.01e-16.

See [Ours replay](ours/README.md) for the archived tuning metadata and scripts to check model fitting from the reconstructed calendar.
