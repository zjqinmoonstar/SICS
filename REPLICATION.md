# SICS replication

Run the examples at the repository root. Use a separate writable output directory for each design and method. Create the parent directory before running a command. R 4.4 with jsonlite, digest, MASS, Matrix, glmnet, gglasso, strucchange, Rcpp, RcppArmadillo and a C++ toolchain is recommended. For Python use Python 3.12 and empirical/requirements.txt. Use one BLAS thread per worker.

## Main tables and figures

| Item | Example command or source |
|---|---|
| Table 1 | Rscript simulation/table1/run.R 1 outputs/t1 1,2,3 --save-fits |
| Table 2 | Rscript simulation/table2/run.R 1 1 TX_DIRECTORY outputs/t2 |
| Table 3 | Rscript simulation/table3/run.R 31 outputs/t3 1,2 |
| Tables 4 and 5, Appendix B | `python empirical/run_tables45.py empirical/FRED-MD_2025m09.csv outputs/tables45` |
| Figures 1, 2 | Rscript figures/figure1/run.R outputs/f1 and the corresponding figure2 driver |
| Figure 3 | Compile the TikZ source in figures/figure3 |
| Figure 4 | Rscript figures/figure4/run.R outputs/f4 then Rscript figures/figure4/render_panels.R outputs/f4 |
| Figure 5 | Rscript figures/figure5/render.R TABLE2_CSV outputs/f5 |
| Figure 6 | `python figures/figure6/plot_raw_cpi.py --source empirical/FRED-MD_2025m09.csv --out outputs/f6` |

Table 1 uses cells 1–27 and Table 3 uses 31–57. Omit the comma-separated replication list for 200 fits per cell. Use the aggregate.R file in each of simulation/table2 and simulation/table3 to pool complete output. For Table 1, `summary.json` and `criteria.csv` report `RMSE` directly as defined in equation (4.4). Only replications with the correct break count contribute. In each true regime, compare the full coefficient vectors, setting unselected coefficients to zero. Sum the squared errors across these regimes and replications, divide by `RMSE_denominator` (the number of true regimes times the number of correct-count replications), and take the square root. If no replication has the correct break count, `RMSE` is missing (`null` in JSON and `NA` in CSV). Use forecast origins for the period columns of Table 4.

The repository includes the official September 2025 FRED-MD vintage in `empirical/FRED-MD_2025m09.csv`. The Tables 4 and 5 command verifies the raw file and runs `empirical/prepare_panel.py` to generate `outputs/tables45/calendar.csv` before fitting the models. Figure 6 uses the same raw file.

For Table 2 supply the Tu and Xie sources eBIC.R, gBIC.R, cluster_point.R, epison_screening.R, agl.R and BA.R together in TX_DIRECTORY. The fixed Q matrix in appendix/c10 and the group mapping under empirical are model inputs.

## Supplemental experiments

In the examples, REP denotes an integer from 1 to 200. Use distinct file names for individual fits.

| Item | Command or source |
|---|---|
| C.1, original and generalized inverse | Rscript appendix/c01/formal/run.R 160 1 outputs/c01 |
| C.1, ridge | Rscript appendix/c01/formal/ridge.R 160 1 outputs/ridge |
| C.2 | Rscript appendix/c02/benchmark.R 200 outputs/time.csv |
| C.3 | Rscript appendix/c03/confirm.R outputs/c03 1000 |
| C.4 | Rscript appendix/c04/confirm.R outputs/c04 1 200 |
| C.5 | Rscript appendix/c05/from_table1_fits.R outputs/t1 outputs/c05.csv |
| C.6 | Rscript appendix/c06/run_one.R appendix/c06 REP 0.3 |
| C.7 | Rscript appendix/c07/run500.R outputs/t500.json REP SEED paper |
| C.7 | Rscript appendix/c07/t600/run.R outputs/t600.json REP paper |
| C.8 | Rscript appendix/c08/generate.R . outputs/inputs 1,201,401 |
| C.9, Table 16 | Rscript appendix/tables16_17.R 16 1 1 outputs/t16 |
| C.10, Table 17 | Rscript appendix/tables16_17.R 17 1 1 outputs/t17 |
| C.11 | Rscript appendix/c11/no_break/run.R appendix/c11/no_break 1 170911001 outputs/weak.json |
| C.11 | Rscript appendix/c11/with_break/configure.R SCRATCH 1 200 |
| C.12 | Rscript appendix/c12/run.R appendix/c12 sics REP outputs/s.json paper |
| C.12 | Rscript appendix/c12/ratio/run.R REP outputs/ratio paper |
| C.13 | empirical/ours/eta075/run.R and empirical/aglasso/runner.py |
| C.14 | Rscript appendix/c14/generate_inputs.R SCRATCH |
| C.15 | python empirical/score_forecasts.py --help |

For Table 9 run both C.1 commands for p in 160, 380, 390, 398, 402, 410, 450 and 500 and REP in 1–200. Use the cancor and ginv rows from formal/summarize.R for the first two rows. For the five ridge rows run Rscript appendix/summarize_tables.R 9 outputs/ridge. C.2 times only the screening calculation. In C.4 run workers 1–4 and use summarize.R. C.5 needs Table 1 fits saved with --save-fits. In C.6 collect the JSON lines for correlations 0, 0.3, 0.6 and 0.9 and pass the file to summarize_runs.py.

C.7 accepts paper for the ceiling dates and grid for the 0.317/0.691 fractions plus one. The default is grid. Supply the seed explicitly for T=500. Keep each sample length and date rule separate and use appendix/c07/t600/summarize.R on 200 draws.

For C.8 generate IDs 1–600 in batches. Run Rscript appendix/c08/original/worker.R appendix/c08/original 1 outputs/inputs outputs/original and use normalized in place of original for the second arm. Use the same generated input files for both arms. Each worker verifies the job ID and the input checksum. The summary also checks that the two arms used identical inputs. Run python appendix/c08/summarize_runs.py outputs/original outputs/normalized for the complete grid.

For Tables 16 and 17 the arguments are TABLE DESIGN REP OUTPUT. Use designs 1–7 and 1–14 respectively, each with REP in 1–200. The drivers apply the seed offsets internally. Keep appendix/c10/Q_dense.rds in place. Run Rscript appendix/summarize_tables.R 16 outputs/t16 and Rscript appendix/summarize_tables.R 17 outputs/t17. The standalone c09/run.R and c10/recompute_table.R commands use separate tuning configurations.

C.11 without breaks places the weak signal on the tenth integrated predictor (column 40). The optional coordinate argument before the output path must be 10. For the break design run Rscript SCRATCH/generate_inputs.R SCRATCH and then Rscript SCRATCH/worker.R SCRATCH A_BP break REP. Repeat for TX, DP and Fusion. Use Rscript appendix/c11/with_break/summarize.R SCRATCH outputs/break.csv.

For design S of C.12 choose sics, all or oracle. The ratio driver fits the paired alternatives without either information criterion. Both drivers use one correlated block of 60 stationary predictors and 12 integrated predictors. The active columns are 2, 7, 13, 19, 61 and 65. The optional design argument is paper. For design V use V as the arm and omit the fifth argument. Pool ratios with appendix/c12/ratio/summarize_fits.R.

For C.14 run Rscript appendix/c14/run_one.R appendix/c14 SCRATCH A REP for A, B and AB and summarize with python appendix/c14/summarize_runs.py SCRATCH.
