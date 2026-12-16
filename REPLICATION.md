# Manuscript replication index

| Manuscript item | Source / prerequisite |
|---|---|
| Table 1 | [Simulation driver](simulation/table1/run.R); [estimator and metric definitions](R/scheme_A.R). |
| Table 2 | [Simulation driver](simulation/table2/run.R) and [aggregation](simulation/table2/aggregate.R). Supply the published TX comparator package separately. |
| Table 3 | [Simulation driver](simulation/table3/run.R) and [aggregation](simulation/table3/aggregate.R). |
| Tables 4–5, Appendix B | [Empirical driver](empirical/run_tables45.py). Supply the official September 2025 FRED-MD vintage. |
| Figures 1–6 | [Figure sources](figures/); run commands below. |
| Appendix C.1 | [Formal driver](appendix/c01/formal/run.R) and [aggregation](appendix/c01/formal/summarize.R). |
| Appendix C.3, C.4 | [C.3](appendix/c03/) and [C.4](appendix/c04/). |
| Appendix C.5 | [Screening and final-fit summary](appendix/c05/from_table1_fits.R) reads freshly generated Table 1 fits. |
| Appendix C.6, C.7 | [C.6](appendix/c06/run_one.R) and [C.7 historical T=600](appendix/c07/historical_t600/run.R); T=500 requires the original run materials. |
| Appendix C.8 | [Original worker](appendix/c08/original/worker.R), [normalized worker](appendix/c08/normalized/worker.R), and [aggregation](appendix/c08/summarize_runs.py). Supply the original input envelopes separately; their hashes are checked before fitting. |
| Appendix C.9–C.12 | [C.9](appendix/c09/), [C.10](appendix/c10/), [C.11](appendix/c11/), and [C.12](appendix/c12/). C.9 contains the DGP and configuration, not a complete historical table driver. |
| Appendix C.13 | [Forecast driver](empirical/ours/eta075/run.R). |
| Appendix C.14 | [Input generator](appendix/c14/generate_inputs.R), [fit](appendix/c14/run_one.R), and [aggregation](appendix/c14/summarize_runs.py). |
| Appendix C.15 | [Empirical prediction-comparison scoring](empirical/score_forecasts.py) used for Table 5. |

The Table 1 output labels distinguish the historical analysis RMSE and the full-vector formula. Table 4's year groups refer to forecast origins, not target months. Do not assume all appendix workers share one tuning grid or one estimator; use the configuration for the reported run. Saved result files are omitted.

## Running locally

Run from the repository root. Use R 4.4.1 with `jsonlite`, `digest`, and the CRAN packages called by each driver. For the empirical analysis, use Python 3.12, install `empirical/requirements.txt`, and run `python empirical/run_tables45.py --help` for the raw-vintage, output and parallelism options.

```sh
Rscript --vanilla simulation/table1/run.R 1 outputs/table1_example 2
Rscript --vanilla appendix/c01/formal/run.R 160 1 outputs/c01
Rscript --vanilla appendix/c01/formal/summarize.R outputs/c01  # after all 8 × 200 fits
Rscript --vanilla figures/figure1/run.R outputs/figures/figure1
Rscript --vanilla figures/figure2/run.R outputs/figures/figure2
Rscript --vanilla figures/figure4/run.R outputs/figures/figure4
Rscript --vanilla figures/figure4/render_panels.R outputs/figures/figure4
Rscript --vanilla figures/figure5/render.R TABLE2_CSV outputs/figures/figure5
```

For Figure 3 use the inline TikZ source. Figure 6 takes the official FRED-MD vintage via `figures/figure6/plot_raw_cpi.py`. For C.8, run both workers in scratch directories, using the same original data envelopes, and pass their generated result directories to `python appendix/c08/summarize_runs.py ORIGINAL_RESULTS NORMALIZED_RESULTS`.

For C.6, run `Rscript appendix/c06/run_one.R appendix/c06 REP RHO` for the four correlation values and reps 1–200; aggregate the resulting JSON lines with `appendix/c06/summarize_runs.py`. For C.14, generate the inputs with `Rscript appendix/c14/generate_inputs.R SCRATCH`, then run `Rscript appendix/c14/run_one.R appendix/c14 SCRATCH DESIGN REP` for A, B and AB (200 replications each) and aggregate via `python appendix/c14/summarize_runs.py SCRATCH`.

C.11's with-break implementation requires Rcpp and RcppArmadillo with a working compiler, along with the Python numerical requirements. Start with `Rscript appendix/c11/with_break/configure.R SCRATCH 1 200`, then execute the generated setup instructions and summarize the result directory via `appendix/c11/with_break/summarize.R`.

For the historical C.7 T=600 results, run `Rscript appendix/c07/historical_t600/run.R OUTPUT_JSON REP` for reps 1–200 and summarize that directory with `Rscript appendix/c07/historical_t600/summarize.R RESULTS`. The historical experiment is separate from reruns for a changed design.

Normalized source copies intentionally omit comments. C.12's original production baseline worker verifies code byte hashes and requires the matching unmodified archive and input bank. Do not mix those original manifests with this checkout.

For C.12's ratio-only Design S comparison, run `Rscript --vanilla appendix/c12/ratio/run.R REP OUTPUT_DIRECTORY` for reps 1–200 and `Rscript --vanilla appendix/c12/ratio/summarize_fits.R OUTPUT_DIRECTORY` to aggregate. The standalone driver regenerates the design inputs.
