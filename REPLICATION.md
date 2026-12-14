# Replication index

**Run directly** means the included entry point can be run with the stated dependencies and inputs. **Archived source** means the numerical producer is provided for inspection and reuse; original paths, fitted inputs, parameter receipts, or external comparison code may still be needed. A successful smoke test is not a full Monte Carlo rerun.

| Result | Code / status |
|---|---|
| Table 1 | [Scheme A quick start](README.md); [archived producer](simulation/table1/). See the [RMSE note](docs/scheme-a.md). |
| Tables 2–3 | [TX comparison](simulation/table2/) and [MS comparison](simulation/table3/), archived sources; external comparison dependencies are not redistributed. |
| Tables 4–5; Appendix B; C.13 (empirical) and C.15 | [Empirical guide](empirical/README.md). Public input can be downloaded separately. Bundled forecasts and a verifier reproduce the exact Tables 4–5 scores (not end-to-end model fitting). |
| Figures 1–6 | [Figure scripts](figures/). Figure 6 takes the official vintage directly. Frozen plotting inputs are bundled for Figures 1, 2, 4 and 5; Figure 3 is TikZ. |
| C.1 | [Original, generalized-inverse, and ridge screening](appendix/c01/). |
| C.2 | QR implementation is documented in the manuscript; reuse the SICS screening code for single-pass timing. Historical timings are machine-specific. |
| C.3–C.4 | [Pooled and block screening](appendix/c03/); [correlated predictors and inactive substitutes](appendix/c04/). |
| C.5–C.6 | [Additional Table 1 metrics](appendix/c05/); [innovation endogeneity](appendix/c06/). Runtime and peak memory require measurement. |
| C.7–C.8 | [Local break-date refinement](appendix/c07/); [response-scale and variance-normalized variants](appendix/c08/). For C.8, the bundled paired supports reproduce all 18 displayed cells. |
| C.9–C.10 | [Volatility/misspecification](appendix/c09/); [expanded designs](appendix/c10/). Archived a1 grids are 1:10 and seq(0.5,10,0.5), respectively. C.10 includes exact historical configurations and saved metrics for all 14 displayed columns, with the Design 1 rounding exception documented. |
| C.11–C.12 | [Competitor comparisons](appendix/c11/); [ablation and oracle runs](appendix/c12/). External comparison dependencies are not bundled. |
| C.13 (simulation) | [Tuning notes](appendix/TUNING.md); this subsection is a specification, not a separate simulation. |
| C.14 | [Intercept/slope mechanism designs](appendix/c14/). |

Historical sources may use a fixed search cap of 10 instead of the current Algorithm 2 cap. The archived [C.12 Design S](appendix/c12/README.md) uses two independent stationary blocks, not one jointly correlated block as described in the manuscript. The historical leave-one-out screening, path truncation, and estimator settings are not silently replaced with the current specification.
