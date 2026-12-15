# Appendix C: code by subsection

| Section | Experiment | Code or check |
|---|---|---|
| C.1 | Regularized screening near or above the sample size | [Historical implementations](c01/) |
| C.2 | Numerical implementation and cost of SICS | [Reusable SICS code](../R/scheme_A.R); the section is a specification, and historical timing is machine-specific |
| C.3 | Cancellation, short-lived signals, and block screening | [Historical producers](c03/) |
| C.4 | Correlated predictors and inactive substitutes | [Historical producers](c04/) |
| C.5 | Additional evaluation criteria for Table 1 | [Metric extraction](c05/extract_current.py); timing and peak memory require measurement |
| C.6 | Innovation endogeneity | [Historical producers](c06/) |
| C.7 | Local refinement and break-date error | [Historical producers](c07/) |
| C.8 | Response-scale sensitivity and variance normalization | [Guide and Table 15 replay](c08/README.md) |
| C.9 | Volatility changes and misspecification | [Historical DGP and configuration](c09/) |
| C.10 | Expanded simulation designs | [Guide, archived table replay, and single-replication runner](c10/README.md) |
| C.11 | Competitor comparisons with mixed predictors | [No-break](c11/no_break/) and [with-break](c11/with_break/) sources |
| C.12 | Stage ablations and oracle variants | [Source and Design S provenance](c12/README.md) |
| C.13 | Reproducible tuning procedure | [Simulation tuning notes](TUNING.md) and [application-specific tuning](../empirical/README.md); not a standalone simulation |
| C.14 | Intercept and slope mechanism | [Intercept only](c14/intercept_only/) and [slope change](c14/slope_change/) sources |
| C.15 | One-sided predictive-accuracy tests | [Empirical scoring and replay](../empirical/README.md) |

For the rest of the paper, see the [result-to-code index](../REPLICATION.md). Archived producers retain their original settings; see the [tuning notes](TUNING.md) before reusing them.
