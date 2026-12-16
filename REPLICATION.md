# Result-to-code index

The section numbers below follow the third revision manuscript. **Run** means the entry point computes new results from its stated inputs. **Replay** means it re-scores saved outputs or redraws archived figure data. **Archived source** is available for inspection; a fresh run may need original inputs, external dependencies, or path changes.

| Paper result | Start here | What is available |
|---|---|---|
| §4, Table 1 | [Scheme A driver](main.R), [original producer](simulation/table1/) | Run the fixed example or select archived task IDs. See the separate RMSE definitions before comparing reported numbers. |
| §4, Tables 2–3 | [Table 2](simulation/table2/), [Table 3](simulation/table3/) | Archived comparison producers; external comparison dependencies are not redistributed. |
| §5, Tables 4–5 | [Empirical guide](empirical/README.md), [frozen scorer check](empirical/verify_frozen_tables45.py) | Replay all 144 RMAE cells and 33 one-sided p-values. Fresh refit coverage is reported separately in the empirical guide. |
| Appendix B | [Preprocessing](empirical/prepare_panel.py), [calendar check](empirical/verify_calendar.py) | Run with the September 2025 FRED-MD vintage; verify the historical predictor calendar and values. |
| Figures 1–6 | [Figure guide](figures/README.md) | Replay archived data for Figures 1, 2, 4 and 5. Figure 3 uses TikZ; Figure 6 uses the official vintage. |
| Appendix C.1–C.15 | [Subsection code directories](appendix/) | Find each archived experiment, runnable checker, or specification. |

## Known differences and limits

- **Table 1 RMSE:** the archived worker and the full-coefficient formula do not use the same convention. The runnable driver reports both separately. See the [metric implementation](R/scheme_A.R).
- **Tables 4–5:** the Table 4 date groups are forecast-origin years, not target years. For instance, the December 2023 origin has January and February 2024 targets at horizons 2 and 3. The table verifier checks numbers and row labels; it does not verify printed headings, captions, or prose. Appendix B uses a fixed retrospective vintage, not real-time data vintages.
- **C.8:** the paired-support replay covers the reported `T = 500` results, not the preliminary `T = 400` or `T = 600` runs. See the [C.8 verifier](appendix/c08/verify_table15.py).
- **C.10, Design 1:** raw RMSE 0.649578… rounds directly to 0.6; the printed 0.7 follows intermediate rounding to 0.650. The [verifier](appendix/c10/verify_reported_table.py) reports this one exception; the other 55 cells match.
- **C.12, Design S:** the [archived generator](appendix/c12/historical_design_s/new_engine.R) used two independent stationary blocks. Reordering columns does not reproduce the manuscript's joint covariance specification.
- Other historical runs may use a search cap of 10 or different grids or fallbacks. The [tuning notes](appendix/TUNING.md) record distinctions; do not replace them with current Algorithm 2 defaults when validating historical numbers. Large fit caches and some comparator dependencies are not included.

The pre-organization audit is pinned to [commit `3b7da8f`](https://github.com/zjqinmoonstar/SICS/tree/3b7da8f524bf9f6b5f3c4c1a7b2ee4283032d52d).
