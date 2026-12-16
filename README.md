# SICS replication code

Code and archived results for *Feature Screening for Structural Break Predictive Regression with Diverging Dimension*. Use the [result-to-code index](REPLICATION.md) to find the files behind a table, figure, or appendix section.

## Start here

### Run a Table 1 example

From the repository root, with R and the CRAN packages `jsonlite` and `digest` installed:

```sh
Rscript --vanilla main.R --config examples/table1_cell1.json --out outputs/table1_example
```

This fits **one** fixed Monte Carlo replication, not the whole table. Choose a new output directory for each run. See the [example configs](examples/) for driver inputs and the [replication index](REPLICATION.md) for the two RMSE conventions.

### Check reported results from archived outputs

```sh
python -m pip install -r empirical/requirements.txt
python empirical/verify_frozen_tables45.py
python appendix/c08/verify_table15.py
python appendix/c10/verify_reported_table.py
```

These commands re-score archived forecasts or simulation records; they do **not** refit the models. Use CPython 3.12 for the pinned empirical dependencies. The C.10 verifier reports a documented rounding exception. For figure redraws, see the [figure guide](figures/README.md).

## Repository map

| Location | What to look for |
|---|---|
| [`main.R`](main.R), [`R/`](R/), [`examples/`](examples/) | Runnable Scheme A driver, estimator, and example inputs |
| [`simulation/`](simulation/) | Main-text simulation producers for Tables 1–3 |
| [`appendix/`](appendix/) | Appendix C experiments indexed by manuscript subsection |
| [`empirical/`](empirical/README.md) | FRED-MD preprocessing, model sources, forecasts, and Tables 4–5 scoring |
| [`figures/`](figures/README.md) | Plotting code and archived figure inputs |
| [`tests/`](tests/) and [`verification/`](verification/) | Validation scripts and saved checks; some tests need original inputs |

Some historical producers require external comparator code, archived inputs, or changes to local paths. The repository is not a one-command rebuild of the paper. See [known differences and limits](REPLICATION.md#known-differences-and-limits) before using historical outputs to validate a manuscript specification.
