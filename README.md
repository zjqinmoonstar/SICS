# SICS replication code

Start with the Table 1 example; see the [replication index](REPLICATION.md) for every table, figure, and Appendix C experiment. The repository separates the runnable example from frozen producer code that still needs archived inputs or local path adjustments.

```sh
Rscript --vanilla -e 'install.packages(c("jsonlite","digest"), repos="https://cloud.r-project.org")'
Rscript --vanilla main.R --config examples/table1_cell1.json --out outputs/table1_example
```

The example runs **one** Monte Carlo replication, not the full table. See the [Scheme A guide](docs/scheme-a.md) for full task indexing and the two RMSE conventions.

| Directory | Contents |
|---|---|
| `R/` and `examples/` | Reusable Scheme A estimator and example configuration |
| `simulation/` | Main simulation producers and design configurations |
| `appendix/` | Additional simulation code, by current subsection |
| `empirical/` | FRED-MD processing, forecast producers, and Tables 4–5 scoring |
| `figures/` | Figure-generation sources |

This is a **code snapshot**, not a self-contained rerun of every published result. Large inputs, historical outputs, and host launch infrastructure are not bundled. See the index for what can run directly, which inputs are required, and known manuscript/source differences.
