# Archived figure inputs and redraws

Run these commands from the repository root. Use R 4.4.1 with `jsonlite`, `dplyr`, and `ggplot2` installed, plus the Python empirical requirements for Figure 6.

```sh
mkdir -p outputs/figures
Rscript --vanilla figures/figure1/render_frozen_scores.R figures/figure1/figure1_scores.csv outputs/figures/figure1.png
Rscript --vanilla figures/figure2/redraw_figure2.R figures/figure2/FIG2_RESULTS_original.json outputs/figures/figure2.png
Rscript --vanilla figures/figure5/render_from_validated_data.R figures/figure5/current_figure5_data.csv outputs/figures
```

For Figure 4, copy `figures/figure4/breaks.csv` and `figures/figure4/selected.csv` to `outputs/figures`, then run `Rscript --vanilla figures/figure4/render_panels.R outputs/figures`. Figure 3 uses the supplied inline TikZ, not a simulation. Figure 6 needs the official September 2025 FRED-MD vintage as described in the empirical guide.

The input manifest records the archive input hashes and the matching manuscript asset hashes checked during packaging. The Figure 5 CSV agrees with all 60 current Table 2 PCE cells and, given 200 attempts per design, with all 60 displayed Monte Carlo standard errors. Redraws use the archived plotted data; rendering devices, R versions and fonts can change the appearance or PNG hashes. Figure 1's combined redraw is not claimed pixel-identical. Its archived generator inputs can be inspected in the original legacy source and `rerun_paired.R`; run the latter in a separate output directory with a copy of the legacy source if regenerating the Monte Carlo scores.
