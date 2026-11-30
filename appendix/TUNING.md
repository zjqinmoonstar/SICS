# Tuning and historical replay

Do not substitute the current Algorithm 2 for a frozen experiment when reproducing a table. Record the historical DGP, screening dimension and scoring rule, validation folds, parameter grids, search cap, segment admissibility, threshold fallback, IC stages, and metric denominators together.

- C.1, C.3, C.4 use fixed screening dimensions of 24, 16, and 18, respectively; no downstream tuning.
- C.7 refines dates after fitting and then repeats IC2 and OLS.
- C.8 (normalized arm) scales the RCRS stabilizer by response variance and IC2 by regime-appropriate training response variance; neither the grids nor IC1 are changed between arms.
- Several historical scripts use cap 10, exact decimal exclusion radii, and retain all candidates when no ratio qualifies. This is not the current default in the main-text algorithm. C.9 and C.10 use experiment-specific a1 grids.
- C.12's no-SICS experiment uses the relaxed 2h > d+1 rule in both arms. In the ratio-only comparison both IC stages are disabled.
- Empirical settings are documented separately in the [empirical guide](../empirical/README.md).
