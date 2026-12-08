# Legacy scripts

Original scripts from the 2022 analysis. They are kept for provenance only;
use the code in `models/`, `utils/` and `scripts/` instead.

| File | What it is |
|---|---|
| `kinetic_model_original_target.m` | Grid-search fit of the target-triggered model (SI Eqs. 1–8), S-shaped data. The equations match `models/aac_kinetics.m`. This file was not in the first public version of the repository. |
| `kinetic_model_original_background.m` | Grid-search fit of the leakage model (SI Eqs. 9–15), S-shaped 0 nM data. The equations match `models/leakage_kinetics.m` with `variant = 'published'`. |

Known limitations of these scripts (fixed in the new code):

- Data are hard-coded; the grid loops start at `i = 1`, so the starting values
  `k1a`, `k2a` are never evaluated.
- The grid ranges were edited by hand for each curve, so a single file does not
  regenerate every row of Tables S1/S2.
- The fitted constants are not printed or saved.

The first public `kinetic_model.m` (commit `e181dac`) was a leakage-model
draft with a typo in SI Eq. 13 (`k1*x(5)*x(6)` instead of `k1*x(4)*x(5)`) and
was not used for any published value; it has been removed (see git history).
