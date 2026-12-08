# A-CHA: kinetic model of the autocatalytic assembly circuit (AAC)

Code and data for the kinetic modelling in

> R. Li, Y. Zhu, X. Gong, Y. Zhang, C. Hong, Y. Wan, X. Liu, F. Wang.
> *Self-Stacking Autocatalytic Molecular Circuit with Minimal Catalytic DNA Assembly.*
> **J. Am. Chem. Soc.** 2023, 145, 2999–3007. https://doi.org/10.1021/jacs.2c11504

> **Note:** This project is now remade and verified by AI to let it become a
> common method in CHA dynamics.

![A-CHA scheme](A-CHA.png)

The repository reproduces every rate constant and goodness of fit in
**Tables S1 and S2** and every simulated curve in **Figures 1B and 1D** of
the paper (see [Verification](#verification)).

## Quick start

MATLAB (R2016b or later) or GNU Octave (6 or later):

```matlab
setup_paths                       % add models/, utils/, scripts/ to the path
results = reproduce_published();  % prints Tables S1/S2, checks them, writes results/*.png
```

Python cross-check (needs `numpy` and `scipy`, no MATLAB required):

```bash
python python/reproduce_published.py
```

Refit one curve with the grid-search procedure used in the paper:

```matlab
fit = fit_kinetics('S', 1, 'alpha', 3.2, ...
                   'k1', (30:1:42)*1e-4, 'k2', (5:1:13)*1e-6);
% S, 1 nM (aac): k1 = 3.600e-03, k2 = 9.000e-06, k1/k2 = 400, alpha = 3.2, R^2 = 0.9980
```

## Repository layout

```
A-CHA/
├── README.md
├── setup_paths.m                    add folders to the MATLAB/Octave path
├── models/
│   ├── aac_kinetics.m               target-triggered model, SI Eqs. 1–8
│   └── leakage_kinetics.m           signal-leakage model, SI Eqs. 9–15
├── utils/
│   ├── published_parameters.m       constants of Tables S1/S2
│   ├── load_kinetics_data.m         read data/*.csv
│   ├── simulate_fluorescence.m      F(t) = alpha·[H1·H2·H3](t)
│   └── r_squared.m                  goodness of fit ("R" in Tables S1/S2)
├── scripts/
│   ├── reproduce_published.m        regenerate and check Tables S1/S2, Figures 1B/1D
│   └── fit_kinetics.m               grid-search fit of one curve
├── python/
│   └── reproduce_published.py       independent cross-check
├── data/
│   ├── nonS_experimental.csv        p-AAC (H1 + H2 + H3), Figure 1B, points
│   ├── nonS_simulated_published.csv p-AAC, Figure 1B, published lines
│   ├── S_experimental.csv           AAC (H1 + H2 + H3+), Figure 1D, points
│   ├── S_simulated_published.csv    AAC, Figure 1D, published lines
│   ├── published_parameters.csv     Tables S1/S2 with notes
│   └── nupack_partition_functions.txt  NUPACK partition functions (SI Assumption 1)
├── results/                         figures written by reproduce_published
├── legacy/                          original 2022 scripts (provenance only)
└── Data simulation.xlsx             original workbook (same data as data/*.csv)
```

Data columns: `time_min` (0–180 min, every 10 min) and the fluorescence change
F − F0 (a.u.) for T0 = 25, 10, 5, 1, 0.5 and 0 nM.

## Models

Units: concentrations in nM, time in min, rate constants in nM⁻¹ min⁻¹.
Initial conditions (SI Assumption 4): [H1]₀ = 200 nM, [H2]₀ = [H3]₀ = 300 nM, [T]₀ = T0.
Output (SI Eqs. 8 and 15, integrated with F(0) = 0): **F(t) = α·[H1·H2·H3](t)**.

### Target-triggered model, `models/aac_kinetics.m` (SI Eqs. 1–8)

Used for all T0 > 0 rows. `ka` is the rate constant for steps catalysed by the
intact trigger T; `kb` is the rate constant for steps catalysed by the
reconstituted trigger Tr carried by H1·H2·H3 (SI Assumption 2).

| State | Species | SI equation |
|---|---|---|
| `x(1)` | T·H1 (≡ H1·(H1·H2·H3), Assumption 3) | Eq. 5 |
| `x(2)` | T·H1·H2 | Eq. 6 |
| `x(3)` | H1·H2·H3 (fluorescent product) | Eq. 7 |
| `x(4)` | T | Eq. 4 |
| `x(5)` | H1 | Eq. 1 |
| `x(6)` | H2 | Eq. 2 |
| `x(7)` | H3 / H3+ | Eq. 3 |

### Leakage model, `models/leakage_kinetics.m` (SI Eqs. 9–15)

Used for the T0 = 0 rows. `kc` covers spontaneous hybridisation and `kd` covers steps
catalysed by spontaneously formed H1·H2·H3.

| State | Species | SI equation |
|---|---|---|
| `x(1)` | H1·(H1·H2·H3) | Eq. 12 |
| `x(2)` | H1·H2 | Eq. 13 |
| `x(3)` | H1·H2·H3 | Eq. 14 (see note 1) |
| `x(4)` | H1 | Eq. 9 |
| `x(5)` | H2 | Eq. 10 |
| `x(6)` | H3 / H3+ | Eq. 11 |

## Published parameters

| System | Table | T0 (nM) | k1 (ka / kc) | k2 (kb / kd) | α used | R² |
|---|---|---|---|---|---|---|
| p-AAC (non-S) | S1 | 25 | 5.30e-3 | 2.00e-9 ᵃ | 2.5 | 0.991 |
| | | 10 | 3.90e-3 | 2.00e-9 ᵃ | 2.4 | 0.981 |
| | | 5 | 3.60e-3 | 2.00e-9 ᵃ | 1.8 | 0.993 |
| | | 1 | 6.40e-3 | 2.00e-9 ᵃ | 2.5 | 0.997 |
| | | 0.5 | 7.90e-3 | 1.20e-8 | 2.5 | 0.999 |
| | | 0 | 3.80e-5 | 4.20e-5 | 1.94 ᵇ | 0.985 |
| AAC (S) | S2 | 25 | 2.80e-3 | 2.90e-5 | 3.1 ᶜ | 0.994 |
| | | 10 | 2.90e-3 | 2.00e-6 | 3.0 | 0.996 |
| | | 5 | 1.60e-3 | 3.30e-5 | 3.2 ᶜ | 0.999 |
| | | 1 | 3.60e-3 | 9.00e-6 | 3.2 | 0.998 |
| | | 0.5 | 4.70e-3 | 5.00e-6 | 3.2 | 1.000 |
| | | 0 | 2.09e-5 | 2.50e-5 | 5.0 | 0.984 |

ᵃ ᵇ ᶜ see notes 2–3 below. The same values are in `data/published_parameters.csv`.

## Verification

`reproduce_published()` simulates every row, computes R² against the experimental
data and compares the simulated curve with the published curve. All 12 rows
match the printed R² (to within 5e-4) and the published curves (largest difference
0.011 a.u. on a 0–600 a.u. scale). The Python script gives the same result.

![Figure 1D reproduced](results/Figure1D_S.png)

## Notes on consistency with the published text

The code reproduces the published **numbers**. In four places the printed text of
the SI differs from what was used to produce those numbers:

1. **SI Eq. 14 (leakage).** As printed, d[H1·H2·H3]/dt contains the term
   +k_d[H1·H2][H3]. The published 0 nM fits were computed **without** this term.
   `leakage_kinetics(..., 'published')` (the default) reproduces the paper. Option
   `'si_eq14'` implements the printed equation, which does not reproduce the
   published 0 nM values. The term only affects the small leakage curves; it plays
   no part in any T0 > 0 result.
2. **α in Table S2.** The Figure 1D curves for 25 nM and 5 nM were generated with
   α = 3.1 and 3.2, but Table S2 prints 3.2 and 3.0. The printed average (3.1) is
   unchanged. For the p-AAC 0 nM row the value used was 1.94, printed rounded as 1.9.
3. **kb lower bound in Table S1.** For 25, 10, 5 and 1 nM, kb = 2.0e-9 is the
   lowest value of the original search grid. kb is therefore only an upper bound and
   ka/kb a lower bound. This strengthens the statement in the main text that
   ka/kb > 10⁵ for the p-AAC system.
4. **Leakage ratio column.** For the 0 nM rows, the column printed as kc/kd
   (1.11 in Table S1, 1.19 in Table S2) is kd/kc. kc/kd is 0.905 and 0.836.

In addition, the 0 nM AAC constants (kc = 2.09e-5, kd = 2.50e-5) were the starting
values of the original grid. A finer grid (`fit_kinetics('S', 0, ...)`) reaches
R² ≈ 0.990 at kc ≈ 2.1e-5 and kd ≈ 2.3e-5. This does not change the conclusion
that kc ≈ kd and leakage is low.

## Changes from the first public version

- **Added** the target-triggered model (SI Eqs. 1–8), which was missing.
- **Removed** the draft `kinetic_model.m`. It was a leakage model with a typo in
  Eq. 13 (`k1*x(5)*x(6)` instead of `k1*x(4)*x(5)`) and was not used for any
  published value.
- **Moved** the original scripts to `legacy/`.
- Data are now in CSV files with an explicit time column. The models are shared
  function files, and constants come from one source (`published_parameters.m`).
- Fitting is now a function (`fit_kinetics`) that evaluates every grid point,
  reports the result and warns when the optimum lies on the edge of the grid.
- Added automatic checks against Tables S1/S2 and Figures 1B/1D, and an independent
  Python check.
- Documented the four points above.

## Citation

If you use this code, please cite the JACS article above.

If you have any other questions, please contact zyx_whu@whu.edu.cn or
yzhueh2024@gmail.com.

## License

This project is released under the [MIT License](LICENSE).
