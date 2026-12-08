"""Independent Python cross-check of Tables S1/S2 (no MATLAB needed).

Usage:  python python/reproduce_published.py
Requires numpy and scipy. Mirrors models/*.m and utils/published_parameters.m.
"""
from pathlib import Path
import csv
import sys

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
T0_COLS = [25, 10, 5, 1, 0.5, 0]
H0 = [200.0, 300.0, 300.0]

# system, T0, model, k1, k2, alpha (used), R_table
PUBLISHED = [
    ("nonS", 25, "aac", 5.30e-3, 2.00e-9, 2.5, 0.991198024671832),
    ("nonS", 10, "aac", 3.90e-3, 2.00e-9, 2.4, 0.980863834615716),
    ("nonS", 5, "aac", 3.60e-3, 2.00e-9, 1.8, 0.993197634618628),
    ("nonS", 1, "aac", 6.40e-3, 2.00e-9, 2.5, 0.997038548483455),
    ("nonS", 0.5, "aac", 7.90e-3, 1.20e-8, 2.5, 0.99932562629031),
    ("nonS", 0, "leakage", 3.80e-5, 4.20e-5, 1.94, 0.985471354948508),
    ("S", 25, "aac", 2.80e-3, 2.90e-5, 3.1, 0.994413428230795),
    ("S", 10, "aac", 2.90e-3, 2.00e-6, 3.0, 0.996316037935545),
    ("S", 5, "aac", 1.60e-3, 3.30e-5, 3.2, 0.999209847221893),
    ("S", 1, "aac", 3.60e-3, 9.00e-6, 3.2, 0.997996627828823),
    ("S", 0.5, "aac", 4.70e-3, 5.00e-6, 3.2, 0.999712129809049),
    ("S", 0, "leakage", 2.09e-5, 2.50e-5, 5.0, 0.983619659248895),
]


def aac(_t, x, ka, kb):
    """SI Eqs. 1-7 (same species order as models/aac_kinetics.m)."""
    t_h1, t_h12, h123, trig, h1, h2, h3 = x
    return [
        ka * trig * h1 - ka * t_h1 * h2 + kb * h123 * h1 - kb * t_h1 * h2,
        ka * t_h1 * h2 - ka * t_h12 * h3 + kb * t_h1 * h2 - kb * t_h12 * h3,
        ka * t_h12 * h3 - kb * h123 * h1 + kb * t_h12 * h3,
        -ka * trig * h1 + ka * t_h12 * h3,
        -ka * trig * h1 - kb * h123 * h1,
        -(ka + kb) * t_h1 * h2,
        -(ka + kb) * t_h12 * h3,
    ]


def leakage(_t, x, kc, kd, si_eq14=False):
    """SI Eqs. 9-14, 'published' variant unless si_eq14=True."""
    h1_h123, h12, h123, h1, h2, h3 = x
    d_h123 = kc * h12 * h3 - kd * h123 * h1 + (kd * h12 * h3 if si_eq14 else 0.0)
    return [
        kd * h123 * h1 - kd * h1_h123 * h2,
        kc * h1 * h2 - kc * h12 * h3 + kd * h1_h123 * h2 - kd * h12 * h3,
        d_h123,
        -kc * h1 * h2 - kd * h123 * h1,
        -kc * h1 * h2 - kd * h1_h123 * h2,
        -(kc + kd) * h12 * h3,
    ]


def simulate(model, t0, k1, k2, alpha, t):
    if model == "aac":
        rhs, x0 = aac, [0, 0, 0, t0, *H0]
    else:
        rhs, x0 = leakage, [0, 0, 0, *H0]
    sol = solve_ivp(rhs, (t[0], t[-1]), x0, t_eval=t, args=(k1, k2),
                    method="LSODA", rtol=1e-9, atol=1e-12)
    return alpha * sol.y[2]


def load(system, kind):
    with open(ROOT / "data" / f"{system}_{kind}.csv", newline="") as fh:
        rows = list(csv.reader(fh))[1:]
    m = np.array(rows, dtype=float)
    return m[:, 0], m[:, 1:]


def r_squared(model, data):
    return 1 - np.sum((model - data) ** 2) / np.sum((data - data.mean()) ** 2)


def main():
    ok_all = True
    print(f"{'sys':5}{'T0':>6} {'model':8}{'R2_table':>10}{'R2_calc':>10}{'max dF':>9}")
    for system, t0, model, k1, k2, alpha, r_tab in PUBLISHED:
        t, f_exp = load(system, "experimental")
        _, f_sim = load(system, "simulated_published")
        c = T0_COLS.index(t0)
        f = simulate(model, t0, k1, k2, alpha, t)
        r2 = r_squared(f, f_exp[:, c])
        df = np.max(np.abs(f - f_sim[:, c]))
        ok = abs(r2 - r_tab) < 5e-4 and df < 0.05
        ok_all &= ok
        print(f"{system:5}{t0:>6} {model:8}{r_tab:10.4f}{r2:10.4f}{df:9.3f}  {'OK' if ok else 'MISMATCH'}")
    print("All published rows reproduced." if ok_all else "MISMATCH found.")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
