"""Bound the change at a second separation for arbitrary suppressive spectra."""

import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
A = 0.0619  # fm
HBARC = 0.1973269804
OBS = np.abs(np.loadtxt(ROOT / "plateau.csv", delimiter=",", skiprows=1)[6:, 7:10])
Y, E, RED = OBS.T
P = RED[0]
LARGE = json.loads((ROOT / "spectrum.json").read_text())["ratio_benchmark"] * P
SMALL = 1.10 * P


def small_bound(steps, bars, blind=0.0, drift_k=0.0, kmax=6, cells=65536):
    """Upper bracket the scalar maximization with monotone factors per cell."""
    assert 0 <= blind <= 1 and 0 <= drift_k < 1 and steps > 0
    lo = (Y - bars * E)[: kmax + 1].copy()
    lo[1:] /= 1 + drift_k
    low, high = max(lo), min(SMALL, Y[0] + bars * E[0])
    assert 0 < low < high
    grid = np.linspace(low, high, cells + 1)
    pref = SMALL / grid - 1
    # At fixed m divide the unseen decrement A into blind and one-leg parts.
    # The saturation at m=SMALL is removable because the prefactor vanishes.
    growth = np.ones_like(grid)
    if blind < 1:
        den = np.maximum((1 - blind) * (SMALL - grid), 1e-50)
        for k in range(1, kmax + 1):
            z = 1 + (grid - lo[k]) / den
            lift = 1 - (1 - blind) * np.exp(-(steps / (2 * k)) * np.arccosh(z))
            growth = np.minimum(growth, lift)
    assert np.min(np.diff(growth)) >= -1.0e-12
    lower = max(pref * growth)
    upper = max(pref[:-1] * growth[1:])
    return lower, upper


def bounds(steps, bars=1.0, gap=0.4, blind=0.0, drift_k=0.0, drift_T=0.0, kmax=6):
    lower, upper = small_bound(steps, bars, blind, drift_k, kmax)
    small = (1 + drift_T) * (1 + upper) - 1
    pref = LARGE / (Y[0] + bars * E[0]) - 1
    tau = steps * A / (2 * HBARC)
    large = (1 - drift_T) * (1 + pref * (1 - np.exp(-gap * tau))) - 1
    req = ((1 + small) / (1 - drift_T) - 1) / pref
    crit = -np.log1p(-req) / tau if req < 1 else None
    return {
        "T_over_a": 26 + steps,
        "delta_fm": steps * A,
        "bars": bars,
        "kmax": kmax,
        "max_double_fraction": blind,
        "denom_k": drift_k,
        "denom_T": drift_T,
        "gap_floor_GeV": gap,
        "small_upper": small,
        "large_lower": large,
        "gap_between": large - small,
        "critical_floor_GeV": crit,
        "numerical_bracket": (upper - lower) * (1 + drift_T),
    }


def simulate():
    """Check the Jensen bound on spectra with both leg assignments and cross terms."""
    rng = np.random.default_rng(6577)
    accepted = 0
    # Random spectra centered on the small-bias example. Build exact forward,
    # reflected and midpoint amplitudes using both one- and two-leg terms.
    for _ in range(4000):
        g = SMALL * rng.uniform(0.995, 1)
        m = rng.uniform(0.0408, 0.0421)
        w = rng.dirichlet(np.ones(6)) * (g - m)
        left = rng.uniform(0.78, 1.26, 6)
        right = rng.uniform(0.78, 1.26, 6)
        left[2:5] = 0
        right[:2] = 0
        diff = (left - right) * A / HBARC
        t = np.exp(np.outer(np.arange(7), diff))
        f, r = g - t @ w, g - (1 / t) @ w
        if min(min(f), min(r)) <= 0:
            continue
        y = np.sqrt(f * r)
        if np.max(abs(y - Y) / E) > 1 or w[-1] > 0.25 * (g - m):
            continue
        accepted += 1
        if accepted == 1:
            limit = bounds(8, blind=0.25)["small_upper"]
        plus = g - np.exp(-4 * A * (left + right) / HBARC) @ w
        assert plus / y[0] - 1 < limit + 1e-10
    assert accepted > 50
    return accepted


def main():
    rows = []
    for step in [4, 6, 8, 10, 12, 16]:
        for opts in [
            {},
            {"bars": 2.0},
            {"blind": 0.25},
            {"blind": 1.0},
            {"kmax": 2},
            {"drift_k": 0.01, "drift_T": 0.01},
            {"blind": 0.25, "drift_k": 0.01, "drift_T": 0.01},
            {"bars": 2.0, "blind": 0.25, "drift_k": 0.01, "drift_T": 0.01},
        ]:
            rows.append(bounds(step, **opts))
    assert max(row["numerical_bracket"] for row in rows) < 1e-5
    with (HERE / "separation.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for row in rows:
        if row["T_over_a"] in (32, 34):
            print(
                " ".join(f"{n:.5g}" if n is not None else "None" for n in row.values())
            )
    print("Simulated spectra checked", simulate())


if __name__ == "__main__":
    main()
