"""A conditional upper bound for arbitrary same-sign cosh spectra, using Fig. 1."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from lattice import form_factors
from plateau import HBARC, A

ROOT = Path(__file__).resolve().parent
DATA = np.loadtxt(ROOT / "plateau.csv", delimiter=",", skiprows=1)
Y, ERR, RED = abs(DATA[6:, 7:10].T)
P = RED[0]


def upper(gap, window=6, width=1.0):
    """Every term suppresses |V_sp|, with gap >= gap (GeV)."""
    k = np.arange(window + 1)
    hi, lo = (Y + width * ERR)[: len(k)], (Y - width * ERR)[: len(k)]
    c = np.cosh(gap * A * k / HBARC)
    g, i, j = min(
        (hi[i] + (hi[i] - lo[j]) / (c[j] / c[i] - 1), int(i), int(j))
        for i, j in combinations(k, 2)
    )
    amp = (g - hi[i]) / c[i]
    pred = g - amp * c
    # The same single gap can saturate the bound only if every box is respected.
    feasible = bool(amp >= 0 and min(pred - lo) > -1e-10 and min(hi - pred) > -1e-10)
    return {
        "gap": gap,
        "relative_max": g / P - 1,
        "G": g,
        "amplitude": amp,
        "saturated": feasible,
        "active_pair": [i, j],
    }


def witness(ratio):
    # Hold G at the target. Minimize the largest error-bar residual over A for
    # each gap. This is an existence check, with no statistical interpretation.
    from scipy.optimize import minimize_scalar

    def run(gap):
        c = np.cosh(gap * A * np.arange(7) / HBARC)
        v = (ratio * P - Y) / c
        u = ERR / c
        t = np.max((v[:, None] - v[None, :]) / (u[:, None] + u[None, :]))
        amp = max(v - t * u)
        pred = ratio * P - amp * c
        assert abs(np.max(abs(pred - Y) / ERR) - t) < 1e-8 and amp > 0
        return t, amp, pred

    opt = minimize_scalar(lambda d: run(d)[0], bounds=(0.1, 2.0), method="bounded")
    t, amp, pred = run(opt.x)
    return {
        "target_ratio": ratio,
        "gap": opt.x,
        "max_residual_in_bars": t,
        "G": ratio * P,
        "amplitude": amp,
        "model": pred.tolist(),
        "midpoint_change_extra_04fm": amp
        * (1 - np.exp(-opt.x * 0.4 / (2 * HBARC)))
        / pred[0],
    }


def main():
    # Nominal masses and twist of Fig. 1, Tables 1 to 3. Only a scale benchmark.
    p = 2 * np.pi * np.sqrt(3) * 0.212 * HBARC / (48 * A)
    s = (np.hypot(1.933, p) - np.hypot(0.254, p)) ** 2 - 4 * p * p
    a, _, b, _ = form_factors(s)
    ratio = (b[0] - b[1]) / (a[0] - a[1])
    report = {
        "p_GeV": p,
        "s_GeV2": s,
        "ratio_benchmark": ratio,
        "witnesses": [witness(ratio), witness(1.1)],
        "examples": [upper(gap) for gap in [0.4, 0.55, 0.7, 0.85, 1.0, 1.2, 1.5]],
    }
    print(p, s, ratio)
    for w in report["witnesses"]:
        print(w)
    report["cuts"] = []
    for window, width in [(6, 1.0), (6, 2.0), (4, 1.0), (2, 1.0)]:
        fun = lambda d, window=window, width=width: (
            upper(d, window, width)["relative_max"] + 1 - ratio
        )
        threshold = brentq(fun, 0.05, 5)
        out = upper(threshold, window, width)
        report["cuts"].append(dict(window=window, width=width, **out))
        print(window, width, out)
    (ROOT / "spectrum.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
