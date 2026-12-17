"""Cross-check the numerical witnesses and interval bounds in this directory."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from leg_test import ALL, box, read
from separation import HBARC, SMALL, A, small_bound
from ward import MU, E, K, Q, R, Y, pion_bound, q4

HERE = Path(__file__).resolve().parent


def cross_legs():
    results = json.loads((HERE / "legs.json").read_text())
    # Solve each pairwise first-contact equation directly as a quadratic.
    for test in results["tests"]:
        cut = test["cut"]
        ix = test["index"]
        pairs = [(t, n - t) for n in test["labels"] for t in range(cut, n + 1 - cut)]
        h = 0
        for p, w in combinations(pairs, 2):
            if p[ix] != w[ix]:
                continue
            if box(p, 0)[0] < box(w, 0)[0]:
                p, w = w, p
            a, e = read(p, "Vi")
            b, f = read(p, "S")
            c, g = read(w, "Vi")
            d, j = read(w, "S")
            z = e * j - f * g
            u = a * j + e * d + c * f + b * g
            v = a * d - b * c
            root = 2 * v / (u + np.sqrt(u * u - 4 * z * v))
            h = max(h, root)
        assert abs(h - test["h"]) < 5e-10

    # Single common decay factor inside a ratio, not a positive mixture
    # for the deficit of that ratio. Coefficients deliberately rounded.
    pairs = [(t, n - t) for n in ALL for t in range(4, n - 3)]
    L = box(None, 0)[0]
    a, b, d = 1.89156981, 5.22277061, 0.34003364
    rows = []
    for p in pairs:
        v, ev = read(p, "Vi")
        s, es = read(p, "S")
        x = np.exp(-d * p[1])
        q = (L + a * x) / (1 + b * x)
        scale = (v - q * s) / (ev + q * es)
        assert abs(scale) < 1.496
        assert abs((v - scale * ev) / (s + scale * es) - q) < 1.0e-12
        rows.append([*p, q, scale])
    print(
        "Leg intersections and common-gap quotient verified. Max multiplier",
        max(abs(r[-1]) for r in rows),
    )
    (HERE / "quotient.json").write_text(
        json.dumps(
            {
                "limit": L,
                "a": a,
                "b": b,
                "d": d,
                "columns": ["t", "u", "quotient", "signed_bar_shift"],
                "rows": rows,
            },
            indent=2,
        )
        + "\n"
    )


def check_ward():
    data = json.loads((HERE / "ward.json").read_text())
    for w in data["examples"]:
        g, x, d, eta = (
            np.array(w["ground"]),
            np.array(w["suppression_at_midpoint"]),
            w["gap_GeV"] * A / HBARC,
            w["eta"],
        )
        f = g - x * np.exp(K * d)
        b = g - x * np.exp(-K * d)
        assert np.all(f > 0) and np.all(b > 0)
        for vec in (f, b):
            expected = w["H"] * q4(Q) - eta * d * (g[1] - vec[:, 1])
            np.testing.assert_allclose(
                MU * vec[:, 0] - Q * vec[:, 1] - R * vec[:, 2], expected, atol=1.0e-12
            )
        assert np.max(abs((np.sqrt(f * b) - Y) / E)) < 1
        for n in [32, 34]:
            ybar = g - x * np.exp(-d * (n - 26) / 2)
            np.testing.assert_allclose(
                ybar / (g - x) - 1, w["new_T"][str(n)]["relative_change"]
            )
        if eta == -1:
            assert w["H"] < pion_bound().min()
    print("Six joint witnesses, currents, Ward relations and both predictions checked.")


def verify_grid():
    for steps in [6, 8, 12]:
        for frac in [0, 0.25, 0.90, 1.0]:
            lo, hi = small_bound(steps, 1.0, frac)
            q = Y[:, 2] - E[:, 2]

            def cap(m, frac=frac, q=q, steps=steps):
                if frac == 1:
                    return SMALL / m - 1
                r = 1 + (m - q[1:]) / ((1 - frac) * (SMALL - m))
                return (SMALL / m - 1) * min(
                    1
                    - (1 - frac)
                    * np.exp(-steps * np.arccosh(r) / (2 * np.arange(1, 7)))
                )

            l, h = max(q), Y[0, 2] + E[0, 2]
            opt = minimize_scalar(
                lambda m: -cap(m),
                bounds=(l, h),
                method="bounded",
                options={"xatol": 1.0e-14},
            )
            trial = max(-opt.fun, cap(l), cap(h))
            assert lo - 1.0e-7 <= trial <= hi + 1.0e-10
    print("Independent scalar-maximum checks passed.")


if __name__ == "__main__":
    cross_legs()
    check_ward()
    verify_grid()
