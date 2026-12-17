"""Matched and near-matched D to pi hypercubic checks. No fit to the raw ETMC currents."""

import csv
import json
from math import hypot, pi, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
HBARC = 0.1973269804


def recoil(M, m, pd, pp):
    return (hypot(M, pd) - hypot(m, pp)) ** 2 - (pd - pp) ** 2


def rows():
    data = {}
    with (ROOT / "paired.csv").open() as file:
        for row in csv.DictReader(file):
            key = (row.pop("ensemble"), row.pop("form"))
            data.setdefault(key, []).append({k: float(v) for k, v in row.items()})
    assert [
        len(data[k])
        for k in [("A60.24", "plus"), ("A60.24", "zero"), ("D30.48", "zero")]
    ] == [23, 25, 4]
    return data


def pick(dataset, p, s):
    pts = sorted(
        (x for x in dataset if x["p_pi_MeV"] == p), key=lambda x: abs(x["s_GeV2"] - s)
    )
    assert abs(s - pts[0]["s_GeV2"]) < 0.006
    assert len(pts) == 1 or abs(s - pts[1]["s_GeV2"]) > 0.01
    return pts[0]


def observed(data):
    vector = data["A60.24", "plus"]
    scalar = data["A60.24", "zero"]
    M, m = 2.022, 0.386
    # Pion at rest and equal incoming and outgoing momenta. Recoil is
    # close but unequal. Condition on a slope bound when comparing these.
    lo = pick(vector, 0, recoil(M, m, 0.656, 0))
    hi = pick(vector, 151, recoil(M, m, 0.151, 0.151))
    ds = hi["s_GeV2"] - lo["s_GeV2"]
    pair = {"first": lo, "second": hi, "delta_s": ds}
    for col in ["before", "after"]:
        split = hi[col] - lo[col]
        bars = hi["err_" + col] + lo["err_" + col]
        pair[col] = {
            "split": split,
            "bar_sum": bars,
            "secant": split / ds,
            "least_max_shift_L2_h0": max(0.0, split - 2 * ds) / 2,
            "least_max_shift_L2_h1": max(0.0, split - bars - 2 * ds) / 2,
            "least_max_shift_L2_h1_padded": max(
                0.0, split - 0.0006 - bars - 0.0006 - 2 * (ds + 0.001)
            )
            / 2,
        }
    # Equal-and-opposite pairs. This effective, projected f_minus is derived
    # from two fitted form factors and need not equal the original Vsp/qsp.
    opp = {}
    for p, theta in [(151, 0.150), (353, 0.350), (656, 0.650)]:
        s0 = recoil(M, m, -p / 1000, p / 1000)
        plus = pick(vector, p, s0)
        zero = pick(scalar, p, s0)
        assert abs(plus["s_GeV2"] - zero["s_GeV2"]) < 0.0004
        s = (plus["s_GeV2"] + zero["s_GeV2"]) / 2
        aq = 4 * pi * theta / 24
        fminus = [(M**2 - m**2) / s * (zero[k] - plus[k]) for k in ("before", "after")]
        opp[str(p)] = {
            "s": s,
            "plus": plus,
            "zero": zero,
            "fminus": fminus,
            "relative_change": fminus[1] / fminus[0] - 1,
            "H1_equivalent": (fminus[0] - fminus[1]) / aq**2,
        }
    d30 = data["D30.48", "zero"]
    for row in d30:
        assert (
            abs(recoil(1.939, 0.308, 0, row["p_pi_MeV"] / 1000) - row["s_GeV2"]) < 0.008
        )
    return {
        "A60_nearby": pair,
        "A60_opposite": opp,
        "D30_scalar_fractional_changes": [r["after"] / r["before"] - 1 for r in d30],
    }


def orientation():
    # At fixed |q|, equal independent errors on the three current components.
    # Profile out f_minus. Compare all interior stationary points and faces.
    def information(A):
        return 0.75 * A * (3 - A) * (A - 1) ** 2

    extrema = [(11 + sqrt(73)) / 8, (11 - sqrt(73)) / 8, 1]
    amax = max(extrema, key=information)
    maxJ = max(information(amax), 27 / 16)
    x = np.array([27.0, 3.0, 3.0]) / 11
    np.testing.assert_allclose(sum(x**3) - sum(x**2) ** 2 / 3, information(x[0]))
    return {
        "optimum_largest_squared_component": amax,
        "optimum_momentum_ratio": sqrt(2 * amax / (3 - amax)),
        "max_info": maxJ,
        "info_311": information(x[0]),
        "efficiency_311": information(x[0]) / maxJ,
    }


def targets():
    # Use the parent project's measured plateau and common-mass benchmark.
    plateaux = json.loads((ROOT.parent / "plateau.json").read_text())
    spec = json.loads((ROOT.parent / "spectrum.json").read_text())
    V = plateaux["spatial"]["plateau"]
    Vt = plateaux["temporal"]["plateau"]
    a = 0.0619 / HBARC
    theta = 0.212
    aq = 4 * pi * theta / 48
    p = sqrt(3) * aq / (2 * a)
    M, m = 1.933, 0.254
    s = recoil(M, m, p, -p)
    np.testing.assert_allclose(s, spec["s_GeV2"])
    E, e = hypot(M, p), hypot(m, p)
    aq0, aP0 = a * (E - e), a * (E + e)
    twists = theta * sqrt(3 / 11) * np.array([3.0, 1.0, 1.0])
    np.testing.assert_allclose(twists @ twists, 3 * theta**2)
    Rdiag = V / aq
    checks = []
    for t in [0.1, spec["ratio_benchmark"] - 1]:
        h = t * V / aq**3
        temporal = h * aq0**3
        # Sign convention R_diag < 0. The putative subtraction increases |R|.
        fminus = -(1 + t) * Rdiag
        R = fminus + (4 * pi * twists / 48) ** 2 * h
        np.testing.assert_allclose((9 * R[1] - R[0]) / 8, fminus)
        np.testing.assert_allclose((R[0] - R[1]) / Rdiag, 24 * t / 11)
        np.testing.assert_allclose(fminus + aq**2 * h, -Rdiag)
        checks.append(
            {
                "target": t,
                "abs_H1": h,
                "abs_temporal_H1_over_V0": temporal / Vt,
                "temporal_fraction_left_for_10pct_V0": 0.1 * Vt / temporal,
                "split_over_abs_Rdiag": (R[0] - R[1]) / Rdiag,
                "R_large_over_Rdiag": -R[0] / Rdiag,
                "R_small_over_Rdiag": -R[1] / Rdiag,
            }
        )
    return {
        "s": s,
        "aq_diagonal": aq,
        "abs_Rdiag": Rdiag,
        "a_q0": aq0,
        "a_P0": aP0,
        "cancellation_H3_over_H1": -((aq0 / aP0) ** 2),
        "twist_D": twists.tolist(),
        "orientation": orientation(),
        "checks": checks,
    }


if __name__ == "__main__":
    report = {"observed": observed(rows()), "D20_test": targets()}
    text = json.dumps(report, indent=2, allow_nan=False) + "\n"
    (ROOT / "results.json").write_text(text)
    print(text)
