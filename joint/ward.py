"""ETMC D20.48. Joint three-current examples and a necessary pion-side condition."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

from separation import HBARC, LARGE, SMALL, A

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RAW = abs(
    np.loadtxt(ROOT / "plateau.csv", delimiter=",", skiprows=1)[6:, 1:].reshape(7, 3, 3)
)
Y, E, PL = RAW[:, :, 0], RAW[:, :, 1], RAW[0, :, 2]
K = np.arange(7)[:, None]
MU = 0.17 - 0.002
QI = 2 * 2 * np.pi * 0.212 / 48
R = 3 * QI
Q = np.diff(np.hypot(np.array([0.254, 1.933]) * A / HBARC, np.sqrt(3) * QI / 2))[0]


def q4(q):
    return q**4 + 3 * QI**4


def pion_bound(q=Q, bars=1.0, drift=0.0):
    """Necessary upper bound on the ground Ward residual, without gap assumptions.

    Observed magnitudes can differ from the geometric means by factors in
    [1-drift,1+drift]. Increase all upper and decrease all lower limits.
    """
    lo = (Y - bars * E) / (1 + drift)
    hi = (Y + bars * E) / (1 - drift)
    assert np.min(lo) > 0 and np.min(hi[0] - lo) > -1e-12
    dmax = np.sqrt(np.maximum(0, hi[0] ** 2 - lo**2))
    dmax[0] = 0.0
    x = MU * hi[:, 0]
    z = q * lo[:, 1] + R * lo[:, 2]
    d = q * dmax[:, 1] + R * dmax[:, 2]
    cap = np.maximum(x - z, np.hypot(x, d) - np.hypot(z, d))
    return cap / q4(q)


def unpack(x, g_sp, H, eta=1, q=Q):
    """Amplitudes at the current separation. eta=+1 for a D excitation."""
    gap, mt, mu, at = x
    d = gap * A / HBARC
    au = g_sp - mu
    a_s = ((q + eta * d) * at + R * au) / MU
    gt = mt + at
    gs = (q * gt + R * g_sp + H * q4(q)) / MU
    return np.array([gs, gt, g_sp]), np.array([a_s, at, au]), d


def ratios(g, amp, d):
    # One-sided forward contamination, reflected for the reverse correlator.
    left = g - amp * np.exp(d * K)
    right = g - amp * np.exp(-d * K)
    return left, right


def witness(g_sp, H, eta=1, q=Q):
    def residual(x):
        f, b = ratios(*unpack(x, g_sp, H, eta, q))
        v = f * b
        # Smooth continuation away from the positive search region.
        eps = (0.05 * Y) ** 2
        y = np.sqrt(np.maximum(eps, v)) + np.minimum(v - eps, 0) / (2 * np.sqrt(eps))
        return ((y - Y) / E).ravel()

    fits = []
    for gap in [0.6, 0.85, 1.1] if g_sp == SMALL else [0.30, 0.40, 0.52]:
        amp = min(0.2, 0.011 / gap**2)
        start = [gap, 0.68, 0.0415, amp]
        opt = least_squares(
            residual,
            start,
            bounds=([0.10, 0.55, 0.035, 0], [1.50, 0.80, 0.045, 0.6]),
            x_scale="jac",
            ftol=1e-13,
            xtol=1e-13,
            gtol=1e-12,
            max_nfev=500,
        )
        g, amp, d = unpack(opt.x, g_sp, H, eta, q)
        f, b = ratios(g, amp, d)
        if opt.success and min(amp) > 0 and min(f.ravel()) > 0 and min(b.ravel()) > 0:
            fits.append(opt)
    opt = min(fits, key=lambda x: x.cost)
    g, amp, d = unpack(opt.x, g_sp, H, eta, q)
    f, b = ratios(g, amp, d)
    y = np.sqrt(f * b)
    assert np.allclose(y, np.sqrt((g - amp) ** 2 - 2 * g * amp * (np.cosh(d * K) - 1)))
    assert abs(MU * g[0] - q * g[1] - R * g[2] - H * q4(q)) < 1e-13
    assert abs(MU * amp[0] - (q + eta * d) * amp[1] - R * amp[2]) < 1e-13
    changes = {}
    for step in [6, 8]:
        m = g - amp * np.exp(-d * step / 2)
        change = m / y[0]
        changes[str(26 + step)] = {
            "relative_change": (change - 1).tolist(),
            "spatial_over_scalar_change": change[2] / change[0] - 1,
            "spatial_over_time_change": change[2] / change[1] - 1,
        }
    return {
        "H": H,
        "eta": eta,
        "q": q,
        "gap_GeV": opt.x[0],
        "ground": g.tolist(),
        "ground_over_plateau": (g / PL).tolist(),
        "suppression_at_midpoint": amp.tolist(),
        "predicted": y.tolist(),
        "max_residual_bars": np.max(abs((y - Y) / E)),
        "residual_sum_squares": 2 * opt.cost,
        "new_T": changes,
    }


def main():
    caps = [
        {
            "bars": bars,
            "drift": drift,
            "q": q,
            "upper": pion_bound(q, bars, drift).tolist(),
        }
        for bars, drift, q in [
            (1, 0, Q),
            (2, 0, Q),
            (1, 0.005, Q),
            (1, 0.01, Q),
            (1, 0, Q - 0.01),
            (1, 0, Q + 0.01),
        ]
    ]
    for row in caps:
        print(row["bars"], row["drift"], round(row["q"], 5), np.round(row["upper"], 4))
    H = -0.15
    bar_cross = brentq(lambda n: pion_bound(bars=n).min() - H, 0.1, 2.5)
    q_cross = brentq(lambda q: pion_bound(q).min() - H, 0.46, 0.55)
    drift_cross = brentq(lambda eps: pion_bound(drift=eps).min() - H, 0, 0.03)
    print("Crossings at H=-0.15", bar_cross, q_cross, drift_cross)
    examples = []
    for h in [-0.15, -0.20]:
        for target in [SMALL, LARGE]:
            w = witness(target, h)
            assert w["max_residual_bars"] < 1
            print(
                "D",
                h,
                np.round(w["ground_over_plateau"], 4),
                round(w["gap_GeV"], 4),
                round(w["max_residual_bars"], 4),
                w["new_T"]["34"],
            )
            examples.append(w)
    # Pion-side examples at a different H, so the opposite leg remains possible
    # without an external bound on H. They need not have the best possible fit.
    for target in [SMALL, LARGE]:
        w = witness(target, -0.45, eta=-1)
        assert w["max_residual_bars"] < 1
        print("pi", w["max_residual_bars"], w["gap_GeV"])
        examples.append(w)
    report = {
        "order": ["S", "V0", "minus_Vsp"],
        "a_fm": A,
        "q": Q,
        "qi": QI,
        "q4": q4(Q),
        "mu": MU,
        "midpoint_effective_H": (Y[0] @ np.array([MU, -Q, -R])) / q4(Q),
        "caps": caps,
        "H_example": H,
        "bar_crossing": bar_cross,
        "q_crossing": q_cross,
        "drift_crossing": drift_cross,
        "examples": examples,
    }
    (HERE / "ward.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
