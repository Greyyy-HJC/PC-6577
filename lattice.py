"""Joint published-fit diagnostics for D -> pi. Run with Python, NumPy, SciPy."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from compare import MD as M
from compare import MPI as m
from compare import QMAX, T0, etm, fnal, z

BASE = Path(__file__).resolve().parent
# ETMC, arXiv:1706.03017v4 Tables 6,7. Reorder means into covariance order.
E = np.array([0.6117, -1.188, -1.985, 0.0342, 0.1314])
CE = np.array(
    [
        [1.25642e-3, 7.18296e-3, 6.77051e-3, 3.66997e-5, 2.87257e-5],
        [7.18296e-3, 6.56690e-2, 6.30124e-2, 1.73569e-3, 8.43689e-4],
        [6.77051e-3, 6.30124e-2, 1.20371e-1, 2.24220e-3, 3.25631e-3],
        [3.66997e-5, 1.73569e-3, 2.24220e-3, 1.48010e-4, 9.60595e-5],
        [2.87257e-5, 8.43689e-4, 3.25631e-3, 9.60595e-5, 1.60179e-4],
    ]
)
# Fermilab Lattice/MILC, arXiv:2212.12648v2 Tables X, XII, XIII.
F = np.array([0.6300, -0.610, -0.20, 0.30, 0.330, -0.31, -1.90])
SD = np.array([0.0051, 0.099, 0.30, 0.19, 0.051, 0.25, 0.39])
UPPER = np.array(
    [
        [1, 0.5670, 0.5189, -0.2018, 0.7547, 0.3473, 0.0861],
        [0, 1, 0.8912, -0.2826, 0.5148, 0.2529, 0.0747],
        [0, 0, 1, -0.1482, 0.5082, 0.2782, 0.1162],
        [0, 0, 0, 1, -0.1728, -0.0496, 0.0354],
        [0, 0, 0, 0, 1, 0.8277, 0.6066],
        [0, 0, 0, 0, 0, 1, 0.9442],
        [0, 0, 0, 0, 0, 0, 1],
    ]
)
CF = np.outer(SD, SD) * (UPPER + np.triu(UPPER, 1).T)
LE, LF = (np.linalg.cholesky(c) for c in (CE, CF))


def basis(s):
    x, y = z(s, T0), z(0, T0)
    u = (x - y) * (1 + (x + y) / 2)
    t = z(s, 0)
    g = np.zeros((2, 7))
    g[0, :4] = [
        (t**n - (-1) ** n * n * t**4 / 4) / (1 - s / 2.00685**2) for n in range(4)
    ]
    g[1, [0, 4, 5, 6]] = [t**n / (1 - s / 2.30**2) for n in range(4)]
    return u, g


def etmc(s, p=E):
    u, _ = basis(s)
    return (p[0] + u * p[[2, 1]]) / (1 - s * p[[4, 3]])


def form_factors(s):
    u, g = basis(s)
    h = np.zeros((2, 5))
    a = etmc(s)
    h[0, [0, 2, 4]] = [1, u, s * a[0]]
    h[1, [0, 1, 3]] = [1, u, s * a[1]]
    h /= (1 - s * E[[4, 3]])[:, None]
    return a, h @ CE @ h.T, g @ F, g @ CF @ g.T


def currents(s):
    # FNAL/MILC (2.10)-(2.11), inverted at strictly positive s.
    energy, k = (M * M + m * m - s) / (2 * M), (M * M - m * m) / (2 * M)
    d, p2 = M - energy, energy**2 - m * m
    return np.array([[-p2, d * k], [d * d, -d * k]]) / s


def ratio(a, c):  # second over first, linearized standard deviation
    j = np.array([-a[1] / a[0], 1]) / a[0]
    return [a[1] / a[0], np.sqrt(j @ c @ j)]


def pair(a, c):
    return [[a[i], np.sqrt(c[i, i])] for i in (0, 1)]


def diagnostics(s):
    a, ca, b, cb = form_factors(s)
    h = currents(s)
    t, ct, v, cv = h @ a, h @ ca @ h.T, h @ b, h @ cb @ h.T
    delta, cd = v - t, cv + ct
    mat = np.array([[1, 1], [0, 1]])
    return {
        "s": s,
        "ETMC": pair(a, ca),
        "FNAL": pair(b, cb),
        "ETMC_TS": pair(t, ct),
        "FNAL_TS": pair(v, cv),
        "difference_TS": pair(delta, cd),
        "cov_delta_TS": cd.tolist(),
        "spatial_share": ratio(mat @ delta, mat @ cd @ mat.T),
        "ETMC_S_over_T": ratio(t, ct),
        "FNAL_S_over_T": ratio(v, cv),
        "ETMC_over_FNAL_TS": (t / v).tolist(),
        "double_ratio_S_over_T": (t[1] / t[0]) / (v[1] / v[0]),
    }


def nearest_etmc(s, r):
    """Minimize squared whitened distance at f+/f0 = r, using the quadratic constraint."""
    u, _ = basis(s)
    num = np.array([[1, 0, u, 0, 0], [1, u, 0, 0, 0]])
    den = -s * np.eye(5)[[3, 4]]  # crossed denominators
    n, d = num @ E, 1 + den @ E
    a, b = num @ LE, den @ LE
    w = np.array([1, -r])
    const = w @ (n * d)
    lin = (w * d) @ a + (w * n) @ b
    q = a.T @ (w[:, None] * b)
    eig, rot = np.linalg.eigh((q + q.T) / 2)
    l = rot.T @ lin

    def x(lam):
        return -lam * l / (1 + 2 * lam * eig)

    def residual(lam):
        y = x(lam)
        return const + y @ (l + eig * y)

    bound = -0.5 / (eig[0] if const > 0 else eig[-1])
    lam = brentq(residual, *sorted([0, bound * (1 - 1e-8)]), xtol=1e-12)
    assert np.min(1 + 2 * lam * eig) > 0
    y = x(lam)
    p = E + LE @ rot @ y
    assert min(1 - s * p[[4, 3]]) > 0 and etmc(s, p)[1] > 0
    assert abs(np.array([1, -r]) @ etmc(s, p)) < 1e-9
    return y @ y, p


def common_ratio(s):
    u, g = basis(s)

    def cost(r):
        d = g[0] - r * g[1]
        return nearest_etmc(s, r)[0] + (d @ F) ** 2 / (d @ CF @ d)

    lo, hi = sorted([np.divide(*etmc(s)), np.divide(*(g @ F))])
    fit = minimize_scalar(
        cost, bounds=(lo, hi), method="bounded", options={"xatol": 1e-11}
    )
    assert fit.success
    r = fit.x
    ce, pe = nearest_etmc(s, r)
    d = g[0] - r * g[1]
    pf = F - CF @ d * (d @ F) / (d @ CF @ d)
    assert np.min(g @ pf) > 0

    # Lower bounds on every interval using monotonic distances from the two centers.
    # Any intervening ratio is attained along the segment to the center when
    # both denominators and the scalar numerator stay positive.
    def fcost(r):
        d = g[0] - r * g[1]
        return (d @ F) ** 2 / (d @ CF @ d)

    assert np.divide(*etmc(s)) < np.divide(*(g @ F))
    # Check positivity throughout both candidate balls by the support function.
    radius = np.sqrt(fit.fun)
    assert np.all(1 - s * E[3:] > radius * s * np.sqrt(np.diag(CE)[3:]))
    assert E[0] + u * E[1] > radius * np.linalg.norm(np.array([1, u, 0, 0, 0]) @ LE)
    assert g[1] @ F > radius * np.linalg.norm(g[1] @ LF)
    stack = [(lo, hi, 0.0, 0.0)]
    n = 0
    while stack:
        a, b, ea, fb = stack.pop()
        if ea + fb >= fit.fun - 0.002:
            continue
        mid = (a + b) / 2
        n += 1
        assert n < 50000
        stack.extend([(a, mid, ea, fcost(mid)), (mid, b, nearest_etmc(s, mid)[0], fb)])
    return {
        "ratio": r,
        "chi2": fit.fun,
        "etmc_cost": ce,
        "fnal_cost": fcost(r),
        "etmc_params": pe.tolist(),
        "fnal_params": pf.tolist(),
        "scale": (g @ pf)[1] / etmc(s, pe)[1],
        "lower_bound": fit.fun - 0.002,
    }


def boxes():
    # Printed endpoints. Each of four components can vary independently by +/- k SD.
    def gap(k):
        return (3.119 - k * 0.057) / (1.2783 + k * 0.0061) - (2.130 + k * 0.096) / (
            1.134 - k * 0.049
        )

    return brentq(gap, 0, 10)


def fig9():
    data = np.loadtxt(BASE / "fig9.csv", delimiter=",", skiprows=1)
    # Comparisons at ETMC's tabulated 3.0000 and the physical common endpoint.
    res = {}
    for s in [2.5, QMAX, 3.0]:
        _a, _da, b, _db = form_factors(s)
        y = np.array([np.interp(s, data[:, 0], c) for c in data.T[1:]])
        full, rest = y[[0, 4]], y[[2, 6]]
        target = b if s != 3 else np.array([3.119, 1.2783])
        res[f"{s:.8f}"] = {
            "full": full.tolist(),
            "rest": rest.tolist(),
            "shift": (rest - full).tolist(),
            "fraction_of_gap": ((rest - full) / (target - full)).tolist(),
        }
    return res


def stress():
    # Illustrative midpoint test, with T in fm and Delta in GeV.
    observed = np.array(diagnostics(QMAX)["ETMC_over_FNAL_TS"])
    rows = []
    for gap in [0.25, 0.40, 0.55, 0.70]:
        lam = gap / 0.1973269804
        # Relative to what was inferred at T, not to the assumed ground state.
        midpoint = (1 / observed - 1) * (1 - np.exp(-lam * 0.4 / 2))
        curvature = (1 / observed - 1) * (np.cosh(lam * 0.16) - 1)
        rows.append(
            {
                "gap_GeV": gap,
                "longer_by_04_fm_TS": midpoint.tolist(),
                "drop_at_016_fm_TS": curvature.tolist(),
            }
        )
    return rows


def check():
    for s in [0.0, 0.1, 1.0, 2.0, 2.8, QMAX]:
        a, ca, b, cb = form_factors(s)
        for i in range(2):
            np.testing.assert_allclose(
                [a[i], np.sqrt(ca[i, i])], etm(s, i == 0), atol=1e-12
            )
            np.testing.assert_allclose(
                [b[i], np.sqrt(cb[i, i])], fnal(s, i == 0), atol=1e-12
            )
        if s > 0:
            np.testing.assert_allclose(currents(s).sum(axis=0), [1, 0], atol=1e-12)
    data = np.loadtxt(BASE / "fig9.csv", delimiter=",", skiprows=1)
    np.testing.assert_allclose(data[-1, [1, 5]], [2.130, 1.134], atol=0.005)


def main():
    check()
    result = {
        "endpoint": diagnostics(QMAX),
        "required_box": boxes(),
        "profile": common_ratio(QMAX),
        "fig9": fig9(),
        "toy": stress(),
    }
    (BASE / "lattice.json").write_text(json.dumps(result, indent=2) + "\n")
    with (BASE / "currents.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            ["s_GeV2"]
            + [
                f"{g}_{k}"
                for g in ("ETMC", "FNAL", "difference")
                for k in ("T", "T_sd", "S", "S_sd")
            ]
            + ["cov_dT_dS"]
        )
        for s in [i / 100 for i in range(1, 300)] + [QMAX]:
            d = diagnostics(s)
            row = (
                [s]
                + [
                    x
                    for g in ("ETMC", "FNAL", "difference")
                    for y in d[g + "_TS"]
                    for x in y
                ]
                + [d["cov_delta_TS"][0][1]]
            )
            writer.writerow([f"{v:.10g}" for v in row])
    print(json.dumps(result, default=float))


if __name__ == "__main__":
    main()
