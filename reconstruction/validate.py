"""Independent checks of fit derivatives, angular sign, rank, and nonlinear sampling."""

import json

import numpy as np
from scipy.linalg import block_diag

from fit import (
    ALL,
    BASE,
    KIN,
    ML,
    MU,
    ROOT,
    TMAX,
    Integrals,
    M,
    grid,
    kinematics,
    observables,
    read_data,
    solve,
    xmap,
)
from run import ANCHORS, from_shapes, save_csv


def check_angles(baseline):
    # Explicit integration of the helicity distribution over cos(theta) in
    # each hemisphere. No closed-form interference factor enters this check.
    g = baseline.fit.g
    t, wp, _ = g[:, MU, :]
    md, mpi = np.array(KIN)[M[MU] // 2].T[:, :, None]
    k = np.sqrt(((md + mpi) ** 2 - t) * ((md - mpi) ** 2 - t)) / (2 * md)
    fp, fs = [baseline.estimate(t, j)[0] for j in (0, 1)]
    r = ML[1] ** 2 / t
    ht = (md**2 - mpi**2) * fs / (2 * md * k)

    def angular(c):
        return np.sum(wp / (1 + r / 2) * ((1 - c * c) * fp**2 + r * (ht - c * fp) ** 2), axis=1)

    def hemisphere(sign):
        return (angular(0) + 4 * angular(0.5 * sign) + angular(sign)) / 6

    f, b = hemisphere(1), hemisphere(-1)
    assert np.max(abs((f - b) / (f + b) - baseline.fit.pred(baseline.par)[0][len(M) :])) < 1.0e-12


def bootstrap(baseline, V, n=500):
    generator = np.random.default_rng(6577)
    mu, J = baseline.fit.pred(baseline.par)
    L = np.linalg.cholesky(V)
    samples = []
    for noise in generator.normal(size=(n, len(mu))):
        fit = solve(baseline.fit, mu + L @ noise, V, initial=baseline.par)
        samples.append([fit.estimate(ANCHORS, j)[0] for j in (0, 1)])
    q = np.quantile(samples, [0.025, 0.16, 0.5, 0.84, 0.975], axis=0)
    rows = [(s, *q[:, 0, i], *q[:, 1, i]) for i, s in enumerate(ANCHORS)]
    header = ["s"] + [
        f"{t}_{p}" for t in ("vector", "scalar") for p in ("025", "16", "50", "84", "975")
    ]
    save_csv("bootstrap.csv", header, rows)
    print(
        f"Parametric replicates {n}, seed 6577. Empirical central 68% and 95% intervals in bootstrap.csv."
    )


def all_bins_stress(baseline, order):
    # For a stress test only, continue the fitted analytic function 0.017 GeV²
    # beyond TMAX to integrate the charged-D last bin. No lattice input.
    _, V = observables(ALL, 10, sys="clip")
    d = json.loads((ROOT / "afb.json").read_text())
    a, e, u = np.array(d["table7"]).transpose(2, 0, 1)
    V = block_diag(
        V,
        *[
            d["stat"][m] * np.outer(e[m], e[m]) + d["syst"][m] * np.outer(u[m], u[m])
            for m in (1, 3)
        ],
    )
    modes = np.repeat(np.arange(4), 10)
    mu = np.where(modes % 2 == 1)[0]
    t, wp, ws = grid(ALL, 10, order, match="scaled")
    ends = np.array([(m - p) ** 2 for m, p in KIN])
    t = t * ends[modes // 2, None] / TMAX
    fp, fs = [baseline.estimate(t, j)[0] for j in (0, 1)]
    r = ML[1] ** 2 / t[mu]
    w = -np.sqrt(1.5 * r / (1 + r / 2) * wp[mu] * ws[mu])

    def observ(v):
        den = np.sum(wp * v**2 + ws * fs**2, axis=1)
        return np.r_[
            den * np.exp(baseline.par[-4:])[modes], np.sum(w * v[mu] * fs[mu], axis=1) / den[mu]
        ]

    y = observ(fp)
    rows = []
    for n in [256, 1024, 4096, 16384, 65536]:
        for shift in [-1.5, 1.5]:
            # Zero at s=0, exactly 'shift' at TMAX, vanishes for any other s as n grows.
            v = fp + shift * (1 - (xmap(t) - 1) ** 2) ** n
            diff = observ(v) - y
            rows.append(
                [
                    n,
                    shift,
                    diff @ np.linalg.solve(V, diff),
                    np.max(abs(diff / np.sqrt(V.diagonal()))),
                ]
            )
    return np.array(rows)


def main():
    y, V = read_data()
    fit = solve(Integrals(BASE, kinematics()), y, V)
    pred, J = fit.fit.pred(fit.par)
    check_angles(fit)
    jac = np.array(
        [fit.fit.pred(fit.par + 1j * h)[0].imag / 1.0e-20 for h in np.eye(len(fit.par)) * 1.0e-20]
    ).T
    assert np.max(abs(jac - J)) < 1.0e-10
    g = kinematics(96)
    fp, fs = [fit.estimate(g[0], j)[0] for j in (0, 1)]
    assert np.max(abs(from_shapes(g, fp, fs, np.exp(fit.par[-4:])) - pred)) < 1.0e-11
    print(
        "Helicity angle integration, complex-step Jacobian and independent 96-node integrals passed."
    )
    rows = all_bins_stress(fit, 256)
    comparison = all_bins_stress(fit, 384)
    print("Maximum quadrature change in all-bin endpoint test", np.max(abs(rows - comparison)))
    assert np.max(abs(rows - comparison)) < 1.0e-7
    save_csv(
        "all_bins_endpoint.csv", ["power", "change_at_TMAX", "distance2", "max_abs_in_sd"], rows
    )
    print("Endpoint stress test with all 40 widths and all 20 muon asymmetries", rows[-2:].tolist())
    bootstrap(fit, V)
    print("PASS")


if __name__ == "__main__":
    main()
