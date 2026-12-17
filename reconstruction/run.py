"""Generate reconstruction tables, model checks and out-of-sample diagnostics."""

import csv
import json

import numpy as np

from fit import (
    ALL_ROWS,
    BASE,
    BIN,
    FAMILIES,
    ML,
    MODELS,
    MU,
    Q0,
    RATES,
    ROOT,
    TMAX,
    Family,
    I,
    Integrals,
    M,
    holdout,
    kinematics,
    read_data,
    solve,
    xmap,
)

ANCHORS = np.array([0.0, 0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 2.55, 2.7, 2.85, Q0, TMAX])
GRID = np.unique(np.r_[np.arange(0, 2.99, 0.01), ANCHORS].round(12))


def save_csv(name, fields, rows):
    with (ROOT / name).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fields)
        for row in rows:
            w.writerow([f"{u:.11g}" if isinstance(u, (np.floating, float)) else u for u in row])


def summarize(r):
    f = r.fit.family
    return dict(
        family=f.tag,
        n=f.n,
        k=f.k,
        poles=f.poles,
        lfu=f.lfu,
        params=r.par,
        covariance=r.cov,
        chi2=r.chi2,
        dof=r.dof,
        vector=np.array(r.estimate(ANCHORS, 0)).T,
        scalar=np.array(r.estimate(ANCHORS, 1)).T,
    )


def shape_cov(r):
    # Correlations between vector and scalar shape estimates at all anchors.
    p = r.fit.family.p
    D = np.vstack([r.fit.family.design(ANCHORS, j)[1] for j in (0, 1)])
    C = D @ r.cov[:p, :p] @ D.T
    assert (
        np.max(abs(np.diag(C) - np.concatenate([r.estimate(ANCHORS, j)[1] ** 2 for j in (0, 1)])))
        < 1.0e-10
    )
    return C


def nonparametric(y, V, g):
    rows = []
    full = []
    for mode in (0, 2):
        idx = np.where(M == mode)[0]
        # Neglect scalar leakage only for the direct RMS check. wp retains
        # the known electron helicity factor and the finite threshold.
        wp = g[1][idx].sum(axis=1)
        rms = np.sqrt(y[idx] / wp)
        z = rms / rms[0]
        J = np.zeros((len(idx), len(y)))
        J[np.arange(len(idx)), idx] = z / (2 * y[idx])
        J[:, idx[0]] -= z / (2 * y[idx[0]])
        full.append(J)
        err = np.sqrt(np.maximum(0, np.diag(J @ V @ J.T)))
        rows.extend(zip([mode] * len(idx), I[idx] + 1, y[idx], wp, z, err))
    save_csv("bin_rms.csv", ["mode", "bin", "width", "vector_weight", "rms_over_bin1", "sd"], rows)
    D = np.vstack(full)
    return D @ V @ D.T


def from_shapes(g, fp, fs, scales):
    # Direct evaluation, independent of the quadratic forms in Integrals.
    t, wp, ws = g
    r = ML[1] ** 2 / t[MU]
    den = np.sum(wp * fp**2 + ws * fs**2, axis=-1)
    num = -np.sum(np.sqrt(1.5 * r / (1 + r / 2) * wp[MU] * ws[MU]) * fp[MU] * fs[MU], axis=-1)
    return np.r_[den * scales[M], num / den[MU]]


def closure(g, V, baseline):
    records = []
    for truth in MODELS:
        fp, fs = truth.factors(g[0], truth.mu)
        y = from_shapes(g, fp / truth.mu[0], fs / truth.mu[0], np.exp(baseline.par[-4:]))
        true = np.array(truth.factors(ANCHORS, truth.mu)) / truth.mu[0]
        for family in [BASE, Family("z4s3", 4, 3), Family("plain4s2", 4, 2, (0.0, 0.0))]:
            sol = solve(Integrals(family, g), y, V)
            records.append(
                dict(
                    source=truth.name,
                    family=family.tag,
                    chi2=sol.chi2,
                    difference=np.array([sol.estimate(ANCHORS, j)[0] for j in (0, 1)]) - true,
                )
            )
    return records


def endpoint_test(baseline, V):
    # A vanishing-support modification at the physical neutral D endpoint.
    g = kinematics(order=128)
    fp, fs = [baseline.estimate(g[0], j)[0] for j in (0, 1)]
    scales = np.exp(baseline.par[-4:])
    y = from_shapes(g, fp, fs, scales)
    assert np.max(abs(y - baseline.fit.pred(baseline.par)[0])) < 1.0e-9
    rows = []
    for n in [4, 8, 16, 32, 64, 128]:
        for add in [-1.5, 1.5]:
            change = add * (xmap(g[0]) / xmap(Q0)) ** n
            d = from_shapes(g, fp + change, fs, scales) - y
            rows.append([n, add, d @ np.linalg.solve(V, d), max(abs(d / np.sqrt(np.diag(V))))])
    save_csv("endpoint.csv", ["degree", "change_at_Q0", "distance2", "max_abs_in_sd"], rows)


def main():
    y, V = read_data()
    g = kinematics()
    baseline = solve(Integrals(BASE, g), y, V)
    results = dict(
        anchors=ANCHORS,
        reference=summarize(baseline),
        shape_covariance=shape_cov(baseline),
        bin_rms_covariance=nonparametric(y, V, g),
        fits=[],
        checks={},
    )
    ensemble = []
    held = np.where(BIN >= 8)[0]
    for f in FAMILIES:
        model = Integrals(f, g)
        r = solve(model, y, V)
        ensemble.append(r)
        summary = summarize(r)
        starts = []
        for slope in (-3.0, -0.3, 1.0, 3.0):
            initial = r.par.copy()
            initial[f.n : f.p] = 0.0
            initial[f.n] = slope
            refit = solve(model, y, V, initial=initial)
            starts.append([slope, refit.chi2, refit.estimate(Q0, 1)[0]])
        summary["scalar_starts_chi2_endpoint"] = starts
        h, train = holdout(model, y, V, held)
        summary.update(
            holdout_distance2=h,
            holdout_n=len(held),
            unconditioned_heldout_predictions=model.pred(train.par)[0][held],
        )
        results["fits"].append(summary)
        print(f"{f.tag:14} chi2/dof {r.chi2:.3f}/{r.dof}  holdout {h:.3f}/{len(held)}")
    tests = [
        ("rates_only", BASE, {}, RATES),
        ("rates_only_z3s2", Family("z3s2", 3, 2), {}, RATES),
        ("no_last_bin", BASE, {}, np.where(BIN < 9)[0]),
        ("rho_plus", BASE, dict(rho=0.5), ALL_ROWS),
        ("rho_minus", BASE, dict(rho=-0.5), ALL_ROWS),
        ("printed", BASE, dict(sys="raw"), ALL_ROWS),
        ("diagonal_sys", BASE, dict(sys="diag"), ALL_ROWS),
    ]
    for tag, f, kwargs, rows in tests:
        yy, VV = read_data(**kwargs)
        results["checks"][tag] = summarize(solve(Integrals(f, g), yy, VV, rows))
    # Independent electron rate shape without scalar inference. The flat scalar
    # term only contributes at O(m_e^2) and is checked with the other pole choice.
    for tag, ps in [("electron_only", 0.0), ("electron_only_scalar_pole", BASE.poles[1])]:
        f = Family(tag, 3, 0, (BASE.poles[0], ps))
        model = Integrals(f, g)
        model.groups = M // 2
        model.B = np.eye(2)[model.groups]
        r = solve(
            model, y, V, np.where(M % 2 == 0)[0], initial=np.r_[0.3, 0.0, 0.0, np.log([6.0, 3.0])]
        )
        results["checks"][tag] = summarize(r)
    for tag, sol in results["checks"].items():
        print(
            f"{tag:24} chi2/dof {sol['chi2']:.3f}/{sol['dof']} F+ at 2.4, 2.7, Q0: {sol['vector'][[8, 10, 12], 0].round(4)}"
        )
    results["closure"] = closure(g, V, baseline)
    endpoint_test(baseline, V)

    def convert(z):
        if isinstance(z, np.ndarray):
            return z.tolist()
        return z.item()

    (ROOT / "fits.json").write_text(json.dumps(results, default=convert, indent=1) + "\n")
    fields = ["q2"]
    columns = [GRID]
    for j, name in enumerate(["vector", "scalar"]):
        values, err = np.array([r.estimate(GRID, j) for r in ensemble]).transpose(1, 0, 2)
        columns.extend(
            [
                *baseline.estimate(GRID, j),
                values.min(axis=0),
                values.max(axis=0),
                (values - err).min(axis=0),
                (values + err).max(axis=0),
            ]
        )
        fields.extend([f"{name}_{u}" for u in ("ref", "sd", "min", "max", "low", "high")])
    save_csv("band.csv", fields, zip(*columns))
    print("anchors: s, ref, sd, min and max across models, envelope of local +/- SD")
    for row in np.array(columns).T[np.searchsorted(GRID, ANCHORS.round(12))]:
        print(" ".join(f"{t:.4f}" for t in row[:7]))


if __name__ == "__main__":
    main()
