"""Independent integration, input, covariance, normalization and profile checks."""

import importlib.util

import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares

from audit import HERE, STAT, SYST, UNFOLDED_COV, Y, block, corr
from curvature import derivative, fit_curvature, grouped
from shape import ALL, ELEC, KIN, ML, MODELS, TMAX, grid, observables, profile, widths


def independent_integral(model, m, i):
    # Direct helicity expression in BESIII Eqs. (5-6), integrated in q^2.
    D, p = KIN[m // 2]
    ml = ML[m % 2]
    lo = 0.3 * i if i else ml**2
    hi = 0.3 * (i + 1) if i < 9 else (D - p) ** 2
    assert hi <= TMAX

    def integrand(t):
        k = np.sqrt((D * D + p * p - t) ** 2 - 4 * (D * p) ** 2) / (2 * D)
        f, s = model.factors(t, model.mu)
        h0 = 2 * D * k * f / np.sqrt(t)
        ht = (D * D - p * p) * s / np.sqrt(t)
        r = ml * ml / t
        return k * t / (4 * D * D) * (1 - r) ** 2 * ((1 + r / 2) * h0 * h0 + 1.5 * r * ht * ht)

    points = [q for q in (0.000001, 0.00001, 0.0001, 0.001, 0.01, 0.1) if lo < q < hi]
    return quad(integrand, lo, hi, points=points, epsabs=1.0e-13, epsrel=1.0e-12)[0]


def simultaneous(model):
    # Independent check of the analytic elimination of two normalizations.
    y, V = observables(ELEC, 9)
    g = grid(ELEC, 9, 48)
    lat = np.linalg.cholesky(model.cov)
    L = np.linalg.cholesky(V)

    def residual(x):
        v = widths(model, model.mu + lat @ x[2:], g)
        return np.r_[np.linalg.solve(L, y - np.repeat(x[:2], 9) * v), x[2:]]

    initial = np.r_[np.array([15.0, 7.5]), np.zeros(len(model.mu))]
    fit = least_squares(residual, initial, ftol=1.0e-12, xtol=1.0e-12)
    assert fit.success
    return np.sum(fit.fun**2)


def run():
    spec = importlib.util.spec_from_file_location("compare", HERE.parent / "compare.py")
    pilot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pilot)
    assert np.allclose(Y[0], [1.342, 1.203, 1.121, 0.946, 0.821, 0.681, 0.512, 0.336, 0.185, 0.044])
    assert np.allclose(Y[2], [0.623, 0.590, 0.533, 0.492, 0.401, 0.321, 0.261, 0.175, 0.092, 0.027])
    assert abs(block(STAT, 0)[0, 1] + 0.058) < 1.0e-9
    assert abs(block(SYST, 0)[6, 7] - 1.022) < 1.0e-9
    assert max(np.max(abs(corr(UNFOLDED_COV[m]) - block(STAT, m))) for m in ALL) < 0.0023
    idx = np.r_[:9, 20:29]
    print(
        "smallest eigenvalues, 18-bin systematic correlation and total covariance",
        np.linalg.eigvalsh(SYST[np.ix_(idx, idx)])[0],
        np.linalg.eigvalsh(observables(ELEC, 9)[1])[0],
    )
    for model, ref in zip(MODELS, [pilot.etm, pilot.fnal]):
        for t in np.linspace(0, TMAX, 31):
            for idx in range(2):
                value = model.factors(t, model.mu)[idx]
                d = derivative(
                    lambda theta, model=model, t=t, idx=idx: model.factors(t, theta)[idx], model.mu
                )
                sd = np.sqrt(d @ model.cov @ d)
                assert np.allclose([value, sd], ref(t, idx == 0), rtol=1.0e-11, atol=1.0e-12)
        delta = []
        for m in ALL:
            bins = 10 if m < 2 else 9
            vals = widths(model, model.mu, grid((m,), bins, 48))
            for i, val in enumerate(vals):
                delta.append(abs(val / independent_integral(model, m, i) - 1))
        assert max(delta) < 2.0e-10
        print(
            model.name,
            "parent curves checked at 31 points, 38 bin integrals checked, max relative error",
            max(delta),
        )
        diff = abs(simultaneous(model) - profile(model)[3])
        assert diff < 1.0e-6
        print(model.name, "max |chi2 change| fitting both scales explicitly", diff)
        _obs, V, theory = grouped(0, model)
        tilt = np.array([0.8, 1.0, 1 / 0.8])
        exact = fit_curvature(7.6 * tilt * theory(model.mu), V, theory, model)
        assert exact < 1.0e-12
    print("PASS")


if __name__ == "__main__":
    run()
