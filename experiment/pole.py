"""Constrain the effective vector denominator with electron data only."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

from shape import ELEC, ETM, FNAL, T0, TMAX, TP, grid, observables

ROOT = Path(__file__).resolve().parent


class Data:
    def __init__(self, modes=ELEC, bins=9, sys="raw", scalar=None, order=64):
        y, C = observables(modes, bins, sys)
        self.L = np.linalg.inv(np.linalg.cholesky(C))
        self.whitened = self.L @ y
        self.design = np.repeat(np.eye(len(modes)), bins, axis=0)
        s, self.w, ws = grid(modes, bins, order)

        def z(s):
            x = np.sqrt((TP - s) / (TP - T0))
            return (x - 1) / (x + 1)

        self.s = s
        self.u = (z(s) - z(0)) * (1 + (z(s) + z(0)) / 2)
        f0 = 1.0 if scalar is None else scalar.factors(s, scalar.mu)[1] / scalar.mu[0]
        self.scalar = (ws * f0**2).sum(axis=1)

    def residual(self, x, pole, extra):
        if pole is None:
            pole = x[-1]
        num = 1 + x[0] * self.u
        if extra:
            num = num + x[1] * self.u**2
        v = (self.w * (num / (1 - pole * self.s)) ** 2).sum(axis=1) + self.scalar
        X = self.L @ (v[:, None] * self.design)
        norm = np.linalg.solve(X.T @ X, X.T @ self.whitened)
        return X @ norm - self.whitened

    def fit(self, pole=None, extra=False):
        starts = [0.13, 0.25, 0.29] if pole is None else [pole]
        fits = []
        for start in starts:
            init = (
                [-3 if start < 0.2 else -0.8]
                + ([0] if extra else [])
                + ([start] if pole is None else [])
            )
            lo = [-30] + ([-100] if extra else []) + ([0] if pole is None else [])
            hi = [2.95] + ([100] if extra else []) + ([0.333] if pole is None else [])
            opt = least_squares(
                self.residual,
                init,
                args=(pole, extra),
                jac="cs",
                bounds=(lo, hi),
                ftol=1e-13,
                xtol=1e-13,
                gtol=1e-13,
                max_nfev=1000,
            )
            assert opt.success
            fits.append(opt)
        opt = min(fits, key=lambda o: o.cost)
        P = opt.x[-1] if pole is None else pole
        b, d = opt.x[0], opt.x[1] if extra else 0.0
        z0 = (np.sqrt(TP) - np.sqrt(TP - T0)) / (np.sqrt(TP) + np.sqrt(TP - T0))
        uend = -2 * z0
        assert np.min(1 + b * self.u + d * self.u**2) > 0
        end = (1 + b * uend + d * uend**2) / (1 - P * TMAX)
        assert end > 0
        num = 1 + b * self.u + d * self.u**2
        v = (self.w * (num / (1 - P * self.s)) ** 2).sum(axis=1) + self.scalar
        X = self.L @ (v[:, None] * self.design)
        norm = np.linalg.solve(X.T @ X, X.T @ self.whitened)
        assert np.min(norm) > 0
        return {
            "P": P,
            "linear": b,
            "quadratic": d,
            "chi2": opt.fun @ opt.fun,
            "fplus_endpoint_over_zero": end,
            "scales": norm.tolist(),
        }

    def run(self):
        fit = self.fit()
        for level in [1.0, 3.84]:

            def threshold(p, level=level):
                return self.fit(p)["chi2"] - fit["chi2"] - level

            p = fit["P"]
            fit[str(level)] = [brentq(threshold, p, k) for k in [0.0, 0.333]]
        return {
            "free": fit,
            "ETMC_P": self.fit(0.1314),
            "Dstar_P": self.fit(1 / 2.00685**2),
            "extra_at_ETMC_P": self.fit(0.1314, True),
        }


if __name__ == "__main__":
    results = {}
    for tag, kwargs in [
        ("primary", {}),
        ("neutral", {"modes": (0,)}),
        ("charged", {"modes": (2,)}),
        ("psd", {"sys": "clip"}),
        ("diagonal", {"sys": "diag"}),
        ("ETMC_scalar", {"scalar": ETM}),
        ("FNAL_scalar", {"scalar": FNAL}),
        ("eight_bins", {"bins": 8}),
        ("seven_bins", {"bins": 7}),
    ]:
        out = Data(**kwargs).run()
        results[tag] = out
        print(
            tag,
            round(out["free"]["P"], 6),
            np.round(out["free"]["1.0"], 5),
            *[round(record["chi2"], 4) for record in out.values()],
        )
    # Repeat the primary fits with twice as many integration nodes.
    repeated = Data(order=128).run()
    for key, row in repeated.items():
        for score in ["P", "chi2", "fplus_endpoint_over_zero"]:
            np.testing.assert_allclose(
                row[score], results["primary"][key][score], rtol=2e-7
            )
    # Fixed P, one coefficient. Check the full search window with a second method.
    from scipy.optimize import minimize_scalar

    problem = Data()

    def objective(b):
        r = problem.residual([b], 0.1314, False)
        return r @ r

    bs = np.linspace(-30.0, 2.95, 1001)
    values = np.array([objective(b) for b in bs])
    j = np.argmin(values)
    assert (
        0 < j < len(bs) - 1
        and np.all(np.diff(values[: j + 1]) < 0)
        and np.all(np.diff(values[j:]) > 0)
    )
    result = minimize_scalar(objective, bounds=(bs[j - 1], bs[j + 1]), method="bounded")
    np.testing.assert_allclose(
        result.fun, results["primary"]["ETMC_P"]["chi2"], atol=1e-7
    )
    (ROOT / "pole.json").write_text(json.dumps(results, indent=2) + "\n")
