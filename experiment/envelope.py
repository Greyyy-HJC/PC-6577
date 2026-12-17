"""Fit allowing any positive-semidefinite experimental systematic covariance.

For fixed per-bin error u, the union of the ellipsoids S**(1/2) b,
diag(S) = u**2 and norm(b) <= t, is exactly the box abs(w) <= t*u.
See README.md. The fit finds an explicit covariance witness.
"""

import numpy as np
from scipy.optimize import LinearConstraint, minimize

from shape import ELEC, MODELS, S_SYST, grid, observables, widths


def envelope(model, modes=ELEC, bins=9):
    y, stat = observables(modes, bins, sys="none")
    u = S_SYST[list(modes), :bins].ravel()
    g = grid(modes, bins, 48)
    stat_L = np.linalg.cholesky(stat)
    lat_L = np.linalg.cholesky(model.cov)
    na = len(modes)
    ntheta = len(model.mu)
    n = na + ntheta

    per_mode = (y / widths(model, model.mu, g)).reshape(na, bins).mean(axis=1)

    def model_residual(x):
        scales = np.repeat(per_mode * np.exp(0.01 * x[:na]), bins)
        theta = model.mu + lat_L @ x[na:n]
        return y - scales * widths(model, theta, g)

    def objective(x):
        d = model_residual(x) - u * x[n + 1 :]
        r = np.linalg.solve(stat_L, d)
        return (r @ r + x[na : n + 1] @ x[na : n + 1]) / 2

    def objective_at_witness(x):
        v = u * np.clip(x[n + 1 :] / x[n], -1, 1)
        witness = np.outer(v, v) + np.diag(u * u - v * v)
        r = model_residual(x)
        return r @ np.linalg.solve(stat + witness, r) + x[na:n] @ x[na:n]

    # Constrain -t <= shift_i/u_i <= t for every bin.
    A = np.zeros((2 * len(u), n + 1 + len(u)))
    A[:, n] = 1
    A[:, n + 1 :] = np.vstack([np.eye(len(u)), -np.eye(len(u))])
    constraint = LinearConstraint(A, 0, np.inf)
    values = []
    for t in (0.1, 2.0, 5.0):
        start = np.r_[np.zeros(n), t, np.zeros_like(u)]
        fit = minimize(
            objective,
            start,
            method="SLSQP",
            jac="cs",
            constraints=constraint,
            options={"ftol": 1.0e-11, "maxiter": 300},
        )
        assert fit.success, fit.message
        obj = 2 * fit.fun
        assert np.min(A @ fit.x) > -1.0e-8
        assert abs(objective_at_witness(fit.x) - obj) < 1.0e-6
        values.append(obj)
    assert np.ptp(values) < 1.0e-5
    return min(values)


if __name__ == "__main__":
    print("scenario / lattice | minimum chi2 over PSD systematic correlations (numerical)")
    for modes in [ELEC, (0,)]:
        for model in MODELS:
            print(f"{modes} {model.name:10} {envelope(model, modes):.6f}")
