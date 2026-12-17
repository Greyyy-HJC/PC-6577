"""Three equal-width groups, with a free common slope and normalization."""

import numpy as np
from scipy.optimize import least_squares

from shape import DATA, ELEC, MODELS, S_SYST, grid, observables, widths

GROUP = np.kron(np.eye(3), np.ones(3))
DIRECTION = np.array([1.0, -1.0, 1.0])
TILT = np.array([-1.0, 0.0, 1.0])


def curvature(v):
    low, mid, high = v
    return low * high / mid**2


def derivative(f, theta):
    # Complex-step differentiation, no random sampling.
    return np.array([f(theta + 1j * h).imag / 1.0e-20 for h in np.eye(len(theta)) * 1.0e-20])


def value_sd(f, x, cov):
    d = derivative(f, x)
    return f(x), np.sqrt(d @ cov @ d)


def grouped(mode, model, worst=False):
    y, cov = observables((mode,), 9, sys="none" if worst else "raw")
    g = grid((mode,), 9, 48)

    def theory(theta):
        return GROUP @ widths(model, theta, g)

    obs, V = GROUP @ y, GROUP @ cov @ GROUP.T
    if worst:
        # Perfectly correlated within groups, opposite sign on the middle one.
        w = DIRECTION * (GROUP @ S_SYST[mode, :9])
        V += np.outer(w, w)
    return obs, V, theory


def fit_curvature(obs, V, theory, model):
    """Fit the three group widths allowing a log-linear tilt across groups.

    For positive widths two triplets have equal K iff they differ by such
    a tilt and normalization. The only remaining condition is K_data=K_lat.
    """
    lat = np.linalg.cholesky(model.cov)
    L = np.linalg.cholesky(V)

    def residual(a):
        z = a[2:]
        pred = np.exp(a[0] + a[1] * TILT) * theory(model.mu + lat @ z)
        return np.r_[np.linalg.solve(L, obs - pred), z]

    init = np.r_[np.log(obs.sum() / theory(model.mu).sum()), 0.0, np.zeros(len(model.mu))]
    fit = least_squares(residual, init, ftol=1.0e-13, xtol=1.0e-13)
    assert fit.success
    return fit.fun @ fit.fun


def run():
    print(
        "mode / lattice | data K, sd, lattice K, sd, min chi2, worst-data sd, "
        "worst-syst min chi2, central min group distortion (%)"
    )
    for mode in ELEC:
        for model in MODELS:
            obs, V, theory = grouped(mode, model)
            _, Vw, _ = grouped(mode, model, worst=True)
            k, s = value_sd(curvature, obs, V)
            k0, s0 = value_sd(lambda x, theory=theory: curvature(theory(x)), model.mu, model.cov)
            _, sw = value_sd(curvature, obs, Vw)
            delta = abs(np.sqrt(k / k0) - 1) / (np.sqrt(k / k0) + 1)
            print(
                f"{DATA['mode_order'][mode]} {model.name:10} {k:.7f} {s:.7f} {k0:.7f} {s0:.7f} "
                f"{fit_curvature(obs, V, theory, model):.4f} {sw:.7f} "
                f"{fit_curvature(obs, Vw, theory, model):.4f} {delta * 100:.3f}"
            )


if __name__ == "__main__":
    run()
