"""Can the published ETMC functional family represent the FNAL/MILC central curves?"""

import json
from math import comb
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.optimize import least_squares, minimize_scalar

from compare import QMAX, T0, TPLUS, z
from lattice import E, F, basis

ROOT = Path(__file__).resolve().parent


def bernstein(p, n):
    return np.array(
        [
            sum(p.coef[k] * comb(i, k) / comb(n, k) for k in range(min(i, p.degree()) + 1))
            for i in range(n + 1)
        ]
    )


def certify(c, pole, channel, intercept=F[0], split=()):
    # x=-z(s,0), s=4*tplus*x/(1+x)^2, z(s,t0)=(z0-x)/(1-z0*x).
    a = z(0, T0)
    x = Poly([0, 1])
    sn, sd = 4 * TPLUS * x, (1 + x) ** 2
    v, w = a - x, 1 - a * x
    un = (v - a * w) * (w + (v + a * w) / 2)
    G = (
        sum(F[n] * ((-x) ** n - (-1) ** n * n * x**4 / 4) for n in range(4))
        if channel == 0
        else (F[0] + sum(F[3 + n] * (-x) ** n for n in range(1, 4)))
    )
    mass = [2.00685, 2.30][channel]
    D = (sd - pole * sn) * G * w**2
    N = (intercept * w**2 + c * un) * (sd - sn / mass**2) - D
    deg = max(D.degree(), N.degree())
    limit = -z(QMAX, 0)
    edges = np.linspace(0, limit, 129)
    if split:
        edges = np.unique(np.r_[edges, [-z(t, 0) for t in split]])
    bound = 0.0
    for l, r in zip(edges[:-1], edges[1:]):
        var = Poly([l, r - l])
        b = bernstein(D(var), deg)
        assert min(b) > 0
        bound = max(bound, max(abs(bernstein(N(var), deg) / b)))
    return bound


def test(channel, fixed):
    s = np.linspace(0, QMAX, 2001)
    pairs = [basis(t) for t in s]
    u = np.array([v[0] for v in pairs])
    target = np.array([v[1][channel] @ F for v in pairs])
    p = E[4 - channel]

    def err(params):
        return (F[0] + params[0] * u) / (1 - (p if fixed else params[1]) * s) / target - 1

    fit = least_squares(
        err,
        [-1.0] if fixed else [-1.0, 0.18],
        bounds=([-10], [10]) if fixed else ([-10, 0], [10, 1 / TPLUS]),
        ftol=1e-14,
        xtol=1e-14,
        gtol=1e-14,
    )
    assert fit.success
    c = fit.x[0]
    if not fixed:
        p = fit.x[1]
    bound = certify(c, p, channel)
    assert np.max(abs(fit.fun)) <= bound + 1e-12
    return dict(
        c=c,
        P=p,
        max_sample=max(abs(fit.fun)),
        uniform_upper=bound,
        fractional_endpoint_error=fit.fun[-1],
    )


def line_data(channel, s):
    """Relative error is (intercept + c*u) / D - 1 at fixed P."""
    u, g = basis(s)
    D = (1 - E[4 - channel] * s) * (g[channel] @ F)
    assert D > 0
    return np.array([u, D])


def fixed_minimax(channel, float_intercept):
    """Bound the continuous minimax error by a short dual witness and a trial curve."""
    pole = E[4 - channel]

    def support(mid):
        points = [0.0, mid, QMAX] if float_intercept else [mid, QMAX]
        u, D = np.array([line_data(channel, t) for t in points]).T
        if float_intercept:
            # Orthogonal to both 1/D and u/D.
            w = D * (np.roll(u, -1) - np.roll(u, 1))
            offset = -np.ones_like(D)
        else:
            # Orthogonal to u/D, with the common normalization fixed.
            w = np.array([u[1] / D[1], -u[0] / D[0]])
            offset = F[0] / D - 1
        value = w @ offset / np.abs(w).sum()
        return points, u, D, w, value

    # Any interior point gives a valid lower bound. Optimization only tightens it.
    opt = minimize_scalar(
        lambda t: -abs(support(t)[-1]),
        bounds=(0.0, QMAX),
        method="bounded",
        options={"xatol": 1.0e-12},
    )
    assert opt.success
    points, u, D, w, value = support(opt.x)
    target_r = np.sign(w) * value
    intercept = D[0] * (1 + target_r[0]) if float_intercept else F[0]
    c = (D[-1] * (1 + target_r[-1]) - intercept) / u[-1]
    np.testing.assert_allclose((intercept + c * u) / D - 1, target_r, atol=1.0e-12)
    assert abs(w @ (u / D)) < 1.0e-12
    if float_intercept:
        assert abs(w @ (1 / D)) < 1.0e-12
    upper = certify(c, pole, channel, intercept, split=(opt.x,))
    lower = abs(value)
    assert lower - 1.0e-12 <= upper <= lower + 1.0e-7
    return dict(
        P=pole,
        f_at_zero=intercept,
        c=c,
        support_s=points,
        weights=w.tolist(),
        uniform_lower=lower,
        uniform_upper=upper,
    )


def shared_minimax(vector):
    """For both channels together the vector bound is already sharp."""
    a = vector["f_at_zero"]
    u, D = line_data(1, QMAX)
    # Force the scalar endpoint to the same relative error as its intercept.
    c = (D * (a / F[0]) - a) / u
    scalar_upper = certify(c, E[3], 1, a)
    upper = max(vector["uniform_upper"], scalar_upper)
    assert upper <= vector["uniform_lower"] + 1.0e-7
    return dict(
        f_at_zero=a,
        c_vector=vector["c"],
        c_scalar=c,
        scalar_upper=scalar_upper,
        uniform_lower=vector["uniform_lower"],
        uniform_upper=upper,
    )


def main():
    result = {}
    for i, name in enumerate(["vector", "scalar"]):
        result[name] = dict(
            free=test(i, False),
            fixed_ETMC_P=test(i, True),
            minimax_fixed_P_fixed_f0=fixed_minimax(i, False),
            minimax_fixed_P_float_f0=fixed_minimax(i, True),
        )
    result["joint_fixed_P_shared_f0"] = shared_minimax(result["vector"]["minimax_fixed_P_float_f0"])
    print(json.dumps(result))
    (ROOT / "basis_test.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
