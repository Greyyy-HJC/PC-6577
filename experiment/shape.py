"""Normalization-free comparison to BESIII D -> pi partial rates. See README.md."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import least_squares
from scipy.stats import chi2

from audit import DATA, S_SYST, S_Y, STAT, SYST, UNFOLDED_COV, Y, corr

# Common form-factor kinematics match ../compare.py. The kinematic weights
# below use the charge-specific masses, in GeV.
MD, MPI = 1.86483, 0.1349768
TP, TMAX = (MD + MPI) ** 2, (MD - MPI) ** 2
T0 = (MD + MPI) * (np.sqrt(MD) - np.sqrt(MPI)) ** 2
KIN = [(MD, 0.13957039), (1.86966, MPI)]
ML = [0.00051099895, 0.1056583755]
ELEC = (0, 2)
ALL = (0, 1, 2, 3)


@dataclass
class Model:
    name: str
    mu: np.ndarray
    cov: np.ndarray

    def factors(self, t, theta):
        def z(s, a):
            x, y = np.sqrt(TP - s), np.sqrt(TP - a)
            return (x - y) / (x + y)

        if self.name == "ETMC":
            f, c0, cp, ps, pv = theta
            u, v = z(t, T0), z(0, T0)
            g = (u - v) * (1 + (u + v) / 2)
            return (f + cp * g) / (1 - pv * t), (f + c0 * g) / (1 - ps * t)
        f, a1, a2, a3, b1, b2, b3 = theta
        x = z(t, 0)
        v = f + a1 * (x + x**4 / 4) + a2 * (x**2 - x**4 / 2) + a3 * (x**3 + 3 * x**4 / 4)
        s = f + b1 * x + b2 * x**2 + b3 * x**3
        return v / (1 - t / 2.00685**2), s / (1 - t / 2.300**2)


# arXiv:1706.03017, Tables 6 and 7 in the order of Table 7.
ETM = Model(
    "ETMC",
    np.array([0.6117, -1.188, -1.985, 0.0342, 0.1314]),
    np.array(
        [
            [0.00125642, 0.00718296, 0.00677051, 0.0000366997, 0.0000287257],
            [0.00718296, 0.065669, 0.0630124, 0.00173569, 0.000843689],
            [0.00677051, 0.0630124, 0.120371, 0.00224220, 0.00325631],
            [0.0000366997, 0.00173569, 0.00224220, 0.000148010, 0.0000960595],
            [0.0000287257, 0.000843689, 0.00325631, 0.0000960595, 0.000160179],
        ]
    ),
)
# arXiv:2212.12648, Tables X, XII and XIII.
ERR = np.array([0.0051, 0.099, 0.30, 0.19, 0.051, 0.25, 0.39])
COR = np.array(
    [
        [1, 0.5670, 0.5189, -0.2018, 0.7547, 0.3473, 0.0861],
        [0.5670, 1, 0.8912, -0.2826, 0.5148, 0.2529, 0.0747],
        [0.5189, 0.8912, 1, -0.1482, 0.5082, 0.2782, 0.1162],
        [-0.2018, -0.2826, -0.1482, 1, -0.1728, -0.0496, 0.0354],
        [0.7547, 0.5148, 0.5082, -0.1728, 1, 0.8277, 0.6066],
        [0.3473, 0.2529, 0.2782, -0.0496, 0.8277, 1, 0.9442],
        [0.0861, 0.0747, 0.1162, 0.0354, 0.6066, 0.9442, 1],
    ]
)
FNAL = Model(
    "FNAL/MILC",
    np.array([0.6300, -0.610, -0.20, 0.30, 0.330, -0.31, -1.90]),
    COR * np.outer(ERR, ERR),
)
MODELS = (ETM, FNAL)


def grid(modes, bins, order, match="q2"):
    """BESIII partial widths, divided by mode-dependent constants.

    Transform each bin with log(t)=log(hi)-u^2*log(hi/lo) to resolve
    the lepton threshold and smooth the square root at zero recoil.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    u = (nodes + 1) / 2
    table = []
    for mode in modes:
        m, p = KIN[mode // 2]
        ml = ML[mode % 2]
        end = (m - p) ** 2
        edges = np.r_[ml**2, 0.3 * np.arange(1, 10), end][: bins + 1]
        if match == "q2":
            assert edges[-1] <= TMAX, "Above common form-factor endpoint"
        hi, lo = edges[1:, None], edges[:-1, None]
        d = np.log(hi / lo)
        t = hi * np.exp(-d * u**2)
        k = np.sqrt(((m + p) ** 2 - t) * (end - t)) / (2 * m)
        r = ml**2 / t
        w = weights * u * d * t * k * (1 - r) ** 2
        arg = t if match == "q2" else t * TMAX / end
        table.append([arg, w * k**2 * (1 + r / 2), w * 3 * r / 8 * ((m * m - p * p) / m) ** 2])
    return np.concatenate(table, axis=1)


def widths(model, theta, g):
    t, vp, vs = g
    f, s = model.factors(t, theta)
    return (vp * f**2 + vs * s**2).sum(axis=-1)


def observables(modes, bins, sys="raw", stat="joint"):
    idx = np.concatenate([np.arange(10 * m, 10 * m + bins) for m in modes])
    y = Y.ravel()[idx]
    e = S_Y.ravel()[idx]
    u = S_SYST.ravel()[idx]
    rho = SYST[np.ix_(idx, idx)]
    if sys == "clip":
        val, vec = np.linalg.eigh(rho)
        rho = corr((vec * np.maximum(val, 0)) @ vec.T)
    if sys == "diag":
        rho = np.eye(len(idx))
    if sys == "none":
        rho = np.zeros_like(rho)
    stats = {
        "joint": STAT,
        "single": block_diag(*DATA["stat_single"]),
        "rebuilt": block_diag(*corr(UNFOLDED_COV)),
    }[stat]
    cov = stats[np.ix_(idx, idx)] * np.outer(e, e) + rho * np.outer(u, u)
    return y, cov


def profile(model, modes=ELEC, bins=9, order=48, match="q2", sys="raw", stat="joint"):
    """Whiten data and lattice residuals, profiling independent linear normalizations."""
    g = grid(modes, bins, order, match)
    y, cov = observables(modes, bins, sys, stat)
    lat = np.linalg.cholesky(model.cov)
    L = np.linalg.cholesky(cov)
    data = np.linalg.solve(L, y)
    design = np.repeat(np.eye(len(modes)), bins, axis=0)

    def residual(z):
        v = widths(model, model.mu + lat @ z, g)
        X = np.linalg.solve(L, design * v[:, None])
        scale = np.linalg.lstsq(X, data, rcond=None)[0]
        assert min(scale) > 0
        return np.r_[data - X @ scale, z]

    start = np.zeros(len(model.mu))
    fit = least_squares(residual, start, ftol=1.0e-12, xtol=1.0e-12)
    assert fit.success
    dof = y.size - len(modes)
    obj_exp = float(fit.fun[: y.size] @ fit.fun[: y.size])
    obj_lat = float(fit.x @ fit.x)
    total = obj_exp + obj_lat
    return np.array(
        [dof, obj_exp, obj_lat, total, chi2.sf(total, dof), np.sum(residual(start) ** 2)]
    )


def run():
    print("scenario / lattice | dof, chi2_exp, chi2_lat, chi2_total, nominal p, fixed-shape chi2")
    for name, kwargs in [
        ("electrons 9+9", {}),
        ("D0e 1-9", {"modes": (0,)}),
        ("D+e 1-9", {"modes": (2,)}),
        ("D0e 1-10", {"modes": (0,), "bins": 10}),
        ("electrons 1-7", {"bins": 7}),
        ("electrons A.2 stat", {"stat": "single"}),
        ("electrons rebuilt stat", {"stat": "rebuilt"}),
        ("electrons PSD syst", {"sys": "clip"}),
        ("electrons diagonal syst", {"sys": "diag"}),
        ("electrons stat only", {"sys": "none"}),
        ("electrons scaled 9+9", {"match": "scaled"}),
        ("electrons scaled 10+10", {"bins": 10, "match": "scaled"}),
        ("muons 9+9", {"modes": (1, 3)}),
        ("all 4x9", {"modes": ALL}),
        ("all 4x9 PSD syst", {"modes": ALL, "sys": "clip"}),
        ("all 4x10 scaled", {"modes": ALL, "bins": 10, "match": "scaled"}),
    ]:
        for model in MODELS:
            v = profile(model, **kwargs)
            print(
                f"{name:26} {model.name:10} {v[0]:.0f} {v[1]:8.3f} {v[2]:8.3f} "
                f"{v[3]:8.3f} {v[4]:.6g} {v[5]:8.3f}"
            )


if __name__ == "__main__":
    run()
