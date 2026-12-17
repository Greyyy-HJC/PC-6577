"""Independent fits to four BESIII spectra. No lattice shape enters the likelihood."""

import json
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "experiment"))
from shape import ALL, KIN, ML, TMAX, TP, grid, observables  # noqa: E402
from shape import MODELS as MODELS  # noqa: E402

Q0 = (KIN[0][0] - KIN[0][1]) ** 2
M = np.repeat(np.arange(4), 10)
I = np.tile(np.arange(10), 4)
TAKE = (M < 2) | (I < 9)
M, I = M[TAKE], I[TAKE]
MU = np.where(M % 2 == 1)[0]
RATES = np.arange(len(M))
BIN = np.r_[I, I[MU]]
ALL_ROWS = np.arange(len(BIN))
POLES = (1 / 2.00685**2, 1 / 2.30**2)


def read_data(sys="clip", rho=0.0):
    y, V = observables(ALL, 10, sys=sys)
    y, V = y[TAKE], V[np.ix_(TAKE, TAKE)]
    data = json.loads((ROOT / "afb.json").read_text())
    a, e, u = np.array(data["table7"]).transpose(2, 0, 1)
    A = block_diag(
        *[
            data["stat"][i] * np.outer(e[i], e[i]) + data["syst"][i] * np.outer(u[i], u[i])
            for i in (1, 3)
        ]
    )[:19, :19]
    cross = rho * np.linalg.cholesky(V)[:, MU] @ np.linalg.cholesky(A).T
    return np.r_[y, a[[1, 3]].ravel()[:19]], np.block([[V, cross], [cross.T, A]])


def kinematics(order=64, match="q2"):
    return np.concatenate([grid((m,), 10 if m < 2 else 9, order, match) for m in ALL], axis=1)


def xmap(t):
    def v(s):
        return (np.sqrt(TP) - np.sqrt(TP - s)) / (np.sqrt(TP) + np.sqrt(TP - s))

    return v(np.asarray(t)) / v(TMAX)


@dataclass(frozen=True)
class Family:
    tag: str
    n: int
    k: int
    poles: tuple = POLES
    lfu: bool = False

    @property
    def p(self):
        return self.n + self.k

    @property
    def groups(self):
        return M // 2 if self.lfu else M

    def basis(self, t, j):
        # Polynomial with value 1 at zero over a fixed denominator.
        t = np.asarray(t)
        l = self.n if j == 0 else self.k
        return xmap(t)[..., None] ** np.arange(l + 1) / (1 - self.poles[j] * t[..., None])

    def design(self, t, j):
        b = self.basis(t, j)
        D = np.zeros(b.shape[:-1] + (self.p,))
        sl = slice(0, self.n) if j == 0 else slice(self.n, self.p)
        D[..., sl] = b[..., 1:]
        return b[..., 0], D


BASE = Family("z3s1", 3, 1)
FAMILIES = [
    Family("z2s1", 2, 1),
    BASE,
    Family("z3s2", 3, 2),
    Family("z3s3", 3, 3),
    Family("z4s2", 4, 2),
    Family("z4s3", 4, 3),
    Family("z5s2", 5, 2),
    Family("plain4s2", 4, 2, (0.0, 0.0)),
    Family("plain5s3", 5, 3, (0.0, 0.0)),
    Family("z3s1_LFU", 3, 1, lfu=True),
]


class Integrals:
    def __init__(self, family, g):
        self.family = family
        self.g = g
        self.groups = family.groups
        self.B = np.eye(max(self.groups) + 1)[self.groups]
        # Each predicted partial width is an exact quadratic in the coefficients.
        shape = (len(M), family.p + 1, family.p + 1)
        self.Q = np.zeros(shape)
        shapes = []
        for j in (0, 1):
            h, D = family.design(g[0], j)
            T = np.concatenate([h[..., None], D], axis=-1)
            self.Q += T.transpose(0, 2, 1) @ (g[1 + j][..., None] * T)
            shapes.append(T[MU])
        r = ML[1] ** 2 / g[0][MU]
        w = -np.sqrt(1.5 * r / (1 + r / 2) * g[1][MU] * g[2][MU])
        cross = shapes[0].transpose(0, 2, 1) @ (w[..., None] * shapes[1])
        self.C = (cross + cross.transpose(0, 2, 1)) / 2

    def pred(self, params):
        p = self.family.p
        z = np.r_[1.0, params[:p]]
        a = np.exp(params[p:])[self.groups]
        grad = 2 * (self.Q @ z)
        y = (grad @ z) * a / 2
        J = np.column_stack([grad[:, 1:] * a[:, None], self.B * y[:, None]])
        num = self.C @ z
        den = grad[MU] / 2
        A = (num @ z) / (den @ z)
        dA = 2 * (num - A[:, None] * den) / (den @ z)[:, None]
        J_A = np.column_stack([dA[:, 1:], np.zeros((len(A), self.B.shape[1]))])
        return np.r_[y, A], np.vstack([J, J_A])

    def evaluate(self, s, params, j):
        a, B = self.family.design(s, j)
        return a + B @ params[: self.family.p]


@dataclass
class Solution:
    fit: Integrals
    par: np.ndarray
    cov: np.ndarray
    chi2: float
    dof: int
    rows: np.ndarray

    def estimate(self, s, j):
        p = self.fit.family.p
        _, B = self.fit.family.design(s, j)
        v = self.fit.evaluate(s, self.par, j)
        return v, np.sqrt(np.sum((B @ self.cov[:p, :p]) * B, axis=-1))


def solve(model, y, V, rows=ALL_ROWS, initial=None):
    f = model.family
    W = np.linalg.inv(np.linalg.cholesky(V[np.ix_(rows, rows)]))

    def res(q):
        return W @ (model.pred(q)[0][rows] - y[rows])

    def jac(q):
        return W @ model.pred(q)[1][rows]

    if initial is None:
        start = np.zeros(f.p)
        for j in (0, 1):
            ix = 0 if j == 0 else f.n
            start[ix] = 0.3 if j == 0 else -0.1
        initial = np.r_[start, np.log([6.0, 3.0] if f.lfu else [6.0, 6.0, 3.0, 3.0])]
    answer = least_squares(
        res,
        initial,
        jac=jac,
        x_scale="jac",
        max_nfev=1200,
        ftol=2.0e-10,
        xtol=1.0e-11,
        gtol=1.0e-11,
    )
    assert answer.success and np.linalg.matrix_rank(answer.jac) == len(answer.x)
    u, d, vt = np.linalg.svd(answer.jac, full_matrices=False)
    cov = (vt.T / d**2) @ vt
    return Solution(model, answer.x, cov, 2 * answer.cost, len(rows) - len(answer.x), rows)


def holdout(model, y, V, rows):
    """Conditional Gaussian prediction with first-order fitted-parameter uncertainty."""
    train = np.setdiff1d(ALL_ROWS, rows)
    fit = solve(model, y, V, train)
    p, J = model.pred(fit.par)
    C = V[np.ix_(rows, train)] @ np.linalg.inv(V[np.ix_(train, train)])
    r = y[rows] - p[rows] - C @ (y[train] - p[train])
    B = J[rows] - C @ J[train]
    cov = V[np.ix_(rows, rows)] - C @ V[np.ix_(train, rows)] + B @ fit.cov @ B.T
    return r @ np.linalg.solve(cov, r), fit
