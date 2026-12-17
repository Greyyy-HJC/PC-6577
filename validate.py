"""Independent numerical and consistency checks of the PC-6577 diagnostics."""

import json
from pathlib import Path

import numpy as np
from compare import MD, MPI, QMAX
from lattice import LE, LF, E, F, basis, currents, etmc, form_factors
from plateau import HBARC, A
from scipy.optimize import minimize
from spectrum import ERR, Y, upper

ROOT = Path(__file__).resolve().parent


def numerical_profile():
    g = basis(QMAX)[1]

    def same_ray(x):
        a = etmc(QMAX, E + LE @ x[:5])
        b = g @ (F + LF @ x[5:])
        return a[0] * b[1] - a[1] * b[0]

    expected = json.loads((ROOT / "lattice.json").read_text())["profile"]["chi2"]
    rng = np.random.default_rng(6577)
    for x0 in [np.zeros(12), *rng.normal(size=(6, 12))]:
        opt = minimize(
            lambda x: x @ x,
            x0,
            jac=lambda x: 2 * x,
            method="SLSQP",
            constraints={"type": "eq", "fun": same_ray},
            options={"ftol": 1e-11, "maxiter": 500},
        )
        assert opt.success and abs(same_ray(opt.x)) < 1e-9
        assert abs(opt.fun - expected) < 1e-7
    print("Seven direct nonlinear constrained fits agree with the ratio profile.")


def checks():
    for s in np.linspace(0.05, QMAX, 30):
        e = (MD**2 + MPI**2 - s) / (2 * MD)
        d = MD - e
        k = (MD**2 - MPI**2) / (2 * MD)
        forward = np.array([[1.0, 1.0], [d / k, (e**2 - MPI**2) / (d * k)]])
        np.testing.assert_allclose(forward @ currents(s), np.eye(2), atol=3e-13)
        h = np.stack([np.imag(etmc(s, E + 1j * 1e-20 * col)) / 1e-20 for col in LE.T])
        np.testing.assert_allclose(h.T @ h, form_factors(s)[1], atol=1e-15)
    print("Inverted current map and complex-step propagation agree at 30 momenta.")
    report = json.loads((ROOT / "spectrum.json").read_text())
    for w in report["witnesses"]:
        v = w["G"] - w["amplitude"] * np.cosh(w["gap"] * A * np.arange(7) / HBARC)
        assert np.max(abs((v - Y) / ERR)) < 0.30
        np.testing.assert_allclose(v, w["model"], atol=1e-13)
    profiles = json.loads((ROOT / "plateau.json").read_text())["spatial"]["k6"]
    for tag, lohi in profiles.items():
        u = upper(float(tag))
        assert u["saturated"]
        np.testing.assert_allclose(u["G"], lohi[1][0], atol=1e-10)
    print(
        "Both time curves stay within 0.30 displayed errors. The mixture bound matches all eight single-gap linear programs."
    )


if __name__ == "__main__":
    checks()
    numerical_profile()
