"""PC-6577 pilot comparison. Python 3. Standard library only, unless --plot.

ETMC: https://arxiv.org/pdf/1706.03017 (37,38,68,69), Tables 6 and 7.
Fermilab Lattice/MILC: https://arxiv.org/pdf/2212.12648 (5.19,5.23,5.24),
Tables X, XII, XIII and XIV. Inputs are rounded as printed.
"""

import csv
import sys
from math import hypot, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
MD, MPI = 1.86483, 0.1349768  # GeV. Common kinematics, FNAL/MILC Table X
TPLUS, QMAX = (MD + MPI) ** 2, (MD - MPI) ** 2
T0 = (MD + MPI) * (sqrt(MD) - sqrt(MPI)) ** 2


def z(q2, origin):
    x, y = sqrt(TPLUS - q2), sqrt(TPLUS - origin)
    return (x - y) / (x + y)


def error(gradient, cov):
    return sqrt(
        sum(x * y * a for x, row in zip(gradient, cov) for y, a in zip(gradient, row))
    )


def etm(q2, vector):
    # (f(0), c, P) submatrices in Table 7. Its column order differs from Table 6.
    if vector:
        c, pole = -1.985, 0.1314
        cov = [
            [0.00125642, 0.00677051, 0.0000287257],
            [0.00677051, 0.120371, 0.00325631],
            [0.0000287257, 0.00325631, 0.000160179],
        ]
    else:
        c, pole = -1.188, 0.0342
        cov = [
            [0.00125642, 0.00718296, 0.0000366997],
            [0.00718296, 0.065669, 0.00173569],
            [0.0000366997, 0.00173569, 0.000148010],
        ]
    x, y = z(q2, T0), z(0, T0)
    u, d = (x - y) * (1 + (x + y) / 2), 1 - pole * q2
    mean = (0.6117 + c * u) / d
    return mean, error([1 / d, u / d, mean * q2 / d], cov)


def fnal(q2, vector):
    # Vector and scalar marginal covariances. No simultaneous fit here.
    if vector:
        mu, sd = [0.6300, -0.610, -0.20, 0.30], [0.0051, 0.099, 0.30, 0.19]
        corr = [
            [1, 0.5670, 0.5189, -0.2018],
            [0.5670, 1, 0.8912, -0.2826],
            [0.5189, 0.8912, 1, -0.1482],
            [-0.2018, -0.2826, -0.1482, 1],
        ]
        pole = 2.00685
    else:
        mu, sd = [0.6300, 0.330, -0.31, -1.90], [0.0051, 0.051, 0.25, 0.39]
        corr = [
            [1, 0.7547, 0.3473, 0.0861],
            [0.7547, 1, 0.8277, 0.6066],
            [0.3473, 0.8277, 1, 0.9442],
            [0.0861, 0.6066, 0.9442, 1],
        ]
        pole = 2.300
    x, d = z(q2, 0), 1 - q2 / pole**2
    g = [(x**n - ((-1) ** n * n * x**4 / 4 if vector else 0)) / d for n in range(4)]
    return sum(a * b for a, b in zip(mu, g)), error(
        [a * b for a, b in zip(sd, g)], corr
    )


def evaluate(q2):
    row = [q2]
    for vector in [True, False]:
        a, da = etm(q2, vector)
        b, db = fnal(q2, vector)
        row.extend([a, da, b, db, (b - a) / hypot(da, db)])
    return row


def plot(rows):
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.ticker import MultipleLocator

    data = np.array(rows).T
    q = data[0]
    navy, green, rust = "#1b3144", "#00766b", "#be4d2b"
    plt.rcParams.update(
        {
            "text.color": navy,
            "axes.labelcolor": navy,
            "xtick.color": navy,
            "ytick.color": navy,
            "font.size": 11,
            "mathtext.fontset": "dejavusans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b6c8d2",
        }
    )
    fig, axes = plt.subplots(
        1, 2, figsize=(11.6, 5.35), gridspec_kw={"width_ratios": [1.15, 1]}
    )
    fig.subplots_adjust(left=0.073, right=0.97, top=0.76, bottom=0.225, wspace=0.22)
    fig.text(
        0.073,
        0.916,
        r"$D\rightarrow\pi\ell\nu$  |  Where the lattice fits diverge",
        size=20,
        weight="bold",
    )
    fig.text(
        0.073,
        0.85,
        "PC-6577     /     Published fits evaluated at common meson masses",
        size=11,
        color="#456071",
    )
    a, b = axes
    for ax in axes:
        ax.grid(axis="y", color="#e1e9ed", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.set_xlim(0, 3)
        ax.set_xlabel(r"$q^2$  [GeV$^2$]")
        ax.xaxis.set_major_locator(MultipleLocator(0.5))
        ax.tick_params(length=3)
    for idx, color, name in [(3, green, "FNAL/MILC"), (1, rust, "ETMC")]:
        y, s = data[idx : idx + 2]
        a.plot(q, y, color=color, lw=2.4, label=name)
        a.fill_between(q, y - s, y + s, color=color, alpha=0.17, linewidth=0)
    a.set_ylabel(r"Vector form factor  $f_+(q^2)$")
    a.set_ylim(0.45, 3.4)
    b.plot(q, data[5], color=navy, lw=2.4, label=r"$f_+$")
    b.plot(q, data[10], color="#77559b", lw=2.4, ls="--", label=r"$f_0$")
    b.set_ylabel("Pointwise difference / combined error")
    b.set_ylim(0, 10)
    for ax in axes:
        ax.legend(frameon=False, loc="upper left", fontsize=11)
    fig.text(
        0.073,
        0.07,
        "Bands show propagated parameter errors. The two calculations are treated as independent. Points along each curve are correlated.",
        fontsize=9,
        color="#456071",
    )
    fig.text(
        0.073,
        0.03,
        "ETMC, arXiv:1706.03017, Tables 6–7     •     Fermilab Lattice/MILC, arXiv:2212.12648, Tables X, XII–XIII",
        fontsize=9,
        color="#456071",
    )
    fig.savefig(HERE / "comparison.png", dpi=175)
    plt.close(fig)


def main():
    for model in (fnal, etm):
        assert model(0, True) == model(0, False)
    # Sanity check of the central values against the original endpoint table.
    for model, fp, f0 in [(etm, 2.130, 1.134), (fnal, 3.119, 1.2783)]:
        assert abs(model(QMAX, True)[0] - fp) < 0.01
        assert abs(model(QMAX, False)[0] - f0) < 0.01
    rows = [evaluate(i / 100) for i in range(300)] + [evaluate(QMAX)]
    with (HERE / "comparison.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            ["q2_GeV2"]
            + [
                k + "_" + s
                for k in ("fplus", "fzero")
                for s in (
                    "ETMC",
                    "ETMC_sd",
                    "FNAL_MILC",
                    "FNAL_MILC_sd",
                    "pointwise_pull",
                )
            ]
        )
        writer.writerows([[f"{v:.9g}" for v in row] for row in rows])
    for row in rows[::50]:
        print(" ".join(f"{x:.5f}" for x in row))
    print(
        "First grid q2 with f+ pull above 3:",
        next(row[0] for row in rows if row[5] > 3),
    )
    print(
        "Table XIV direct pulls at q2=0 and maximum:",
        (0.6300 - 0.612) / hypot(0.0051, 0.035),
        (3.119 - 2.130) / hypot(0.057, 0.096),
    )
    if "--plot" in sys.argv:
        plot(rows)


if __name__ == "__main__":
    main()
