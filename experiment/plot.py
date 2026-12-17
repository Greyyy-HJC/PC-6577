"""Plot separately normalized bin integrals and the three-group curvature statistic."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

from audit import HERE
from curvature import curvature, derivative, grouped, value_sd
from shape import ELEC, ETM, FNAL, grid, observables, widths

INK = "#1b3144"
TEAL = "#00766b"
RUST = "#be4d2b"
MUTED = "#456071"
SERIES = [("BESIII", INK, "o"), ("ETMC", RUST, "s"), ("FNAL/MILC", TEAL, "D")]


def main():
    plt.rcParams.update(
        {
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "font.size": 10.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b6c8d2",
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.65), gridspec_kw={"width_ratios": [1.4, 1]})
    fig.subplots_adjust(left=0.078, right=0.97, top=0.755, bottom=0.225, wspace=0.28)
    fig.text(
        0.078,
        0.915,
        r"$D\to\pi e\nu$  |  A test of the shape below $2.7\ \mathrm{GeV}^2$",
        weight="bold",
        fontsize=19,
    )
    fig.text(
        0.078,
        0.852,
        "Each spectrum has unit area over nine bins. Both lattice curves use published fit parameters.",
        fontsize=11,
        color=MUTED,
    )
    a, b = axes
    a.set_title(
        r"$D^0\to\pi^- e^+\nu_e$  |  Bin fractions", loc="left", weight="bold", size=11.5, pad=10
    )
    g = grid((0,), 9, 48)
    y, V = observables((0,), 9)

    def fraction(w):
        return w / np.sum(w)

    ref = fraction(widths(FNAL, FNAL.mu, g))
    edges = np.arange(10) * 0.3
    x = (edges[1:] + edges[:-1]) / 2
    for (name, color, marker), model in zip(SERIES, [None, ETM, FNAL]):
        if model is None:
            mu, cov = y, V

            def fn(t, model=model):
                return fraction(t) / ref
        else:
            mu, cov = model.mu, model.cov

            def fn(t, model=model):
                return fraction(widths(model, t, g)) / ref

        val = fn(mu)
        jac = derivative(fn, mu).T
        sd = np.sqrt(np.diag(jac @ cov @ jac.T))
        if model is None:
            a.errorbar(
                x,
                val,
                yerr=sd,
                fmt=marker,
                ms=5.5,
                capsize=3.5,
                lw=1.55,
                color=color,
                label=name,
                zorder=5,
            )
        else:
            a.stairs(val, edges, baseline=None, color=color, lw=2.1, label=name)
            a.stairs(val + sd, edges, baseline=val - sd, color=color, alpha=0.18, fill=True)
    a.set(
        xlim=(0, 2.7),
        ylim=(0.605, 1.138),
        xlabel=r"$q^2$  [GeV$^2$]",
        ylabel="Bin fraction / FNAL/MILC central value",
    )
    a.xaxis.set_major_locator(MultipleLocator(0.3))
    a.yaxis.set_major_locator(MultipleLocator(0.1))
    a.legend(
        handles=[
            Line2D([], [], color=c, marker=m, label=n, ls="none" if i == 0 else "-")
            for i, (n, c, m) in enumerate(SERIES)
        ],
        loc="lower left",
        frameon=False,
        fontsize=10,
    )
    a.grid(axis="y", color="#e1e9ed")
    a.set_axisbelow(True)
    b.set_title(r"Curvature  $K = L H / M^2$", loc="left", weight="bold", size=11.5, pad=10)
    for j, mode in enumerate(ELEC):
        for k, (name, color, mk) in enumerate(SERIES):
            model = [ETM, ETM, FNAL][k]
            obs, cov, theory = grouped(mode, model)
            if k == 0:
                val, sd = value_sd(curvature, obs, cov)
            else:
                val, sd = value_sd(
                    lambda t, theory=theory: curvature(theory(t)), model.mu, model.cov
                )
            b.errorbar(val, 6 - 4 * j - k, xerr=sd, color=color, ms=6, fmt=mk, capsize=3.5, lw=1.8)
        b.text(0.498, 4.97 - 4 * j, [r"$D^0$", r"$D^+$"][j], va="center", size=12, color=INK)
    b.axhline(3, color="#ccd9df", lw=1)
    b.set(xlim=(0.49, 0.69), ylim=(-0.8, 6.82), xlabel=r"$K$  (dimensionless)", yticks=[])
    b.xaxis.set_major_locator(MultipleLocator(0.04))
    b.spines["left"].set_visible(False)
    b.grid(axis="x", color="#e1e9ed")
    b.set_axisbelow(True)
    fig.text(
        0.078,
        0.096,
        r"$L,M,H$ sum bins 1–3, 4–6 and 7–9. Bars and bands show marginal errors after propagation. Bins and lattice predictions across charges are correlated.",
        fontsize=9,
        color=MUTED,
    )
    fig.text(
        0.078,
        0.046,
        "BESIII, arXiv:2607.23945v1, Tables 5 and A.3, A.5–A.6     •     ETMC, arXiv:1706.03017     •     FNAL/MILC, arXiv:2212.12648",
        fontsize=9,
        color=MUTED,
    )
    fig.savefig(HERE / "shape.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    main()
