"""Display the conditional data fit and explicit, poorly constrained endpoint alternatives."""

import matplotlib.pyplot as plt
import numpy as np

from fit import MODELS, Q0, ROOT, xmap


def main():
    navy = "#1b3144"
    teal = "#00766b"
    rust = "#be4d2b"
    purple = "#77559b"
    muted = "#456071"
    plt.rcParams.update(
        {
            "text.color": navy,
            "axes.labelcolor": navy,
            "xtick.color": navy,
            "ytick.color": navy,
            "font.size": 10.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#bccdd6",
        }
    )
    data = np.genfromtxt(ROOT / "band.csv", delimiter=",", names=True)
    data = data[data["q2"] <= Q0 + 1.0e-8]
    t, ref, sd = [data[k] for k in ("q2", "vector_ref", "vector_sd")]
    fig, axes = plt.subplots(1, 2, figsize=(11.75, 5.65), gridspec_kw={"width_ratios": [1.23, 1]})
    fig.subplots_adjust(left=0.078, right=0.97, top=0.744, bottom=0.22, wspace=0.21)
    fig.text(
        0.078,
        0.915,
        r"$D\to\pi\ell\nu$  |  How well do the data determine the shape?",
        fontsize=18.3,
        weight="bold",
    )
    fig.text(
        0.078,
        0.847,
        "BESIII partial widths and muon angular asymmetries. No lattice form factor enters the fit.",
        fontsize=11,
        color=muted,
    )
    a, b = axes
    for ax in axes:
        ax.set_xlabel(r"$q^2$  [GeV$^2$]")
        ax.grid(axis="y", color="#e1e9ed")
        ax.set_axisbelow(True)
    a.set_title("Normalized vector form factor", loc="left", pad=10, size=11.5, weight="bold")
    a.fill_between(
        t, data["vector_low"], data["vector_high"], color="#dbe4ed", label="Model sensitivity range"
    )
    a.fill_between(t, ref - sd, ref + sd, color=navy, alpha=0.18, lw=0)
    a.plot(t, ref, color=navy, lw=2.2, label="Reference fit")
    for m, color, ls in zip(MODELS, (rust, teal), ("--", "-.")):
        a.plot(t, m.factors(t, m.mu)[0] / m.mu[0], ls=ls, lw=1.8, color=color, label=m.name)
    a.set(xlim=(0, Q0), ylim=(0.73, 7.05), ylabel=r"$F_+(q^2)=f_+(q^2)/f_+(0)$")
    a.legend(frameon=False, loc="upper left", fontsize=9.7)
    b.set_title(
        "Two alternatives in the last neutral-D bin", loc="left", pad=10, size=11.5, weight="bold"
    )
    b.axvspan(2.7, Q0, color="#f6f2eb", lw=0)
    delta = 1.5 * (xmap(t) / xmap(Q0)) ** 32
    b.fill_between(t, ref - sd, ref + sd, color=navy, alpha=0.14, lw=0)
    b.plot(t, ref, color=navy, lw=2.25)
    for sign in [-1, 1]:
        b.plot(t, ref + sign * delta, color=purple, ls="--", lw=2.1)
    b.set(xlim=(2.35, Q0), ylim=(2.58, 6.95))
    b.text(2.38, 6.45, "Endpoint shift of ±1.5", size=11, weight="bold", color=purple)
    b.text(2.38, 6.08, "Every fitted observable changes", size=10, color=muted)
    b.text(2.38, 5.78, "by less than 0.30 standard errors.", size=10, color=muted)
    fig.text(
        0.078,
        0.092,
        "Dark band shows local errors for the cubic fit. The wider range spans ten models and their local errors. Neither band bounds every analytic shape.",
        fontsize=9,
        color=muted,
    )
    fig.text(
        0.078,
        0.048,
        "BESIII, arXiv:2607.23945v1, Tables 5 and 7     •     ETMC, arXiv:1706.03017     •     FNAL/MILC, arXiv:2212.12648",
        fontsize=9,
        color=muted,
    )
    fig.savefig(ROOT / "reconstruction.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
