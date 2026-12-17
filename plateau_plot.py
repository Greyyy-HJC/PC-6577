"""Visualize conditional time dependence and the additional-separation test."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from plateau import HBARC, A
from spectrum import ERR, P, Y

base = Path(__file__).resolve().parent
report = json.loads((base / "spectrum.json").read_text())
ink, muted, green, orange = "#142e43", "#476379", "#00756e", "#bd4b27"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#bacbd3",
        "xtick.color": muted,
        "ytick.color": muted,
    }
)
fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.6))
fig.subplots_adjust(left=0.083, right=0.975, top=0.72, bottom=0.225, wspace=0.30)
fig.text(
    0.067,
    0.91,
    "Two ground-state amplitudes fit the same time dependence",
    weight="bold",
    fontsize=18,
)
fig.text(
    0.067,
    0.846,
    r"ETMC  |  $D\rightarrow\pi$ on D20.48     •     $m_\pi\simeq254$ MeV     •     $T=26a\simeq1.61$ fm     •     Opposite meson momenta",
    color=muted,
)
a, b = axes
for ax in axes:
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce7ec")
    ax.tick_params(length=3)
for ax, name in zip(
    axes, ["A    Existing separation", "B    Prediction at larger separations"]
):
    ax.set_title(name, loc="left", weight="bold", fontsize=12, pad=10)
a.axvspan(-0.05, 2, facecolor="#dce7ec", alpha=0.54)
a.text(0.06, 0.06, "Fit window", color=muted, transform=a.transAxes, fontsize=9)
a.errorbar(
    np.arange(7),
    Y / P,
    yerr=ERR / P,
    fmt="o",
    ms=4.8,
    capsize=4,
    color=ink,
    lw=1.2,
    zorder=4,
)
k = np.linspace(0, 6, 201)
d = np.linspace(0, 0.65, 201)
for w, col, ls in zip(report["witnesses"], [orange, green], ["-", "--"]):
    g, amp, gap = [w[u] for u in ("G", "amplitude", "gap")]
    a.plot(k, (g - amp * np.cosh(k * A * gap / HBARC)) / P, color=col, lw=2.5, ls=ls)
    y = 100 * amp * (1 - np.exp(-gap * d / (2 * HBARC))) / (g - amp)
    b.plot(
        d,
        y,
        color=col,
        lw=2.5,
        ls=ls,
        label=rf"$G/P={g / P:.3f}$,   $\Delta={gap:.3f}$ GeV",
    )
    m = 100 * w["midpoint_change_extra_04fm"]
    b.scatter(0.4, m, s=34, facecolor=col, edgecolor="white", lw=0.7, zorder=4)
    b.annotate(
        f"+{m:.1f}%",
        (0.4, m),
        xytext=(8, -11 if col == orange else -13),
        textcoords="offset points",
        color=col,
        size=10,
        weight="bold",
    )
a.set(
    xlim=(-0.2, 6.23),
    ylim=(0.65, 1.165),
    xticks=range(7),
    xlabel=r"Distance from midpoint  $|t/a-13|$",
    ylabel=r"Spatial matrix element  $|V_{\rm sp}|/P$",
)
b.set(
    xlim=(0, 0.65),
    ylim=(0, 33),
    xlabel=r"Increase in source–sink separation  $\delta T$  [fm]",
    ylabel="Increase in midpoint amplitude  [%]",
)
b.axvline(0.4, color="#8fa7b6", ls=":", lw=1.1, zorder=1)
b.legend(frameon=False, loc="upper left", fontsize=10)
fig.text(
    0.067,
    0.076,
    r"$P$ is the published plateau magnitude. Points show one side of a symmetric time series and the displayed marginal errors.",
    size=9.6,
    color=muted,
)
fig.text(
    0.067,
    0.035,
    "Both curves use a single effective gap. The predicted changes are conditional on that model. Source data come from ETMC, arXiv:1706.03017v4, Fig. 1.",
    size=9.5,
    color=muted,
)
fig.savefig(base / "plateau.png", dpi=165)
