"""Compare the three ETMC current panels and the conditional separation test."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from ward import HBARC, PL, A, E, Y

HERE = Path(__file__).resolve().parent
examples = json.loads((HERE / "ward.json").read_text())["examples"][2:4]
ink = "#15344b"
slate = "#455f72"
green = "#007568"
rust = "#b84724"
plt.rcParams.update(
    {
        "font.size": 10.5,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a9beca",
        "xtick.color": slate,
        "ytick.color": slate,
        "legend.frameon": False,
    }
)
fig, axes = plt.subplots(1, 3, figsize=(12.5, 5.5))
fig.subplots_adjust(left=0.075, right=0.985, top=0.72, bottom=0.29, wspace=0.28)
fig.text(
    0.058,
    0.90,
    "Three currents still allow two different ground states",
    fontsize=19,
    weight="bold",
)
fig.text(
    0.058,
    0.834,
    r"ETMC   /   D20.48 at $T/a=26$     •     One effective $D$-side transition     •     Shared ground Ward coefficient $H=-0.20$",
    fontsize=11,
    color=slate,
)
x = np.linspace(0, 6, 240)
for j, (ax, label) in enumerate(
    zip(axes, ["Scalar density", "Temporal vector current", "Spatial vector current"])
):
    ax.set_title(label, loc="left", weight="bold", fontsize=12, pad=12)
    ax.grid(axis="y", color="#e1e9ed")
    ax.set_axisbelow(True)
    ax.axvspan(-0.15, 2, color="#eaf0f4", zorder=-1)
    ax.errorbar(
        np.arange(7),
        Y[:, j] / PL[j],
        yerr=E[:, j] / PL[j],
        capsize=3,
        fmt="o",
        color=ink,
        ms=4,
        lw=1.3,
        zorder=4,
    )
    for w, col, ls in zip(examples, [green, rust], ["--", "-"]):
        g, h = w["ground"][j], w["suppression_at_midpoint"][j]
        val = (
            np.sqrt(
                (g - h) ** 2 - 2 * g * h * (np.cosh(w["gap_GeV"] * x * A / HBARC) - 1)
            )
            / PL[j]
        )
        ax.plot(
            x,
            val,
            color=col,
            lw=2.1,
            ls=ls,
            label=rf"$G_{{\rm sp}}/P_{{\rm sp}}={w['ground_over_plateau'][2]:.3f}$,   $\Delta={w['gap_GeV']:.3f}$ GeV",
        )
    ax.set_xticks(range(7))
    ax.set_xlim(-0.2, 6.2)
    ax.set_xlabel(r"Midpoint offset $|t/a-13|$")
axes[0].set_ylabel("Magnitude / published plateau")
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(
    handles,
    labels,
    ncol=2,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.096),
    fontsize=10.5,
    handlelength=3.5,
    columnspacing=4,
)
fig.text(
    0.058,
    0.042,
    "Shading shows the original fit window. Error bars are marginal. Both examples use all seven offsets and positive forward and reverse amplitudes.",
    fontsize=9.3,
    color=slate,
)
fig.savefig(HERE / "currents.png", dpi=145)
plt.close(fig)
