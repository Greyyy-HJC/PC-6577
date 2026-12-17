"""Plot extracted A60.24 points and a separate hypothetical D20.48 directional test."""

import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from hypercubic import rows

root = Path(__file__).resolve().parent
obs = rows()["A60.24", "plus"]
checks = json.loads((root / "results.json").read_text())["D20_test"]["checks"]
navy, blue, orange, gray = "#162E42", "#006F90", "#AC4E23", "#506474"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.edgecolor": "#9EAEB7",
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "legend.fontsize": 9,
        "legend.frameon": False,
    }
)
fig, (a, b) = plt.subplots(1, 2, figsize=(10.8, 4.4))
fig.subplots_adjust(left=0.078, right=0.978, bottom=0.21, top=0.86, wspace=0.30)
for ax in [a, b]:
    ax.grid(axis="y", color="#E3E8EC")
    ax.set_axisbelow(True)
    ax.tick_params(length=3)
a.set_title(
    "A60.24   Published vector form factors",
    loc="left",
    fontweight="bold",
    pad=12,
    fontsize=12,
)
for row in obs:
    if row["s_GeV2"] < 2.25:
        continue
    a.vlines(row["s_GeV2"], row["before"], row["after"], color="#A8B7BE", lw=1.3)
for key, fill, c, label in [
    ("before", "white", orange, "Before subtraction"),
    ("after", blue, blue, "After subtraction"),
]:
    data = [r for r in obs if r["s_GeV2"] >= 2.25]
    a.errorbar(
        [r["s_GeV2"] for r in data],
        [r[key] for r in data],
        yerr=[r["err_" + key] for r in data],
        fmt="o",
        ms=5 if key == "after" else 6.4,
        mfc=fill,
        c=c,
        elinewidth=1,
        capsize=2,
        label=label,
    )
a.set(
    xlim=(2.24, 2.705),
    ylim=(1.10, 1.845),
    xlabel=r"$q^2$  (GeV$^2$)",
    ylabel=r"$f_+^{D\pi}$",
)
a.legend(loc="upper left", borderaxespad=0.5)
b.set_title(
    "D20.48   Proposed component test",
    loc="left",
    fontweight="bold",
    pad=12,
    fontsize=12,
)
x = np.array([3 / 11, 1.0, 27 / 11])
b.axhline(1, color=gray, ls=":", lw=1.3)
for check, c in zip(checks, [blue, orange]):
    y = np.array([check["R_small_over_Rdiag"], 1, check["R_large_over_Rdiag"]])
    b.plot(
        x,
        y,
        c=c,
        lw=2,
        marker="o",
        markevery=[0, 2],
        label="%.1f%% direct shift" % (100 * check["target"]),
    )
b.scatter([1], [1], marker="D", s=36, c=navy, zorder=5)
b.set(
    xlim=(0, 2.73),
    ylim=(0.1, 1.52),
    xticks=x,
    xticklabels=["3/11", "1", "27/11"],
    xlabel=r"$q_i^2$ relative to a diagonal component",
    ylabel=r"$(V_i/q_i)/R_{\rm diag}$",
)
b.legend(loc="lower left", borderaxespad=0.6)
fig.text(
    0.078,
    0.037,
    "The two series reuse the same underlying data.",
    fontsize=9,
    color=gray,
)
fig.text(
    0.587,
    0.037,
    "Hypothetical shifts for a 3 : 1 : 1 momentum.",
    fontsize=9,
    color=gray,
)
fig.savefig(root / "directions.png", dpi=160)
