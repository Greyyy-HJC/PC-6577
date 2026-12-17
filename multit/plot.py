"""Compare leg dependence using the same plotted ratio observations."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from diagnostic import HERE, RAW, TS, read

out = json.loads((HERE / "results.json").read_text())
fig, ax = plt.subplots(1, 3, figsize=(11.3, 3.95), layout="constrained")
ref = RAW["Vi"]["band"][0] / RAW["S"]["band"][0]
for n, col, marker in zip(
    TS,
    ["#6f68a7", "#dd7524", "#007964", "#408ccb", "#882346"],
    ["o", "s", "^", "D", "v"],
):
    t = np.arange(4, n - 3)
    y = np.array([read("Vi", i, n - i)[0] / read("S", i, n - i)[0] / ref for i in t])
    for a, x in zip(ax, [t, n - t]):
        a.plot(x, y, c=col, marker=marker, ms=4.2, lw=1.35, label=str(n), alpha=0.9)
    mid = out["midpoints"][str(n)]["normalized_to_band"]
    ax[2].plot(n, mid, c=col, marker=marker, ms=7, zorder=3)
ax[2].plot(
    TS,
    [out["midpoints"][str(n)]["normalized_to_band"] for n in TS],
    c="#535b67",
    lw=1.25,
)
ax[2].set_xticks(TS)
ax[2].set_ylim(0.64, 0.85)
ax[2].annotate(
    " +15.2%",
    xy=(15.6, 0.76),
    xytext=(15.2, 0.701),
    ha="center",
    color="#3a4250",
    arrowprops={"arrowstyle": "->", "color": "#3a4250"},
)
ax[2].axhline(out["physical_ratio_S_over_f0"], color="#949096", lw=1.1, ls="--")
ax[2].text(
    12.12, 0.822, "Continuum ratio at matched recoil", fontsize=8.4, color="#484555"
)
for a, label, title in zip(
    ax,
    [r"Pion leg $t/a$", r"$D$ leg $(T-t)/a$", r"Separation $T/a$"],
    ["By pion time", "By $D$ time", "Reflected midpoint"],
):
    a.spines[["top", "right"]].set_visible(False)
    a.grid(color="#e2e5ea", lw=0.7)
    a.set_axisbelow(True)
    a.set_xlabel(label)
    a.set_title(title, loc="left", pad=10, fontsize=12, weight="bold")
    a.tick_params(labelsize=9)
for a in ax[:2]:
    a.set_ylim(0.405, 1.04)
    a.set_xticks(range(4, 14, 2))
ax[0].set_ylabel(r"$(R_\perp/R_0)$ / posterior ratio")
ax[1].legend(
    title=r"$T/a$",
    fontsize=8,
    title_fontsize=9,
    frameon=False,
    loc="upper left",
    ncol=1,
)
fig.savefig(HERE / "legs.png", dpi=165)
