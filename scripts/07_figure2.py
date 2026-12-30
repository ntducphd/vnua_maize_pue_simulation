"""Figure 2. An image as an indirect measurement of yield."""
from __future__ import annotations

import json
import sys
from pathlib import Path

from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sim"))
import figstyle as fs  # noqa: E402

fs.setup()
D = json.loads((ROOT / "results" / "01_indirect.json").read_text(encoding="utf-8"))
A = D["part_a_shared_error"]["rows"]
B = D["part_b_flights"]["rows"]
OUT = ROOT / "figures" / "Figure2_indirect.png"

fig, axes = fs.grid(1, 3, 70.0)
fig.subplots_adjust(left=0.068, right=0.995, top=0.755, bottom=0.145, wspace=0.33)

# (a) the two parts of the correlation between an image feature and yield
ax = axes[0]
for re, alpha in ((0.6, 1.0), (0.3, 0.72), (0.0, 0.45)):
    rows = sorted([r for r in A if r["r_e"] == re and r["same_plot"]], key=lambda r: r["r_g"])
    ax.plot([r["r_g"] for r in rows], [r["r_xy_observed"] for r in rows],
            marker="o", ms=3.4, lw=1.1, color=fs.MAGENTA, alpha=alpha)
    ax.text(0.695, rows[-1]["r_xy_observed"] + 0.016, f"$r_e$ = {re:g}", fontsize=fs.SMALL,
            color=fs.GREY, ha="right", va="bottom")
rows = sorted([r for r in A if r["r_e"] == 0.6 and not r["same_plot"]], key=lambda r: r["r_g"])
ax.plot([r["r_g"] for r in rows], [r["r_xy_observed"] for r in rows], marker="s", ms=3.4, lw=1.1,
        ls="--", color=fs.MAGENTA, markerfacecolor="none")
ax.set_xlabel("Genetic correlation $r_g$")
ax.set_ylabel("Correlation of image with yield")
fs.tidy(ax, xticks=[0.0, 0.3, 0.5, 0.7], yticks=[0.0, 0.2, 0.4, 0.6])
fs.panel(ax, "a", dy=1.13)
fs.simulated(ax)

# (b) realised correlated response against the two predictions
ax = axes[1]
same = [r for r in A if r["same_plot"]]
ax.plot([0, 1.0], [0, 1.0], lw=0.8, color=fs.GREY, zorder=1)
ax.scatter([r["ratio_equation7"] for r in same], [r["ratio_realised"] for r in same],
           s=17, facecolor=fs.ORANGE, edgecolor="none", zorder=3)
ax.scatter([r["ratio_from_phenotypic_r"] for r in same], [r["ratio_realised"] for r in same],
           s=17, facecolor="none", edgecolor=fs.MAGENTA, linewidth=0.9, zorder=2)
ax.set_xlabel("Predicted relative response")
ax.set_ylabel("Realised relative response")
fs.tidy(ax, xticks=[0.0, 0.25, 0.5, 0.75, 1.0], yticks=[0.0, 0.25, 0.5, 0.75, 1.0])
fs.panel(ax, "b", dy=1.13)
fs.simulated(ax)

# (c) what a campaign adds to the image of its own last date, at the smaller image error
ax = axes[2]
reps = D["settings"]["reps_part_b"] ** 0.5
for sc, style in ((0.05, "-"), (0.15, "--")):
    rows = sorted([r for r in B if r["sigma_C"] == sc and r["sigma_obs"] == 0.01],
                  key=lambda r: r["flights"])
    x = [r["flights"] for r in rows]
    for col, sd, mark, fill in (("acc_breeding_value", "acc_breeding_value_sd", "o", True),
                                ("acc_index", "acc_index_sd", "^", False),
                                ("acc_index_with_late_image", "acc_index_with_late_image_sd",
                                 "s", True)):
        ax.errorbar(x, [r[col] for r in rows], yerr=[r[sd] / reps for r in rows],
                    fmt=style, marker=mark, ms=3.4, lw=1.1, color=fs.MAGENTA,
                    markerfacecolor=fs.MAGENTA if fill else "none",
                    elinewidth=0.8, capsize=1.6, capthick=0.8)
ax.set_xlabel("Flights in the season")
ax.set_ylabel("Accuracy for the breeding value")
fs.tidy(ax, xticks=[1, 3, 5, 8], yticks=[0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
fs.panel(ax, "c", dy=1.13)
fs.simulated(ax)

keys = [
    Line2D([], [], color=fs.MAGENTA, marker="o", ms=3.4, lw=1.1, label="image and yield on one plot"),
    Line2D([], [], color=fs.MAGENTA, marker="s", ms=3.4, lw=1.1, ls="--", markerfacecolor="none",
           label="on separate plots"),
    Line2D([], [], color=fs.ORANGE, marker="o", ms=4.0, lw=0, label="Eq. (2) from $r_g$"),
    Line2D([], [], color=fs.MAGENTA, marker="o", ms=4.0, lw=0, markerfacecolor="none",
           label="Eq. (2) from the phenotypic correlation"),
    Line2D([], [], color=fs.MAGENTA, marker="o", ms=3.4, lw=1.1, label="cover on the last date"),
    Line2D([], [], color=fs.MAGENTA, marker="^", ms=3.6, lw=1.1, markerfacecolor="none",
           label="rate with ceiling"),
    Line2D([], [], color=fs.MAGENTA, marker="s", ms=3.4, lw=1.1,
           label="rate, ceiling and the last date"),
    Line2D([], [], color=fs.INK, lw=1.1, ls="--", label="process noise 0.15"),
]
fig.legend(handles=keys, loc="upper left", bbox_to_anchor=(0.055, 1.0), frameon=False, ncol=3,
           handlelength=1.7, columnspacing=1.4, handletextpad=0.5, labelspacing=0.35)
OUT.parent.mkdir(parents=True, exist_ok=True)
fs.save(fig, OUT)
print("wrote", OUT.name)
