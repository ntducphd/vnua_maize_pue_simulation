"""Figure 3. What a trial of hybrids that share parents can resolve."""
from __future__ import annotations

import json
import sys
from pathlib import Path

from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sim"))
import figstyle as fs  # noqa: E402

fs.setup()
D = json.loads((ROOT / "results" / "04_power.json").read_text(encoding="utf-8"))
ROWS = D["rows"]
BLOCK = D["parent_block_test"]
OUT = ROOT / "figures" / "Figure3_power.png"

fig, axes = fs.grid(1, 3, 70.0)
fig.subplots_adjust(left=0.068, right=0.995, top=0.755, bottom=0.145, wspace=0.34)

# (a) power against the margin, with four plots behind each validation value
ax = axes[0]
ALPHAS = {0.30: 0.40, 0.60: 0.68, 0.85: 1.0}


def curve(shared, r23):
    return sorted([(r["margin"], r["rejection_rate"]) for r in ROWS
                   if r["plots"] == 4 and r["r23_target"] == r23
                   and r["shared_parents"] is shared and r["rejection_rate"] is not None])


for r23, alpha in ALPHAS.items():
    pts = curve(True, r23)
    ax.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", ms=3.0, lw=1.1,
            color=fs.GREEN, alpha=alpha)
    if r23 == 0.85:
        anchor = next(q for q in pts if abs(q[0] - 0.10) < 1e-9)
        ax.annotate("$r$ = 0.85", anchor, textcoords="offset points", xytext=(-3, 5),
                    fontsize=fs.SMALL, color=fs.GREEN, ha="right", va="bottom")
pts = curve(False, 0.60)
ax.plot([p[0] for p in pts], [p[1] for p in pts], "--", marker="o", ms=3.0, lw=1.1,
        color=fs.ORANGE, markerfacecolor="none", alpha=0.68)
# the test the paper recommends, on the same crosses and the same margins
blk = sorted([(b["margin"], b["rejection_two_way_jackknife"]) for b in BLOCK
              if b["shared_parents"]])
ax.plot([p[0] for p in blk], [p[1] for p in blk], ":", marker="s", ms=3.2, lw=1.1,
        color=fs.GREEN, markerfacecolor="none", alpha=0.68)
ax.axhline(0.80, lw=0.6, color=fs.GREY, zorder=0)
ax.set_xlim(-0.015, 0.345)
ax.set_xlabel("True difference in accuracy")
ax.set_ylabel("Power")
fs.tidy(ax, xticks=[0.0, 0.10, 0.20, 0.30], yticks=[0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
fs.panel(ax, "a", dy=1.13)
ax.text(0.02, 0.93, "Simulated", transform=ax.transAxes, fontsize=fs.SMALL, color=fs.GREY,
        ha="left", va="bottom")

# (b) how often each test rejects when the two models are equally good
ax = axes[1]
tests = [("rejection_williams", "o", "se_williams"),
         ("rejection_two_way_jackknife", "s", "se_two_way"),
         ("rejection_one_way_jackknife", "^", "se_one_way")]
for i, (key, marker, sekey) in enumerate(tests):
    for shared, colour in ((True, fs.GREEN), (False, fs.ORANGE)):
        r = next(x for x in BLOCK if x["margin"] == 0.0 and x["shared_parents"] is shared)
        x = i + (-0.16 if shared else 0.16)
        face = colour if shared else "none"
        ax.plot([x], [r[key]], marker=marker, ms=4.2, color=colour, markerfacecolor=face, mew=1.0)
        se = r[sekey]
        ax.plot([x, x], [max(r[key] - 1.96 * se, 0.0), r[key] + 1.96 * se], lw=1.0, color=colour)
ax.axhline(0.05, lw=0.8, color=fs.GREY, zorder=0)
ax.set_xticks(range(3))
ax.set_xticklabels(["Williams", "two-way", "one-way"])
ax.set_xlabel("Test applied")
ax.set_ylabel("Rejections when the models are equal")
ax.set_ylim(-0.004, 0.152)
fs.tidy(ax, yticks=[0.0, 0.05, 0.10, 0.15])
ax.spines["bottom"].set_bounds(-0.35, 2.35)
fs.panel(ax, "b", dy=1.13)
fs.simulated(ax, y=0.93)

# (c) the hybrids the test actually has
ax = axes[2]
for plots, xpos in ((1, 0), (4, 1)):
    for shared, colour, face in ((True, fs.GREEN, fs.GREEN), (False, fs.ORANGE, "none")):
        vals = [r["effective_hybrids"] for r in ROWS
                if r["plots"] == plots and r["shared_parents"] is shared
                and r["effective_hybrids"] is not None]
        x = xpos + (-0.16 if shared else 0.16)
        ax.plot([x] * len(vals), vals, marker="o", ms=3.0, lw=0, color=colour,
                markerfacecolor=face, alpha=0.75)
ax.axhline(150, lw=0.8, color=fs.GREY, zorder=0)
ax.set_xticks([0, 1])
ax.set_xticklabels(["1", "4"])
ax.set_xlabel("Plots behind one validation value")
ax.set_xlim(-0.45, 1.45)
ax.set_ylabel("Crosses the test behaves as if it had")
fs.tidy(ax, yticks=[90, 110, 130, 150, 170])
ax.spines["bottom"].set_bounds(-0.35, 1.35)
fs.panel(ax, "c", dy=1.13)
ax.text(0.02, 0.93, "Simulated", transform=ax.transAxes, fontsize=fs.SMALL, color=fs.GREY,
        ha="left", va="bottom")

keys = [
    Line2D([], [], color=fs.GREEN, marker="o", ms=3.6, lw=1.1, label="crosses share parents"),
    Line2D([], [], color=fs.GREEN, marker="s", ms=3.6, lw=1.1, ls=":", markerfacecolor="none",
           alpha=0.68, label="two-way jackknife over parents"),
    Line2D([], [], color=fs.ORANGE, marker="o", ms=3.6, lw=1.1, ls="--", markerfacecolor="none",
           label="unrelated crosses, as the standard calculation assumes"),
    Line2D([], [], color=fs.GREEN, lw=1.1, alpha=0.40,
           label="paler: predictions less alike ($r$ 0.30, 0.60, 0.85)"),
    Line2D([], [], color=fs.GREY, lw=0.8, label="nominal level, and 150 crosses"),
]
fig.legend(handles=keys, loc="upper left", bbox_to_anchor=(0.055, 1.0), frameon=False, ncol=2,
           fontsize=fs.SMALL,
           handlelength=1.9, columnspacing=1.6, handletextpad=0.5, labelspacing=0.35)
OUT.parent.mkdir(parents=True, exist_ok=True)
fs.save(fig, OUT)
print("wrote", OUT.name)
