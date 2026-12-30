"""Figure 5. Ten cycles of selection against the gain the breeder's equation predicts."""
from __future__ import annotations

import json
import sys
from pathlib import Path

from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sim"))
import figstyle as fs  # noqa: E402

fs.setup()
D = json.loads((ROOT / "results" / "06_gain.json").read_text(encoding="utf-8"))
C = D["per_cycle"]
OUT = ROOT / "figures" / "Figure5_gain.png"
x = [r["cycle"] for r in C]

fig, axes = fs.grid(1, 3, 62.0)
fig.subplots_adjust(left=0.068, right=0.995, top=0.80, bottom=0.165, wspace=0.33)

# (a) gain per cycle, realised and predicted
ax = axes[0]
ax.fill_between(x, [r["gain_realised_lo"] for r in C], [r["gain_realised_hi"] for r in C],
                color=fs.BLUE, alpha=0.16, lw=0)
ax.plot(x, [r["gain_realised"] for r in C], marker="o", ms=3.2, lw=1.1, color=fs.BLUE)
ax.plot(x, [r["gain_equation9"] for r in C], "--", marker="o", ms=3.2, lw=1.1, color=fs.ORANGE,
        markerfacecolor="none")
ax.set_xlabel("Cycle")
ax.set_ylabel("Gain in the reference crosses")
fs.tidy(ax, xticks=[1, 4, 7, 10])
fs.panel(ax, "a", dy=1.13)
fs.simulated(ax, x=0.98, y=0.90)

# (b) realised gain as a share of what the equation predicts
ax = axes[1]
ax.axhline(1.0, lw=0.8, color=fs.GREY, zorder=0)
ax.fill_between(x, [r["ratio_lo"] for r in C], [r["ratio_hi"] for r in C],
                color=fs.BLUE, alpha=0.16, lw=0)
ax.plot(x, [r["ratio_realised_to_equation9"] for r in C], marker="o", ms=3.2, lw=1.1, color=fs.BLUE)
ax.set_xlabel("Cycle")
ax.set_ylabel("Realised gain over predicted gain")
fs.tidy(ax, xticks=[1, 4, 7, 10])
fs.panel(ax, "b", dy=1.13)
fs.simulated(ax, y=0.04)

# (c) the two terms of the equation that move
ax = axes[2]
ax.plot(x, [r["accuracy"] for r in C], marker="o", ms=3.2, lw=1.1, color=fs.BLUE)
ax.plot(x, [r["sd_testcross"] for r in C], marker="s", ms=3.2, lw=1.1, color=fs.GREEN,
        markerfacecolor="none")
i = 4
ax.annotate("accuracy", (x[1], C[1]["accuracy"]), textcoords="offset points", xytext=(4, 7),
            fontsize=fs.SMALL, color=fs.BLUE, ha="left")
ax.annotate("genetic SD", (x[i + 2], C[i + 2]["sd_testcross"]), textcoords="offset points",
            xytext=(0, -13), fontsize=fs.SMALL, color=fs.GREEN, ha="center")
ax.set_xlabel("Cycle")
ax.set_ylabel("Accuracy, and SD of test cross value")
ax.set_ylim(0.20, 0.68)
fs.tidy(ax, xticks=[1, 4, 7, 10], yticks=[0.2, 0.3, 0.4, 0.5, 0.6])
fs.panel(ax, "c", dy=1.13)
ax.text(0.02, 0.04, "Simulated", transform=ax.transAxes, fontsize=fs.SMALL, color=fs.GREY,
        ha="left", va="bottom")

keys = [
    Line2D([], [], color=fs.BLUE, marker="o", ms=3.4, lw=1.1, label="realised in the simulation"),
    Line2D([], [], color=fs.ORANGE, marker="o", ms=3.4, lw=1.1, ls="--", markerfacecolor="none",
           label="predicted by Eq. (6)"),
]
fig.legend(handles=keys, loc="upper left", bbox_to_anchor=(0.055, 1.0), frameon=False, ncol=2,
           fontsize=fs.SMALL, handlelength=1.9, columnspacing=1.8, handletextpad=0.5)
OUT.parent.mkdir(parents=True, exist_ok=True)
fs.save(fig, OUT)
print("wrote", OUT.name)
