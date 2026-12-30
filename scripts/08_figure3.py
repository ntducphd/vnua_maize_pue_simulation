"""Figure 3. Predicting a hybrid through its parents."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sim"))
import figstyle as fs  # noqa: E402

fs.setup()
D = json.loads((ROOT / "results" / "03_accuracy.json").read_text(encoding="utf-8"))
OUT = ROOT / "figures" / "Figure3_hybrids.png"
TRAIT = 2
CLASSES = ["T2", "T1", "T0"]
COLOUR = {"GCA": fs.GREEN, "A": fs.BLUE, "AD": fs.BLUE}
FILL = {"GCA": fs.GREEN, "A": fs.BLUE, "AD": "none"}

fig, axes = fs.grid(1, 3, 66.0)
fig.subplots_adjust(left=0.068, right=0.968, top=0.78, bottom=0.155, wspace=0.36)

# (a) accuracy by class and model, at the central design
ax = axes[0]
rows = [r for r in D["accuracy_by_class"] if r["trait"] == TRAIT and r["untested_frac"] == 0.25]
offsets = {"GCA": -0.22, "A": 0.0, "AD": 0.22}
for model in ("GCA", "A", "AD"):
    for i, cls in enumerate(CLASSES):
        r = next(x for x in rows if x["model"] == model and x["class"] == cls)
        a = r["acc_gv"]
        x = i + offsets[model]
        if a["mean"] is None:
            ax.plot([x], [0.0], marker="x", ms=4.5, color=fs.GREY, mew=1.2)
            continue
        ax.plot([x, x], [a["lo"], a["hi"]], lw=1.1, color=COLOUR[model], solid_capstyle="butt")
        ax.plot([x], [a["mean"]], marker="o", ms=4.0, color=COLOUR[model],
                markerfacecolor=FILL[model], mew=1.0)
ax.axhline(0.0, lw=0.6, color=fs.GREY, zorder=0)
ax.set_xticks(range(len(CLASSES)))
ax.set_xticklabels(["both", "one", "neither"])
ax.set_xlabel("Parents among the crosses grown")
ax.set_ylabel("Accuracy for the breeding value")
fs.tidy(ax, yticks=[0.0, 0.2, 0.4, 0.6])
ax.spines["bottom"].set_bounds(-0.35, len(CLASSES) - 0.65)
fs.panel(ax, "a", dy=1.13)
fs.simulated(ax, y=0.90)

# (b) realised accuracy against Eq. (4)
ax = axes[1]
xs = np.linspace(0.01, 0.55, 200)
ax.plot(xs, np.sqrt(xs / (1 + xs)), lw=1.2, color=fs.ORANGE, zorder=1)
# the same scale as panel (a), with the segments counted among the crosses
variant = next(v for v in D["equation8"]["variants"]
               if v["scale"] == "breeding value" and v["segments"] == "hybrids")
pts = [(r["x_mean"], r["accuracy_realised"]["mean"]) for r in variant["rows"]
       if r["trait"] == TRAIT and r["accuracy_realised"]["mean"] is not None]
ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=15, marker="o",
           facecolor=fs.BLUE, edgecolor="none", zorder=3)
ax.set_xlabel("$N h^2 / M_e$")
ax.set_ylabel("Accuracy for the breeding value")
fs.tidy(ax, xticks=[0.0, 0.1, 0.2, 0.3, 0.4, 0.5], yticks=[0.0, 0.2, 0.4, 0.6, 0.8])
fs.panel(ax, "b", dy=1.13)
fs.simulated(ax)

# (c) what the markers add over the parental model
ax = axes[2]
labels = []
y = 0
for uf in (0.10, 0.25, 0.40):
    for cls in ("T2", "T1"):
        for contrast, fillc in (("A - GCA", fs.BLUE), ("AD - A", "none")):
            r = next((x for x in D["model_contrasts"] if x["trait"] == TRAIT
                      and x["untested_frac"] == uf and x["class"] == cls
                      and x["contrast"] == contrast), None)
            if r is None or r["mean"] is None:
                continue
            dy = -0.18 if contrast == "A - GCA" else 0.18
            ax.plot([r["lo"], r["hi"]], [y + dy, y + dy], lw=1.1, color=fs.BLUE)
            ax.plot([r["mean"]], [y + dy], marker="o", ms=4.0, color=fs.BLUE,
                    markerfacecolor=fillc, mew=1.0)
        labels.append(f"{int(uf * 100)}%, {cls}")
        y += 1
ax.axvline(0.0, lw=0.6, color=fs.GREY, zorder=0)
ax.set_yticks(range(len(labels)))
ax.set_yticklabels(labels)
ax.invert_yaxis()
ax.set_xlabel("Difference in accuracy")
ax.set_ylabel("Parents not grown, class")
ax.set_xlim(-0.06, 0.155)
fs.tidy(ax, xticks=[-0.05, 0.0, 0.05, 0.10, 0.15])
ax.spines["left"].set_bounds(-0.4, len(labels) - 0.6)
fs.panel(ax, "c", dy=1.13)
fs.simulated(ax, x=0.98, y=0.04)

keys = [
    Line2D([], [], color=fs.GREEN, marker="o", ms=4.0, lw=0, label="parental model"),
    Line2D([], [], color=fs.BLUE, marker="o", ms=4.0, lw=0, label="markers, additive"),
    Line2D([], [], color=fs.BLUE, marker="o", ms=4.0, lw=0, markerfacecolor="none",
           label="markers with dominance"),
    Line2D([], [], color=fs.ORANGE, lw=1.2, label="Eq. (4)"),
    Line2D([], [], color=fs.GREY, marker="x", ms=4.5, lw=0, mew=1.2, label="no ranking"),
]
fig.legend(handles=keys, loc="upper left", bbox_to_anchor=(0.055, 1.0), frameon=False, ncol=3,
           handlelength=1.7, columnspacing=1.4, handletextpad=0.5, labelspacing=0.35)
OUT.parent.mkdir(parents=True, exist_ok=True)
fs.save(fig, OUT)
print("wrote", OUT.name)
