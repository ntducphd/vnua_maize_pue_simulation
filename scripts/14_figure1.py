"""Figure 1. The programme, the terms of Eq. (6), and what each experiment prices.

A workflow figure in four bands: what every experiment simulates, what a cycle of gain is made of,
which experiment prices which term, and what a design of this size settles. Every number is read
from results/numbers.json, so none of them is typed here either.
"""
from __future__ import annotations

import json
import sys
import textwrap
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sim"))
import figstyle as fs  # noqa: E402

fs.setup()
N = json.loads((ROOT / "results" / "numbers.json").read_text(encoding="utf-8"))
OUT = ROOT / "figures" / "Figure1_design.png"


def n(key: str) -> str:
    return N[key]["text"]


def mean(key: str, dp: int = 3) -> str:
    """The mean alone, where the printed form of a key carries its interval as well.

    The interval belongs in the text and in the Supporting Information; a card of this size
    carries the estimate. A minus sign is the true one, as everywhere else in the paper.
    """
    return f"{N[key]['value']:.{dp}f}".replace("-", "\u2212")


W = fs.WIDTH_MM
BAND = "#f1f4f6"          # the surface of a band, below every mark
TINT = "#e7edf2"          # the card inside a band
RULE = "#b9c3cb"
FS, LS, SMALL, LAB = 7.0, 1.30, 6.3, 6.4
LH = FS * LS / 72 * 25.4  # one line of text, in mm

_MEAS = None


def text_mm(s: str, size: float) -> float:
    """The printed width of a line, measured on the renderer that will draw it."""
    global _MEAS
    if _MEAS is None:
        f = plt.figure(figsize=(1, 1))
        _MEAS = (f, f.canvas.get_renderer())
    f, r = _MEAS
    t = f.text(0, 0, s, fontsize=size)
    w = t.get_window_extent(renderer=r).width / f.dpi * 25.4
    t.remove()
    return w


def wrap(s: str, width_mm: float, size: float = FS) -> list[str]:
    for k in range(44, 5, -1):
        lines = textwrap.wrap(s, k)
        if max(text_mm(li, size) for li in lines) <= width_mm:
            return lines
    return textwrap.wrap(s, 5)


# ---------------------------------------------------------------- content
CARDS = [
    ("1", "An image trait, and when to fly", fs.MAGENTA,
     f"{n('e1_entries')} entries over {n('e1_days')} days; correlation (4), plot error (3), "
     "plot layout (2); flights (4), process noise (2)",
     f"{n('e1_trials')} trials, MCSE {n('e1_mcse_a')}",
     f"On shared plots the correlation promises {n('e1_mid_same_naive')} where "
     f"{n('e1_mid_same_realised')} is realised; on separate plots it promises "
     f"{n('e1_mid_sep_naive')}"),
    ("2", "Crosses whose parents were never grown", fs.BLUE,
     f"Parents never grown ({n('e3_untested_levels')}); training size (4), model (3), "
     "class of cross (3), supply (2), founders (2)",
     f"{n('e3_reps')} replicates, MCSE {n('e3_mcse')}",
     f"The second missing parent is what the trial resolves: T2 \u2212 T1 "
     f"{mean('e3_d25_low_a_T2_T1')}, T1 \u2212 T0 {mean('e3_d25_low_a_T1_T0')}"),
    ("3", "What a comparison of two models resolves", fs.GREY,
     f"Plots per cross ({n('e4_plots_levels')}), correlated predictions (3), true "
     "difference (5), parents shared or not (2)",
     f"{n('e4_trials')} trials, MCSE {n('e4_mcse')}",
     f"A test that assumes independent crosses rejects equality at {n('e4_size_r60')} "
     "where 0.05 is nominal"),
    ("4", "Ten cycles against the equation", fs.ORANGE,
     f"{n('e5_candidates')} candidates a pool and {n('e5_testcrosses')} test crosses in "
     f"each of {n('e5_cycles')} cycles",
     f"{n('e5_reps')} replicates, MCSE {n('e5_mcse')}",
     f"Realised gain over the gain Eq. (6) predicts, {n('e5_cum_ratio_mean')} over the "
     "ten cycles together"),
    ("5", "A published programme", fs.GREEN,
     f"{n('e6_pub_crosses')} crosses from {n('e6_pub_dent')} and {n('e6_pub_flint')} lines; "
     "founders (2), training size (7), model (2)",
     f"{n('e6_reps')} replicates, MCSE {n('e6_mcse')}",
     f"Related founders are what the published accuracy needs: T0 "
     f"{n('e6_elite_T0_150_mean')} against {n('e6_pub_T0_150')} published"),
]

TERMS = [("$i$", "intensity: a larger factorial and a season of flights, the flights priced in Experiment 1"),
         ("$\\rho$", "accuracy: an image trait and a marker model, priced in Experiments 1 to 3"),
         ("$\\sigma$", "genetic standard deviation: what selection spends, followed in Experiment 5"),
         ("", "Experiment 4 prices none of the three and asks what evidence the trial can produce")]


# ---------------------------------------------------------------- geometry
X0, X1 = 1.0, W - 1.0
PAD, GAPC = 2.2, 2.0
NC = len(CARDS)
CW = (X1 - X0 - 2 * PAD - (NC - 1) * GAPC) / NC
cx = [X0 + PAD + i * (CW + GAPC) for i in range(NC)]

card_what = [wrap(c[3], CW - 2 * PAD) for c in CARDS]
card_head = [wrap(c[1], CW - 2 * PAD - 4.6, FS) for c in CARDS]
found = [wrap(c[5], CW - 2 * PAD) for c in CARDS]

HA, HB = 19.8, 17.5
HC = 6.6 + 2.2 + max(max(len(h) for h in card_head), 2) * LH + 1.6 \
     + max(len(w) for w in card_what) * LH + 2.4 * LH
HD = 7.4 + max(len(f) for f in found) * LH + 2.0
VG = 6.0
TOP = 1.2
H = TOP + HA + VG + HB + VG + HC + VG + HD + 1.5

fig, ax = fs.figure(H)
fig.subplots_adjust(0, 0, 1, 1)
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")

ya, yb, yc, yd = TOP, TOP + HA + VG, TOP + HA + VG + HB + VG, TOP + HA + VG + HB + VG + HC + VG


def band(y: float, h: float, letter: str, title: str) -> None:
    ax.add_patch(FancyBboxPatch((X0, y), X1 - X0, h, boxstyle="round,pad=0,rounding_size=1.6",
                                fc=BAND, ec="none", zorder=0))
    ax.text(X0 + PAD, y + 3.4, letter, fontsize=fs.PANEL, fontweight="bold", color=fs.INK,
            ha="left", va="center", zorder=5)
    ax.text(X0 + PAD + 4.6, y + 3.4, title, fontsize=FS + 0.6, color=fs.INK, ha="left",
            va="center", zorder=5)


# ---------------------------------------------------------------- a, the programme
band(ya, HA, "a", "The programme every experiment simulates")
px, py = X0 + 6.0, ya + 8.4
for k, lab in enumerate(("Pool A", "Pool B")):
    yy = py + k * 8.4
    ax.text(px, yy + 1.4, lab, fontsize=SMALL, color=fs.INK, ha="left", va="center", zorder=5)
    for j in range(30):                       # one mark for each parent, not a token row
        ax.add_patch(plt.Circle((px + 9.6 + (j % 15) * 1.5, yy + (j // 15) * 1.7 + 0.6), 0.52,
                                fc=fs.GREEN, ec="none", zorder=5))
    ax.text(px + 32.5, yy + 1.4, f"{n('e3_pool')} parents", fontsize=SMALL, color=fs.INK,
            ha="left", va="center", zorder=5)
ax.add_patch(FancyArrowPatch((px + 48.0, py + 6.0), (px + 53.5, py + 6.0), arrowstyle="-|>",
                             mutation_scale=7, lw=0.9, color=fs.INK, shrinkA=0, shrinkB=0, zorder=6))
gx = px + 56.0
for j in range(150):                          # one cell for each cross that is grown
    ax.add_patch(plt.Rectangle((gx + (j % 25) * 1.08, py + (j // 25) * 1.35 + 0.2), 0.86, 1.05,
                               fc="#cfd8de", ec="none", zorder=5))
ax.text(gx, py + 10.6, f"{n('e4_crosses')} crosses, {n('e4_plots_levels')} plots each, "
        "two levels of supply", fontsize=SMALL, color=fs.INK, ha="left", va="top", zorder=5)
ax.add_patch(FancyArrowPatch((gx + 29.0, py + 6.0), (gx + 34.5, py + 6.0), arrowstyle="-|>",
                             mutation_scale=7, lw=0.9, color=fs.INK, shrinkA=0, shrinkB=0, zorder=6))
ax.text(gx + 37.0, py + 0.2, "GENOME", fontsize=LAB, fontweight="bold", color=fs.GREY,
        ha="left", va="top", zorder=5)
ax.text(gx + 37.0, py + 3.4,
        f"{n('e3_chr')} chromosomes, {n('e3_segsites')} segregating\nsites a chromosome, "
        f"{n('e3_qtl')} QTL a chromosome,\n{n('e3_snp_total')} markers",
        fontsize=SMALL, color=fs.INK, ha="left", va="top", linespacing=LS, zorder=5)

# ---------------------------------------------------------------- b, the terms of Eq. (6)
band(yb, HB, "b", "What one cycle of gain is made of")
ax.text(X0 + 7.0, yb + 10.4,
        "$\\Delta G = i_A\\,\\rho_A\\,\\sigma_A + i_B\\,\\rho_B\\,\\sigma_B$",
        fontsize=10.5, color=fs.INK, ha="left", va="center", zorder=5)
ax.text(X0 + 7.0, yb + 14.6, "Eq. (6)", fontsize=LAB, color=fs.GREY, ha="left", va="center",
        zorder=5)
tx = X0 + 62.0
for k, (sym, what) in enumerate(TERMS):
    yy = yb + 6.2 + k * 3.1
    if sym:
        ax.text(tx, yy, sym, fontsize=FS + 0.6, color=fs.INK, ha="left", va="center", zorder=5)
    if text_mm(what, SMALL) > X1 - PAD - (tx + 3.6):      # a line that would run off the page
        raise SystemExit(f"band b: this line is too long for the width: {what!r}")
    ax.text(tx + 3.6, yy, what, fontsize=SMALL, color=(fs.INK if sym else fs.GREY), ha="left",
            va="center", zorder=5)

# ---------------------------------------------------------------- c, the experiments
band(yc, HC, "c", "What each experiment prices")
CTOP = yc + 6.6
for i, (num, title, col, what, reps, _f) in enumerate(CARDS):
    x = cx[i]
    ax.add_patch(FancyBboxPatch((x, CTOP), CW, HC - (CTOP - yc) - 1.4,
                                boxstyle="round,pad=0,rounding_size=1.2", fc=TINT, ec="none",
                                zorder=2))
    ax.plot([x, x + CW], [CTOP, CTOP], color=col, lw=1.6, solid_capstyle="butt", zorder=4)
    cyc = CTOP + PAD + 1.7
    ax.add_patch(plt.Circle((x + PAD + 1.7, cyc), 1.7, fc=col, ec="none", zorder=5))
    ax.text(x + PAD + 1.7, cyc, num, fontsize=5.6, color="white", fontweight="bold", ha="center",
            va="center", zorder=6)
    ax.text(x + PAD + 4.6, cyc - 1.4, "\n".join(card_head[i]), fontsize=FS, fontweight="bold",
            color=fs.INK, ha="left", va="top", linespacing=LS, zorder=5)
    ytxt = cyc - 1.4 + max(max(len(h) for h in card_head), 2) * LH + 1.6
    ax.text(x + PAD, ytxt, "\n".join(card_what[i]), fontsize=FS, color=fs.INK, ha="left",
            va="top", linespacing=LS, zorder=5)
    ax.text(x + PAD, yc + HC - 3.0, reps, fontsize=SMALL, color=fs.GREY, ha="left", va="bottom",
            zorder=5)

# ---------------------------------------------------------------- d, what it settles
band(yd, HD, "d", "What a design of this size settles")
for i, (_num, _t, col, _w, _r, finding) in enumerate(CARDS):
    x = cx[i]
    ax.plot([x, x + CW], [yd + 7.4, yd + 7.4], color=col, lw=1.0, solid_capstyle="butt", zorder=4)
    ax.text(x, yd + 7.4 + PAD * 0.8, "\n".join(found[i]), fontsize=FS, color=fs.INK, ha="left",
            va="top", linespacing=LS, zorder=5)
for i in range(NC):
    ax.add_patch(FancyArrowPatch((cx[i] + CW / 2, yd - VG + 0.8), (cx[i] + CW / 2, yd - 0.8),
                                 arrowstyle="-|>", mutation_scale=6, lw=0.7, color=RULE,
                                 shrinkA=0, shrinkB=0, zorder=6))
ax.text(X1 - PAD, yd + HD - 1.6, "Simulated", fontsize=SMALL, color=fs.GREY, ha="right",
        va="bottom", zorder=5)

OUT.parent.mkdir(parents=True, exist_ok=True)
fs.save(fig, OUT)
print("wrote", OUT.name)
