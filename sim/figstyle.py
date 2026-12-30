"""Figure style for R10, the same rules the review's figures were drawn on.

Width is the printed width, so the type size set here is the type size on the page. One hue carries
one meaning in every figure. No gridlines, no explanatory sentence inside a panel, a panel carries a
bold lowercase letter and nothing else, and an axis stops at its last tick.
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams

WIDTH_MM = 160.0
MM = 1.0 / 25.4

BLUE = "#1a6fcc"     # a quantity that comes from markers
MAGENTA = "#b5179e"  # a quantity that comes from images
GREEN = "#1b7f5a"    # a quantity that comes from the parents, and the design built on them
ORANGE = "#d95f1e"   # what the equation or the standard calculation expects
GREY = "#8a8f98"     # what the design cannot resolve, and the nominal level
INK = "#2c3742"

BASE = 8.0
SMALL = 7.0
PANEL = 9.0


def setup() -> None:
    rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": BASE,
        "axes.labelsize": BASE,
        "axes.titlesize": BASE,
        "xtick.labelsize": SMALL,
        "ytick.labelsize": SMALL,
        "legend.fontsize": SMALL,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "axes.edgecolor": INK,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.grid": False,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "savefig.dpi": 600,
        "figure.dpi": 150,
    })


def figure(height_mm: float):
    """A figure of the printed width and the given height."""
    return plt.subplots(figsize=(WIDTH_MM * MM, height_mm * MM))


def grid(nrow: int, ncol: int, height_mm: float, **kw):
    return plt.subplots(nrow, ncol, figsize=(WIDTH_MM * MM, height_mm * MM), **kw)


def tidy(ax, xticks=None, yticks=None) -> None:
    """Keep the left and bottom spines only, and stop each at its last tick."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    if xticks is not None:
        ax.set_xticks(xticks)
        ax.spines["bottom"].set_bounds(min(xticks), max(xticks))
    if yticks is not None:
        ax.set_yticks(yticks)
        ax.spines["left"].set_bounds(min(yticks), max(yticks))
    ax.tick_params(length=2.4, pad=2)


def panel(ax, letter: str, dx: float = -0.085, dy: float = 1.06) -> None:
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=PANEL, fontweight="bold",
            va="top", ha="left")


def simulated(ax, x: float = 0.98, y: float = 0.04) -> None:
    """Mark a panel whose data are simulated, inside the panel, where the caption cannot follow."""
    ax.text(x, y, "Simulated", transform=ax.transAxes, fontsize=SMALL, color=GREY,
            ha="right", va="bottom")


def save(fig, path, pdf: bool = True) -> None:
    fig.savefig(path, bbox_inches=None)
    if pdf:
        fig.savefig(str(path).replace(".png", ".pdf"), bbox_inches=None)
    plt.close(fig)
