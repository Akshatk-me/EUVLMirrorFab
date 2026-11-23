"""Shared figure style for the study scripts.

One place for the palette and the caption rule, so every figure in the report
looks like it came from the same project.

The categorical hues are used in FIXED slot order and never cycled. The order
is validated for colour-vision deficiency: worst adjacent pair dE 9.2 (deutan),
27.6 (normal vision), against a white surface. Slot 3 (aqua) sits below 3:1
contrast on white, so any figure using three or more series must also carry a
legend or direct labels - colour alone is never the only encoding.
"""

import os
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
INK, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#e3e3e0"
SHADE = "#ebebe8"

# Where figures land, and whether they carry their conditions baked in.
#
# A loose PNG needs its conditions on the image, or it becomes unreadable six
# weeks later - that is the figure discipline in studies/README.md. A figure
# placed in a LaTeX document does NOT, because \caption says the same thing
# directly underneath, and the two collide. So the caption is switchable:
#
#   EUVML_FIGDIR=report/fig EUVML_FIG_CAPTION=0 python studies/01_...
#
# scripts/build_report.sh uses exactly that to produce the document set.
FIGDIR = Path(os.environ.get(
    "EUVML_FIGDIR",
    Path(__file__).resolve().parent.parent / "results" / "figures"))
EMBED_CAPTION = os.environ.get("EUVML_FIG_CAPTION", "1") != "0"
FIGDIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "figure.dpi": 130, "savefig.dpi": 160, "savefig.bbox": "tight",
    "font.size": 9, "axes.labelcolor": INK, "text.color": INK,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.8,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False,
})


def finish(fig, ax, name, caption):
    """Save with a caption below the figure box stating the conditions.

    Placed in FIGURE coordinates and hard-wrapped: matplotlib's wrap=True
    keeps the anchor, so a long caption anchored inside the axes runs across
    the data.
    """
    if hasattr(ax, "__iter__"):
        for a in ax:
            a.set_axisbelow(True)
    else:
        ax.set_axisbelow(True)
    if EMBED_CAPTION:
        fig.text(0.0, -0.01, textwrap.fill(caption, 100), fontsize=7,
                 color=MUTED, va="top", ha="left", transform=fig.transFigure)
    path = FIGDIR / name
    fig.savefig(path)
    plt.close(fig)
    print(f"    wrote results/figures/{name}")
