"""Shared look, and the provenance stamp every figure carries.

One place for the rcParams so the figures read as one set, and one place for
the stamp, which is the part that matters: a figure that does not say which
campaign produced it is the failure mode this arrangement exists to prevent.
The stamp is small and grey and sits outside the axes, so it survives being
dropped into the manuscript and is trivial to switch off for a final submission
if a journal objects (``stamp=False``).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

#: Qualitative colours, in the order arms and categories should take them.
#: Colour-vision safe, and distinguishable in greyscale by lightness order.
PALETTE = ["#3b6ea5", "#d1802f", "#5c9a5c", "#a4526e", "#7a6ba8", "#8a8a8a"]


def use() -> None:
    mpl.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.5,
        "legend.frameon": False,
        "axes.prop_cycle": mpl.cycler(color=PALETTE),
    })


def stamp(fig, art, stages=("corpus", "fit")) -> None:
    """Write the artifact path and the fingerprints of ``stages`` under the figure."""
    fps = art.fingerprints()
    parts = [f"{s}:{fps[s]}" for s in stages if s in fps]
    fig.text(0.0, -0.02, f"{art.root.name}  " + "  ".join(parts),
             fontsize=5, color="#999999", ha="left", va="top")


def save(fig, path: Path, art=None, stages=("corpus", "fit")) -> None:
    if art is not None:
        stamp(fig, art, stages)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    print(f"  -> {path}")
