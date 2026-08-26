"""Figure 2 -- what 21 published studies actually pin down.

    python paper/figures/fig_corpus.py --artifacts DIR

Three panels, because the corpus has three properties a reader needs before any
posterior means anything: how the rows distribute over the treatment arms, how
concentrated they are in a few studies, and what KIND of statement each row is.

The third panel is the one that is easy to leave out and shouldn't be. 88 of the
122 rows are quantiles and 9 are standard deviations; a corpus that is mostly
locations with a handful of spreads can say much more about where patients sit
than about how far apart they are, and that asymmetry is the setup for the width
result. Printing it here means the reader has already seen it.

Fit-independent: everything comes from ``problem/rows.csv`` and the cohort
registry, so this figure is stable across a refit.
"""
from __future__ import annotations

import argparse
import collections
import sys
from pathlib import Path

import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import artifacts as A  # noqa: E402
import figures.style as style  # noqa: E402

HERE = Path(__file__).resolve().parent

ARM_LABEL = {
    "baseline_no_treatment": "untreated",
    "gvax_nivo_neoadjuvant": "GVAX + nivo",
    "gvax_neoadjuvant": "GVAX",
    "gvax_nivo_urelumab_neoadjuvant": "+ urelumab",
    "clinical_progression": "progression",
}
STAT_LABEL = {"quantile": "quantile", "mean": "mean", "sd": "sd",
              "se": "se", "iqr": "IQR", "min": "min", "max": "max"}


def panel_arms(ax, rows, registry) -> None:
    """Rows per treatment arm. A cohort can serve more than one, so this counts
    (row, arm) pairs and the total exceeds the row count when any does."""
    scen = {c["cohort_id"]: c["scenarios"] for c in registry}
    counts = collections.Counter(
        s for r in rows for s in scen[r["cohort_id"]])
    items = counts.most_common()
    labels = [ARM_LABEL.get(k, k.replace("_", " ")) for k, _ in items]
    ax.barh(range(len(items)), [v for _, v in items],
            color=style.PALETTE[0], height=0.62)
    ax.set_yticks(range(len(items)), labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("rows")
    ax.set_title("a  rows by arm", loc="left")
    for i, (_, v) in enumerate(items):
        ax.text(v + 1, i, str(v), va="center", fontsize=7)
    ax.set_xlim(0, max(v for _, v in items) * 1.15)
    ax.grid(axis="y", visible=False)


def panel_studies(ax, rows, registry) -> None:
    """Rows per study, sorted. The shape of this panel is the argument for
    blocking: one study supplying a third of the corpus is not 122 independent
    numbers, and the covariance has to know."""
    tag = {c["cohort_id"]: (c.get("source_tag") or c["cohort_id"]) for c in registry}
    counts = collections.Counter(tag[r["cohort_id"]] for r in rows)
    items = counts.most_common()
    short = [k.split("_")[0] for k, _ in items]
    ax.bar(range(len(items)), [v for _, v in items],
           color=style.PALETTE[1], width=0.72)
    ax.set_xticks(range(len(items)), short, rotation=60, ha="right", fontsize=6)
    ax.set_ylabel("rows")
    ax.set_title(f"b  rows by study ({len(items)} studies)", loc="left")
    top_name, top_n = items[0]
    ax.annotate(f"{top_n} of {len(rows)}", xy=(0, top_n), xytext=(1.4, top_n * 0.92),
                fontsize=7, color="#555555",
                arrowprops=dict(arrowstyle="-", lw=0.6, color="#999999"))
    ax.grid(axis="x", visible=False)


def panel_statistics(ax, rows) -> None:
    """What kind of statement each row is, split by whether it constrains a
    LOCATION or a SPREAD. The split is the point of the panel."""
    SPREAD = {"sd", "se", "iqr"}
    counts = collections.Counter(r["stat"] for r in rows)
    items = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    colours = [style.PALETTE[3] if k in SPREAD else style.PALETTE[2]
               for k, _ in items]
    ax.bar(range(len(items)), [v for _, v in items], color=colours, width=0.68)
    ax.set_xticks(range(len(items)),
                  [STAT_LABEL.get(k, k) for k, _ in items],
                  rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("rows")
    n_spread = sum(v for k, v in items if k in SPREAD)
    ax.set_title(f"c  statistic ({n_spread} of {len(rows)} constrain spread)",
                 loc="left")
    handles = [plt.Rectangle((0, 0), 1, 1, color=style.PALETTE[2]),
               plt.Rectangle((0, 0), 1, 1, color=style.PALETTE[3])]
    ax.legend(handles, ["location", "spread"], fontsize=7, loc="upper right")
    ax.grid(axis="x", visible=False)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    A.add_argument(ap)
    ap.add_argument("--out", type=Path, default=HERE / "out" / "fig_corpus.pdf")
    args = ap.parse_args()

    art = A.resolve(args)
    rows = art.rows()
    # Pair the archived rows with their archived registry. The live registry
    # can legitimately move on while a paper still points at an older fit.
    registry = art.corpus()["cohorts"]["cohorts"]

    style.use()
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.3),
                             gridspec_kw={"width_ratios": [1, 1.5, 1]})
    panel_arms(axes[0], rows, registry)
    panel_studies(axes[1], rows, registry)
    panel_statistics(axes[2], rows)
    fig.tight_layout(w_pad=2.0)
    style.save(fig, args.out, art, stages=("corpus", "problem"))


if __name__ == "__main__":
    main()
