#!/usr/bin/env python3
"""Generate the manuscript's corpus overview and scenario summary table.

The counts come from the same validated corpus loader used by the fitting
campaign. Treatment names, doses, and schedules come from the canonical
qspio-pdac scenario files rather than a second paper-only transcription.
"""

from __future__ import annotations

import os
import sys
from collections import Counter
from pathlib import Path

os.environ.setdefault(
    "MPLCONFIGDIR",
    str(Path(__file__).resolve().parents[2] / "tmp" / "matplotlib"),
)
os.environ.setdefault(
    "XDG_CACHE_HOME",
    str(Path(__file__).resolve().parents[2] / "tmp" / "cache"),
)

import matplotlib
import yaml

matplotlib.use("pdf")
import matplotlib.pyplot as plt  # noqa: E402


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from campaign.config import load_config  # noqa: E402
from campaign.stages.corpus import build  # noqa: E402


FIGURE_PATH = ROOT / "paper" / "figures" / "evidence_corpus.pdf"
TABLE_PATH = ROOT / "paper" / "tables" / "scenario_summary.tex"

SCENARIOS = (
    {
        "id": "baseline_no_treatment",
        "label": "Baseline",
        "table": "Baseline",
        "file": "baseline_no_treatment.yaml",
        "expected_drugs": set(),
        "evaluation": "Diagnosis state (day 0)",
    },
    {
        "id": "clinical_progression",
        "label": "Progression",
        "table": "Progression",
        "file": "clinical_progression.yaml",
        "expected_drugs": set(),
        "evaluation": "Pre-day-90 diameter-growth interval",
    },
    {
        "id": "gvax_neoadjuvant",
        "label": "GVAX + Cy",
        "table": "GVAX + Cy",
        "file": "gvax_neoadjuvant_zheng2022.yaml",
        "expected_drugs": {"GVAX", "cyclophosphamide"},
        "evaluation": "Resection (day 21)",
    },
    {
        "id": "gvax_nivo_neoadjuvant",
        "label": "+ nivolumab",
        "table": "GVAX + Cy + nivo",
        "file": "gvax_nivo_neoadjuvant_zheng2022.yaml",
        "expected_drugs": {"GVAX", "cyclophosphamide", "nivolumab"},
        "evaluation": "Resection (day 21)",
    },
)

QUANTITY_LABELS = {
    "fraction": "Fraction",
    "density": "Density",
    "concentration": "Concentration",
    "ratio": "Ratio",
    "rate": "Growth",
}

ASSAY_LABELS = {
    "mihc": "mIHC",
    "flow_cytometry": "Flow cytometry",
    "multiplex_immunoassay": "Immunoassay",
    "mif": "Multiplex IF",
    "imaging": "Imaging",
    "digital_histopathology": "Histopathology",
    "multiphoton_microscopy": "Multiphoton",
}

STATISTIC_LABELS = {
    "quantile": "Quantile",
    "mean": "Mean",
    "se": "SE",
    "sd": "SD",
    "iqr": "IQR",
}


def _tex(text: object) -> str:
    value = str(text)
    for old, new in (
        ("&", r"\&"),
        ("%", r"\%"),
        ("_", r"\_"),
        ("#", r"\#"),
    ):
        value = value.replace(old, new)
    return value


def _load_data():
    corpus, _, _ = build(load_config(ROOT / "campaign" / "campaign.yaml"))
    cohorts = {cohort.cohort_id: cohort for cohort in corpus.cohorts.cohorts}
    targets = list(corpus.targets)
    return cohorts, targets


def _scenario_counts(targets, cohorts):
    result = {}
    for spec in SCENARIOS:
        selected = [
            target
            for target in targets
            if spec["id"] in cohorts[target.cohort_id].scenarios
        ]
        selected_cohorts = {
            target.cohort_id: cohorts[target.cohort_id] for target in selected
        }
        result[spec["id"]] = {
            "targets": len(selected),
            "statistics": sum(len(target.statistics) for target in selected),
            "cohorts": len(selected_cohorts),
            "sources": len(
                {cohort.source_tag for cohort in selected_cohorts.values()}
            ),
            "sample_sizes": sorted(
                cohort.n_c
                for cohort in selected_cohorts.values()
                if cohort.n_c is not None
            ),
        }
    return result


def _draw_bar_panel(ax, title, rows, color):
    labels = [label for label, _ in rows]
    values = [value for _, value in rows]
    positions = range(len(rows))

    ax.barh(positions, values, height=0.56, color=color)
    ax.set_yticks(list(positions), labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(values) * 1.18)
    ax.set_title(title, loc="left", fontweight="bold", pad=8)
    ax.tick_params(axis="y", length=0, pad=5)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for position, value in zip(positions, values):
        ax.text(
            value + max(values) * 0.025,
            position,
            str(value),
            va="center",
            ha="left",
            color=color,
            fontweight="bold",
        )


def _render_figure(targets, counts) -> None:
    quantity_counts = Counter(target.quantity_kind for target in targets)
    assay_counts = Counter(target.assay_modality for target in targets)
    statistic_counts = Counter(
        statistic.stat.value
        for target in targets
        for statistic in target.statistics
    )

    scenario_rows = [
        (spec["label"], counts[spec["id"]]["statistics"])
        for spec in SCENARIOS
    ]

    quantity_rows = [
        (QUANTITY_LABELS[key], value)
        for key, value in quantity_counts.most_common()
    ]
    assay_rows = [
        (ASSAY_LABELS[key], value)
        for key, value in assay_counts.most_common()
    ]
    statistic_rows = [
        (STATISTIC_LABELS[key], value)
        for key, value in statistic_counts.most_common()
    ]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 8.5,
            "axes.titlesize": 10,
            "pdf.fonttype": 42,
        }
    )
    figure, axes = plt.subplots(2, 2, figsize=(7.25, 4.75))
    _draw_bar_panel(axes[0, 0], "A   Scenario", scenario_rows, "#24527A")
    _draw_bar_panel(axes[0, 1], "B   Quantity", quantity_rows, "#2A8C82")
    _draw_bar_panel(axes[1, 0], "C   Assay", assay_rows, "#C78B2C")
    _draw_bar_panel(axes[1, 1], "D   Statistic", statistic_rows, "#B95B5B")
    figure.subplots_adjust(
        left=0.20, right=0.98, top=0.94, bottom=0.08, wspace=0.75, hspace=0.48
    )
    figure.savefig(FIGURE_PATH, bbox_inches="tight", pad_inches=0.03)
    plt.close(figure)


def _first_day(dosing, drug: str) -> int:
    return int(dosing[f"{drug}_schedule"][0])


def _protocol(spec, scenario) -> str:
    dosing = scenario["dosing"]
    drugs = set(dosing.get("drugs", []))
    if drugs != spec["expected_drugs"]:
        raise ValueError(
            f'{spec["file"]}: expected drugs {sorted(spec["expected_drugs"])}, '
            f"found {sorted(drugs)}"
        )
    if not drugs:
        return "No treatment"

    cy = (
        f'Cyclophosphamide {_tex(dosing["cyclophosphamide_dose"])} mg '
        f'(day {_first_day(dosing, "cyclophosphamide")})'
    )
    mantissa, exponent = f'{float(dosing["GVAX_dose"]):.0e}'.split("e")
    gvax = (
        rf"GVAX ${mantissa}\times10^{{{int(exponent)}}}$ cells "
        rf"(day {_first_day(dosing, 'GVAX')})"
    )
    pieces = [cy]
    if "nivolumab" in drugs:
        pieces.append(
            f'Nivolumab {_tex(dosing["nivolumab_dose"])} mg/kg '
            f'(day {_first_day(dosing, "nivolumab")})'
        )
    pieces.append(gvax)
    return "; ".join(pieces)


def _sample_size_label(sample_sizes) -> str:
    if not sample_sizes:
        return "Not reported"
    if len(sample_sizes) == 1:
        return rf"\(n={sample_sizes[0]}\)"
    return rf"\(n={sample_sizes[0]}\text{{--}}{sample_sizes[-1]}\) each"


def _render_table(counts, model_root: Path) -> str:
    scenario_root = model_root / "scenarios"
    rows = []
    for spec in SCENARIOS:
        scenario_path = scenario_root / spec["file"]
        with scenario_path.open(encoding="utf-8") as handle:
            scenario = yaml.safe_load(handle)
        values = counts[spec["id"]]
        cohort_word = "cohort" if values["cohorts"] == 1 else "cohorts"
        evaluation = (
            f'{spec["evaluation"]}; {values["cohorts"]} {cohort_word}, '
            f'{_sample_size_label(values["sample_sizes"])}'
        )
        rows.append(
            " & ".join(
                [
                    _tex(spec["table"]),
                    _protocol(spec, scenario),
                    evaluation,
                    f'{values["targets"]} / {values["statistics"]} / {values["cohorts"]}',
                ]
            )
            + r" \\"
        )

    return "\n".join(
        [
            "% Generated by paper/figures/build_evidence_corpus.py; do not edit by hand.",
            r"\begin{table}[htbp]",
            r"\centering",
            r"\caption{Simulation scenarios and calibration evidence. Corpus counts are generated through the canonical campaign loader; doses and schedules are read from the canonical \texttt{qspio-pdac} scenario definitions. Evidence is reported as targets / statistics / cohorts. Cy, cyclophosphamide; nivo, nivolumab.}",
            r"\label{tab:scenario-summary}",
            r"\footnotesize",
            r"\setlength{\tabcolsep}{3pt}",
            r"\begin{tabular}{@{}>{\raggedright\arraybackslash}p{0.15\linewidth}>{\raggedright\arraybackslash}p{0.40\linewidth}>{\raggedright\arraybackslash}p{0.27\linewidth}>{\centering\arraybackslash}p{0.12\linewidth}@{}}",
            r"\toprule",
            r"Scenario & Intervention and schedule & Evaluation cohort & Evidence \\",
            r"\midrule",
            *rows,
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{table}",
            "",
        ]
    )


def main() -> None:
    cohorts, targets = _load_data()
    counts = _scenario_counts(targets, cohorts)
    model_root = Path(
        os.environ.get("MODEL_ROOT", str(ROOT.parent / "qspio-pdac"))
    ).resolve()

    _render_figure(targets, counts)
    TABLE_PATH.parent.mkdir(parents=True, exist_ok=True)
    TABLE_PATH.write_text(
        _render_table(counts, model_root), encoding="utf-8"
    )

    total_statistics = sum(len(target.statistics) for target in targets)
    contributing_cohorts = {target.cohort_id for target in targets}
    contributing_sources = {
        cohorts[target.cohort_id].source_tag for target in targets
    }
    print(
        f"Wrote {FIGURE_PATH.relative_to(ROOT)} and {TABLE_PATH.relative_to(ROOT)} "
        f"from {len(targets)} targets, {total_statistics} statistics, "
        f"{len(contributing_cohorts)} cohorts, and {len(contributing_sources)} sources."
    )


if __name__ == "__main__":
    main()
