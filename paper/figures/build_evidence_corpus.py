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

import yaml


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from campaign.config import load_config  # noqa: E402
from campaign.stages.corpus import build  # noqa: E402


FIGURE_PATH = ROOT / "paper" / "figures" / "evidence_corpus.tex"
TABLE_PATH = ROOT / "paper" / "tables" / "scenario_summary.tex"

SCENARIOS = (
    {
        "id": "baseline_no_treatment",
        "label": "Untreated baseline",
        "table": "Baseline",
        "file": "baseline_no_treatment.yaml",
        "expected_drugs": set(),
        "evaluation": "Diagnosis state (day 0)",
    },
    {
        "id": "clinical_progression",
        "label": "Untreated progression",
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
        "label": "GVAX + Cy + nivo",
        "table": "GVAX + Cy + nivo",
        "file": "gvax_nivo_neoadjuvant_zheng2022.yaml",
        "expected_drugs": {"GVAX", "cyclophosphamide", "nivolumab"},
        "evaluation": "Resection (day 21)",
    },
)

QUANTITY_LABELS = {
    "fraction": "Fraction",
    "density": "Cell density",
    "concentration": "Concentration",
    "ratio": "Cellular ratio",
    "rate": "Growth rate",
}

ASSAY_LABELS = {
    "mihc": "Multiplex IHC",
    "flow_cytometry": "Flow cytometry",
    "multiplex_immunoassay": "Multiplex immunoassay",
    "mif": "Multiplex IF",
    "imaging": "Imaging",
    "digital_histopathology": "Digital histopathology",
    "multiphoton_microscopy": "Multiphoton microscopy",
}

STATISTIC_LABELS = {
    "quantile": "Quantile",
    "mean": "Mean",
    "se": "Standard error",
    "sd": "Standard deviation",
    "iqr": "Interquartile range",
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


def _bar_panel(x, y, title, subtitle, rows, maximum, color, bar_start):
    lines = [
        rf"\begin{{scope}}[shift={{({x},{y})}}]",
        r"  \fill[black!2,rounded corners=2pt] (0,0) rectangle (7.8,5.0);",
        r"  \draw[black!14,rounded corners=2pt] (0,0) rectangle (7.8,5.0);",
        rf"  \node[anchor=north west,font=\bfseries] at (0.28,4.72) {{{title}}};",
        rf"  \node[anchor=north west,font=\scriptsize,text=black!60] at (0.28,4.31) {{{subtitle}}};",
    ]
    start_y = 3.70 if len(rows) <= 5 else 3.82
    spacing = 0.70 if len(rows) <= 5 else 0.50
    span = 6.85 - bar_start
    for index, (label, value, annotation) in enumerate(rows):
        row_y = start_y - index * spacing
        width = span * value / maximum
        lines.extend(
            [
                rf"  \node[anchor=east,font=\scriptsize] at ({bar_start - 0.16:.2f},{row_y:.2f}) {{{_tex(label)}}};",
                rf"  \fill[black!7,rounded corners=1pt] ({bar_start:.2f},{row_y - 0.14:.2f}) rectangle (6.85,{row_y + 0.14:.2f});",
                rf"  \fill[{color},rounded corners=1pt] ({bar_start:.2f},{row_y - 0.14:.2f}) rectangle ({bar_start + width:.3f},{row_y + 0.14:.2f});",
                rf"  \node[anchor=west,font=\scriptsize\bfseries,text={color}] at (6.98,{row_y:.2f}) {{{value}}};",
            ]
        )
        if annotation:
            lines.append(
                rf"  \node[anchor=west,font=\tiny,text=black!60] at (0.36,{row_y - 0.30:.2f}) {{{_tex(annotation)}}};"
            )
    lines.append(r"\end{scope}")
    return lines


def _render_figure(targets, counts) -> str:
    quantity_counts = Counter(target.quantity_kind for target in targets)
    assay_counts = Counter(target.assay_modality for target in targets)
    statistic_counts = Counter(
        statistic.stat.value
        for target in targets
        for statistic in target.statistics
    )

    scenario_rows = []
    for spec in SCENARIOS:
        values = counts[spec["id"]]
        target_word = "target" if values["targets"] == 1 else "targets"
        cohort_word = "cohort" if values["cohorts"] == 1 else "cohorts"
        scenario_rows.append(
            (
                spec["label"],
                values["statistics"],
                f'{values["targets"]} {target_word} / '
                f'{values["cohorts"]} {cohort_word}',
            )
        )

    quantity_rows = [
        (QUANTITY_LABELS[key], value, "")
        for key, value in quantity_counts.most_common()
    ]
    assay_rows = [
        (ASSAY_LABELS[key], value, "")
        for key, value in assay_counts.most_common()
    ]
    statistic_rows = [
        (STATISTIC_LABELS[key], value, "")
        for key, value in statistic_counts.most_common()
    ]

    lines = [
        "% Generated by paper/figures/build_evidence_corpus.py; do not edit by hand.",
        r"\definecolor{CorpusBlue}{HTML}{24527A}",
        r"\definecolor{CorpusTeal}{HTML}{2A8C82}",
        r"\definecolor{CorpusGold}{HTML}{C78B2C}",
        r"\definecolor{CorpusCoral}{HTML}{B95B5B}",
        r"\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily]",
    ]
    lines.extend(
        _bar_panel(
            0,
            5.35,
            r"A\quad Evidence by scenario",
            "Bar length = reported statistics",
            scenario_rows,
            max(value for _, value, _ in scenario_rows),
            "CorpusBlue",
            3.05,
        )
    )
    lines.extend(
        _bar_panel(
            8.15,
            5.35,
            r"B\quad Target quantity",
            f"{len(targets)} model-linked targets",
            quantity_rows,
            max(value for _, value, _ in quantity_rows),
            "CorpusTeal",
            2.85,
        )
    )
    lines.extend(
        _bar_panel(
            0,
            0,
            r"C\quad Assay modality",
            "Targets retain source measurement definitions",
            assay_rows,
            max(value for _, value, _ in assay_rows),
            "CorpusGold",
            3.25,
        )
    )
    lines.extend(
        _bar_panel(
            8.15,
            0,
            r"D\quad Reported statistic",
            f"{sum(statistic_counts.values())} statistic rows used without Gaussianization",
            statistic_rows,
            max(value for _, value, _ in statistic_rows),
            "CorpusCoral",
            3.05,
        )
    )
    lines.append(r"\end{tikzpicture}")
    return "\n".join(lines) + "\n"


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

    FIGURE_PATH.write_text(
        _render_figure(targets, counts), encoding="utf-8"
    )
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
