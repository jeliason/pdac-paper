#!/usr/bin/env python3
"""Generate the manuscript's corpus overview and evidence tables.

The counts come from the same validated corpus loader used by the fitting
campaign. Treatment names, doses, and schedules come from the canonical
qspio-pdac scenario files rather than a second paper-only transcription.
"""

from __future__ import annotations

import argparse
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
SUPPLEMENT_TABLE_PATH = ROOT / "paper" / "tables" / "full_evidence_corpus.tex"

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

UNIT_LABELS = {
    "cell / gram": r"cells/g",
    "cell / millimeter**2": r"cells/mm$^2$",
    "cell/microliter": r"cells/$\mu$L",
    "centimeter/year": r"cm/year",
    "dimensionless": r"--",
    "nanomolar": r"nM",
    "picogram/milligram": r"pg/mg",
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


def _tex_identifier(text: object) -> str:
    """Render a machine identifier while permitting line breaks at underscores."""
    return r"\texttt{" + _tex(text).replace(r"\_", r"\_\allowbreak{}") + "}"


def _format_value(value: float) -> str:
    return f"{value:.6g}"


def _statistic_label(statistic) -> str:
    kind = statistic.stat.value
    if kind == "quantile":
        return rf"Q$_{{{statistic.p:g}}}$"
    return STATISTIC_LABELS[kind]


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
            r"\caption{Simulation scenarios and calibration evidence. Corpus counts are generated through the canonical campaign loader; doses and schedules are read from the canonical \texttt{qspio-pdac} scenario definitions. Evidence is reported as targets / statistics / cohorts, as defined below. Cy, cyclophosphamide; nivo, nivolumab.}",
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
            r"\vspace{4pt}",
            r"\begin{minipage}{0.98\linewidth}",
            r"\scriptsize",
            r"\textit{Evidence fields:} A target is one model-linked quantity measured in one cohort on one occasion. A statistic is one source-reported summary of that target (for example, a mean, standard error, or quantile) and contributes one calibration row. A cohort is one defined patient group from one source whose members underlie the reported statistics.",
            r"\end{minipage}",
            r"\end{table}",
            "",
        ]
    )


def _load_source_metadata():
    metadata = {}
    for spec in SCENARIOS:
        for path in sorted((ROOT / "corpus" / spec["id"]).glob("*.yaml")):
            with path.open(encoding="utf-8") as handle:
                record = yaml.safe_load(handle)
            target_id = record["calibration_target_id"]
            source = record["primary_data_source"]
            metadata[target_id] = {
                "author": source["first_author"],
                "year": source["year"],
                "doi": source["doi"],
            }
    return metadata


def _render_supplement_table(cohorts, targets) -> str:
    scenario_labels = {
        "baseline_no_treatment": "B",
        "clinical_progression": "P",
        "gvax_neoadjuvant": "G",
        "gvax_nivo_neoadjuvant": "G+N",
    }
    scenario_order = {spec["id"]: index for index, spec in enumerate(SCENARIOS)}
    sources = _load_source_metadata()

    def target_scenario(target):
        scenarios = cohorts[target.cohort_id].scenarios
        if len(scenarios) != 1:
            raise ValueError(
                f"{target.target_id}: expected one scenario, found {scenarios}"
            )
        return scenarios[0]

    ordered_targets = sorted(
        targets,
        key=lambda target: (
            scenario_order[target_scenario(target)],
            target.target_id.casefold(),
        ),
    )
    rows = []
    row_number = 0
    for target in ordered_targets:
        cohort = cohorts[target.cohort_id]
        source = sources[target.target_id]
        for statistic in target.statistics:
            row_number += 1
            rows.append(
                " & ".join(
                    [
                        str(row_number),
                        _tex(scenario_labels[target_scenario(target)]),
                        _tex_identifier(target.target_id),
                        _tex_identifier(target.cohort_id),
                        str(cohort.n_c) if cohort.n_c is not None else "--",
                        _statistic_label(statistic),
                        _format_value(statistic.value),
                        UNIT_LABELS[target.units],
                        f'{_tex(source["author"])} ({source["year"]})',
                    ]
                )
                + r" \\"
            )

    if row_number != 95:
        raise ValueError(f"expected 95 evidence rows, generated {row_number}")

    return "\n".join(
        [
            "% Generated by paper/figures/build_evidence_corpus.py; do not edit by hand.",
            r"\begingroup",
            r"\hbadness=10000",
            r"\hfuzz=700pt",
            r"\setlength{\LTleft}{0pt}",
            r"\setlength{\LTright}{0pt}",
            r"\setlength{\tabcolsep}{2.5pt}",
            r"\scriptsize",
            r"\begin{longtable}{@{}r>{\centering\arraybackslash}p{0.055\linewidth}>{\raggedright\arraybackslash}p{0.245\linewidth}>{\raggedright\arraybackslash}p{0.15\linewidth}>{\centering\arraybackslash}p{0.035\linewidth}>{\centering\arraybackslash}p{0.055\linewidth}>{\raggedleft\arraybackslash}p{0.07\linewidth}>{\raggedright\arraybackslash}p{0.07\linewidth}>{\raggedright\arraybackslash}p{0.13\linewidth}@{}}",
            r"\caption{Complete whole-model calibration evidence. Each row is one source-reported statistic used in calibration; target and cohort identifiers match the machine-readable corpus. Values are shown in each target's natural calibration units. $n$, cohort sample size; Q, quantile; B, untreated baseline; P, untreated progression; G, GVAX plus cyclophosphamide; G+N, GVAX plus cyclophosphamide and nivolumab.}\label{tab:full-evidence}\\",
            r"\toprule",
            r"\# & Scenario & Target & Cohort & $n$ & Statistic & Value & Units & Source \\",
            r"\midrule",
            r"\endfirsthead",
            r"\caption[]{Complete whole-model calibration evidence (continued).}\\",
            r"\toprule",
            r"\# & Scenario & Target & Cohort & $n$ & Statistic & Value & Units & Source \\",
            r"\midrule",
            r"\endhead",
            r"\midrule",
            r"\multicolumn{9}{r}{Continued on next page}\\",
            r"\endfoot",
            r"\bottomrule",
            r"\endlastfoot",
            *rows,
            r"\end{longtable}",
            r"\endgroup",
            "",
        ]
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--supplement-only",
        action="store_true",
        help="regenerate only the row-level supplementary evidence table",
    )
    args = parser.parse_args()
    cohorts, targets = _load_data()
    counts = _scenario_counts(targets, cohorts)
    model_root = Path(
        os.environ.get("MODEL_ROOT", str(ROOT.parent / "qspio-pdac"))
    ).resolve()

    SUPPLEMENT_TABLE_PATH.parent.mkdir(parents=True, exist_ok=True)
    SUPPLEMENT_TABLE_PATH.write_text(
        _render_supplement_table(cohorts, targets), encoding="utf-8"
    )

    if not args.supplement_only:
        _render_figure(targets, counts)
        TABLE_PATH.write_text(
            _render_table(counts, model_root), encoding="utf-8"
        )

    total_statistics = sum(len(target.statistics) for target in targets)
    contributing_cohorts = {target.cohort_id for target in targets}
    contributing_sources = {
        cohorts[target.cohort_id].source_tag for target in targets
    }
    outputs = [SUPPLEMENT_TABLE_PATH]
    if not args.supplement_only:
        outputs = [FIGURE_PATH, TABLE_PATH, *outputs]
    print(
        "Wrote "
        + ", ".join(str(path.relative_to(ROOT)) for path in outputs)
        + f" from {len(targets)} targets, {total_statistics} statistics, "
        + f"{len(contributing_cohorts)} cohorts, and {len(contributing_sources)} sources."
    )


if __name__ == "__main__":
    main()
