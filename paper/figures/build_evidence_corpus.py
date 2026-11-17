#!/usr/bin/env python3
"""Generate the manuscript's corpus overview and evidence tables.

The counts come from the same validated corpus loader used by the fitting
campaign. Treatment names, doses, and schedules come from the canonical
qspio-pdac scenario files rather than a second paper-only transcription.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path
from statistics import NormalDist

os.environ.setdefault(
    "MPLCONFIGDIR",
    str(Path(__file__).resolve().parents[2] / "tmp" / "matplotlib"),
)
os.environ.setdefault(
    "XDG_CACHE_HOME",
    str(Path(__file__).resolve().parents[2] / "tmp" / "cache"),
)
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib
import numpy as np
import yaml

matplotlib.use("pdf")
import matplotlib.pyplot as plt  # noqa: E402


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from campaign.config import load_config  # noqa: E402
from campaign.stages.corpus import build  # noqa: E402
from paper.figures.parameter_notation import tex_equation_symbol  # noqa: E402


FIGURE_PATH = ROOT / "paper" / "figures" / "evidence_corpus.pdf"
TABLE_PATH = ROOT / "paper" / "tables" / "scenario_summary.tex"
SUPPLEMENT_TABLE_PATH = ROOT / "paper" / "tables" / "full_evidence_corpus.tex"
SUBMODEL_PRIOR_TABLE_PATH = (
    ROOT / "paper" / "tables" / "submodel_prior_inventory.tex"
)
EVIDENCE_NUMBERS_PATH = ROOT / "paper" / "evidence_numbers.json"
SUBMODEL_PRIORS_PATH = ROOT / "parameters" / "submodel_priors.yaml"
SUBMODEL_GRID_PATH = ROOT / "parameters" / "submodel_priors.npz"
PARAMETER_PRIORS_PATH = ROOT / "parameters" / "pdac_priors.csv"
SUBMODEL_CONFIG_PATH = (
    ROOT / "corpus" / "submodel_targets" / "submodel_config.yaml"
)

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

PRIOR_UNIT_LABELS = {
    "1/(cell*day)": r"cell$^{-1}$ day$^{-1}$",
    "1/(centimeter^3*minute)": r"cm$^{-3}$ min$^{-1}$",
    "1/(day*cell)": r"cell$^{-1}$ day$^{-1}$",
    "1/day": r"day$^{-1}$",
    "1/day/cell": r"cell$^{-1}$ day$^{-1}$",
    "1/minute": r"min$^{-1}$",
    "cell": r"cells",
    "cell/(milliliter*day)": r"cells mL$^{-1}$ day$^{-1}$",
    "cell/day": r"cells day$^{-1}$",
    "cell/milliliter": r"cells mL$^{-1}$",
    "dimensionless": r"--",
    "gram/milliliter": r"g mL$^{-1}$",
    "micrometer": r"$\mu$m",
    "milligram/(cell*day)": r"mg cell$^{-1}$ day$^{-1}$",
    "milliliter": r"mL",
    "milliliter/(cell*day)": r"mL cell$^{-1}$ day$^{-1}$",
    "molecule/micrometer^2": r"molecules $\mu$m$^{-2}$",
    "nanomolarity": r"nM",
    "nanomolarity*liter/(cell*day)": r"nM L cell$^{-1}$ day$^{-1}$",
    "nanomolarity/cell/day": r"nM cell$^{-1}$ day$^{-1}$",
    "nanomole/(cell*day)": r"nmol cell$^{-1}$ day$^{-1}$",
    "nanomole/cell": r"nmol cell$^{-1}$",
    "nanomole/cell/day": r"nmol cell$^{-1}$ day$^{-1}$",
    "nanomole/cell/hour": r"nmol cell$^{-1}$ h$^{-1}$",
    "picogram/(cell*day)": r"pg cell$^{-1}$ day$^{-1}$",
    "picogram/cell/day": r"pg cell$^{-1}$ day$^{-1}$",
    "picogram/milliliter": r"pg mL$^{-1}$",
    "picomolarity": r"pM",
}

SUBMODEL_GROUP_LABELS = {
    "CAF_death_rates": "CAF death rates",
    "TGFb_EC50_immune": r"immune TGF-$\beta$ EC50s",
    "IL6_EC50s": "myeloid IL-6 EC50s",
    "naive_T_death_rates": "naive-T-cell death rates",
    "CXCL12_secretion_rates": "CXCL12 secretion rates",
    "IL10_secretion_rates": "IL-10 secretion rates",
}

DOMAIN_ORDER = (
    "Tumor growth, antigen, and vasculature",
    "CAF, ECM, and mechanics",
    "Soluble mediators",
    "Dendritic cells, antigen presentation, and GVAX",
    "T-cell priming, homeostasis, and trafficking",
    "T-cell dysfunction and checkpoint control",
    "Treg biology and cyclophosphamide",
    "Macrophage and MDSC biology",
)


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
    return corpus, cohorts, targets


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


def _submodel_library_counts(submodel) -> dict[str, int]:
    """Derive inventory counts from the exact records used to build the priors."""
    from qsp_submodel.submodel.comparison import (
        _find_components_lightweight,
        _lightweight_parse,
    )
    from qsp_submodel.submodel.parameter_groups import load_parameter_groups

    paths = sorted(
        path
        for path in SUBMODEL_CONFIG_PATH.parent.glob("*.yaml")
        if path.name != SUBMODEL_CONFIG_PATH.name
    )
    records = []
    observation_terms = 0
    direct_parameters = set()
    lightweight_targets = []
    for path in paths:
        with path.open(encoding="utf-8") as handle:
            target = yaml.safe_load(handle)
        records.append(target["primary_data_source"]["source_tag"])
        observation_terms += len(target["calibration"]["error_model"])
        direct_parameters.update(
            parameter["name"]
            for parameter in target["calibration"]["parameters"]
            if not parameter.get("nuisance", False)
        )
        lightweight = _lightweight_parse(target)
        if lightweight is None:
            raise ValueError(f"could not parse submodel target {path}")
        lightweight["filename"] = path.name
        lightweight_targets.append(lightweight)

    parameter_groups = load_parameter_groups(SUBMODEL_CONFIG_PATH)
    components = _find_components_lightweight(
        lightweight_targets,
        parameter_groups,
        frozenset(parameter_groups.cascade_cut_params),
    )
    copula_blocks = _copula_blocks(submodel["copula"])
    with np.load(SUBMODEL_GRID_PATH, allow_pickle=False) as grid:
        quantile_grid_points = int(grid["q"].shape[1])
    return {
        "targets": len(paths),
        "primary_records": len(set(records)),
        "observation_terms": observation_terms,
        "direct_parameters": len(direct_parameters),
        "inference_components": len(components),
        "marginals": len(submodel["parameters"]),
        "quantile_grid_points": quantile_grid_points,
        "copula_parameters": len(copula_blocks),
        "copula_blocks": len({block for block, _ in copula_blocks.values()}),
    }


def _evidence_record(corpus, cohorts, targets, counts) -> dict[str, object]:
    """Return the machine-readable counts used by the paper and Figure 3."""
    quantity_counts = Counter(target.quantity_kind for target in targets)
    assay_counts = Counter(target.assay_modality for target in targets)
    statistic_counts = Counter(
        statistic.stat.value
        for target in targets
        for statistic in target.statistics
    )
    contributing_cohorts = {target.cohort_id for target in targets}
    contributing_sources = {
        cohorts[target.cohort_id].source_tag for target in targets
    }
    with SUBMODEL_PRIORS_PATH.open(encoding="utf-8") as handle:
        submodel = yaml.safe_load(handle)
    submodel_targets = {
        target
        for parameter in submodel["parameters"]
        for target in parameter.get("source_targets", [])
    }
    with PARAMETER_PRIORS_PATH.open(encoding="utf-8", newline="") as handle:
        varied_parameters = sum(1 for _ in csv.DictReader(handle))
    return {
        "schema_version": 1,
        "whole_model": {
            "targets": len(targets),
            "statistics": sum(len(target.statistics) for target in targets),
            "cohorts": len(contributing_cohorts),
            "sources": len(contributing_sources),
            "scenarios": len(SCENARIOS),
        },
        "scenarios": counts,
        "quantity_targets": dict(sorted(quantity_counts.items())),
        "assay_targets": dict(sorted(assay_counts.items())),
        "statistic_rows": dict(sorted(statistic_counts.items())),
        "comparison_scales": dict(
            sorted(Counter(row.scale for row in corpus.rows).items())
        ),
        "population_prior": {"varied_parameters": varied_parameters},
        "submodel_priors": {
            "evidence_targets": len(submodel_targets),
            **_submodel_library_counts(submodel),
        },
    }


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
            r"\caption{Simulation scenarios and calibration evidence. \revision{Dataset} counts are generated through the canonical campaign loader; doses and schedules are read from the canonical \texttt{qspio-pdac} scenario definitions. Evidence is reported as targets / statistics / cohorts, as defined below. Cy, cyclophosphamide; nivo, nivolumab.}",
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


CALIBRATION_SOURCE_CITATIONS = {'10.1007/s12029-016-9876-7': 'calibrationahn2016', '10.1016/j.ccell.2021.07.007': 'calibrationfreedpastor2021', '10.1016/j.ccell.2022.10.001': 'li2022multiomic', '10.1016/j.sopen.2026.01.002': 'calibrationbengtsson2026', '10.1038/s41598-017-04771-w': 'calibrationxu2017', '10.1038/s41598-017-08479-9': 'calibrationshen2017', '10.1158/1078-0432.ccr-20-2298': 'calibrationogawa2021', '10.1158/1078-0432.ccr-22-1125': 'calibrationdiascosta2022', '10.1158/2159-8290.cd-20-0841': 'calibrationliudahl2021', '10.1158/2326-6066.cir-22-0121': 'calibrationpearce2023', '10.1186/s12885-015-1820-x': 'calibrationdelitto2015', '10.1186/s12967-017-1227-3': 'calibrationghassemzadeh2017', '10.1245/s10434-016-5634-0': 'calibrationsierzega2016', '10.1371/journal.pone.0096565': 'calibrationshibuya2014', '10.3389/fonc.2022.860767': 'calibrationgolesworthy2022', '10.3390/cancers14051216': 'plesca2022dendritic', '10.7717/peerj.11905': 'calibrationjansen2021'}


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
                        r"\citet{" + CALIBRATION_SOURCE_CITATIONS[source["doi"].lower()] + "}",
                    ]
                )
                + r" \\"
            )

    if row_number != 93:
        raise ValueError(f"expected 93 evidence rows, generated {row_number}")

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
            r"\caption{Complete whole-model calibration evidence. Each row is one source-reported statistic used in calibration; target and cohort identifiers match the machine-readable \revision{dataset}. Values are shown in each target's natural calibration units. $n$, cohort sample size; Q, quantile; B, untreated baseline; P, untreated progression; G, GVAX plus cyclophosphamide; G+N, GVAX plus cyclophosphamide and nivolumab.}\label{tab:full-evidence}\\",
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


def _submodel_domain(name: str) -> str:
    if (
        any(token in name for token in ("Treg", "_Cy_", "k_Cy"))
        or name.startswith(("ArgI_", "Emax_ArgI"))
    ):
        return "Treg biology and cyclophosphamide"
    if any(
        token in name
        for token in ("APC", "cDC", "GMCSF", "GVAX", "k_P1", "f_help_indep")
    ):
        return "Dendritic cells, antigen presentation, and GVAX"
    if any(
        token in name
        for token in (
            "CCL2",
            "CXCL12",
            "IFNg",
            "IL1",
            "IL2",
            "IL6",
            "IL10",
            "IL12",
            "TGFb",
        )
    ):
        return "Soluble mediators"
    if (
        any(
            token in name
            for token in (
                "CAF",
                "PSC",
                "qpsc",
                "iCAF",
                "myCAF",
                "apCAF",
                "collagen",
                "_col",
                "stiff",
                "pore",
                "E_ref",
                "E_50_fib",
                "n_fib",
                "f_stroma",
                "stroma_support",
                "Ve_T",
            )
        )
        or name == "d_crit_T"
    ):
        return "CAF, ECM, and mechanics"
    if any(
        token in name
        for token in (
            "Mac",
            "MDSC",
            "M1_",
            "M2_",
            "M1pol",
            "M2pol",
            "K_M1",
            "k_MMP_M2",
        )
    ):
        return "Macrophage and MDSC biology"
    if any(
        token in name for token in ("exh", "Texh", "PD1", "reinvig", "pex_diff")
    ):
        return "T-cell dysfunction and checkpoint control"
    if any(
        token in name
        for token in (
            "CD8",
            "CD4",
            "_Th",
            "nT",
            "N_div",
            "q_n",
            "rho_Th",
            "V_niche",
        )
    ):
        return "T-cell priming, homeostasis, and trafficking"
    return "Tumor growth, antigen, and vasculature"


def _prior_value(value: float) -> str:
    if value == 0:
        return r"\(0\)"
    exponent = math.floor(math.log10(abs(value)))
    if exponent < -3 or exponent >= 3:
        mantissa = value / (10**exponent)
        return rf"\({mantissa:.3g}\mathbin{{\times}}10^{{{exponent}}}\)"
    return rf"\({value:.3g}\)"


def _copula_blocks(copula) -> dict[str, tuple[str, int]]:
    names = list(copula["parameters"])
    correlation = np.asarray(copula["correlation"], dtype=float)
    if correlation.shape != (len(names), len(names)):
        raise ValueError("submodel copula dimensions do not match its parameter list")

    remaining = set(range(len(names)))
    components = []
    while remaining:
        root = remaining.pop()
        component = {root}
        frontier = [root]
        while frontier:
            current = frontier.pop()
            neighbors = {
                index
                for index in remaining
                if abs(correlation[current, index]) > 1e-12
            }
            remaining.difference_update(neighbors)
            component.update(neighbors)
            frontier.extend(neighbors)
        if len(component) > 1:
            components.append(sorted(names[index] for index in component))

    components.sort(key=lambda component: min(name.casefold() for name in component))
    result = {}
    for block_index, component in enumerate(components, start=1):
        label = f"C{block_index:02d}"
        for name in component:
            result[name] = (label, len(component))
    return result


def _render_submodel_prior_inventory() -> str:
    with SUBMODEL_PRIORS_PATH.open(encoding="utf-8") as handle:
        aggregate = yaml.safe_load(handle)
    with SUBMODEL_CONFIG_PATH.open(encoding="utf-8") as handle:
        submodel_config = yaml.safe_load(handle)
    with PARAMETER_PRIORS_PATH.open(encoding="utf-8", newline="") as handle:
        units = {row["name"]: row["units"] for row in csv.DictReader(handle)}
    with np.load(SUBMODEL_GRID_PATH, allow_pickle=True) as grid:
        z_grid = np.asarray(grid["z"], dtype=float)
        q_grid = np.asarray(grid["q"], dtype=float)
        grid_names = [str(name) for name in grid["names"]]

    parameters = aggregate["parameters"]
    if len(parameters) != 152:
        raise ValueError(f"expected 152 submodel marginals, found {len(parameters)}")
    configured_groups = {
        group["group_id"]: {member["name"] for member in group["members"]}
        for group in submodel_config["groups"]
    }
    parameter_group = {
        name: group_id
        for group_id, members in configured_groups.items()
        for name in members
    }
    copula_blocks = _copula_blocks(aggregate["copula"])
    normal = NormalDist()
    z_lower = normal.inv_cdf(0.025)
    z_upper = normal.inv_cdf(0.975)

    grouped = {domain: [] for domain in DOMAIN_ORDER}
    for parameter in parameters:
        name = parameter["name"]
        marginal = parameter["marginal"]
        index = int(marginal["index"])
        if marginal["distribution"] != "empirical_log":
            raise ValueError(f"{name}: expected empirical_log marginal")
        if grid_names[index] != name:
            raise ValueError(
                f"{name}: grid index {index} contains {grid_names[index]}"
            )
        median = math.exp(float(np.interp(0.0, z_grid, q_grid[index])))
        if not math.isclose(median, float(marginal["median"]), rel_tol=2e-5):
            raise ValueError(f"{name}: YAML median does not match the quantile grid")
        lower = math.exp(float(np.interp(z_lower, z_grid, q_grid[index])))
        upper = math.exp(float(np.interp(z_upper, z_grid, q_grid[index])))
        source_targets = parameter.get("source_targets", [])
        targets = (
            ", ".join(_tex_identifier(target) for target in source_targets)
            if source_targets
            else r"\textit{pool only}"
        )
        group_id = parameter_group.get(name)
        block = copula_blocks.get(name)
        if group_id:
            structure = "partially pooled"
            group_label = SUBMODEL_GROUP_LABELS[group_id]
            structure += rf" ({group_label})"
        elif block:
            structure = "joint"
        else:
            structure = "direct"
        dependence = rf"{block[0]} ($n={block[1]}$)" if block else "ind."
        unit = units.get(name)
        if unit not in PRIOR_UNIT_LABELS:
            raise ValueError(f"{name}: no table label for unit {unit!r}")
        grouped[_submodel_domain(name)].append(
            {
                "name": name,
                "unit": PRIOR_UNIT_LABELS[unit],
                "median": _prior_value(median),
                "interval": f"{_prior_value(lower)}--{_prior_value(upper)}",
                "cv": _prior_value(float(marginal["cv"])),
                "targets": targets,
                "structure": f"{structure}; {dependence}",
            }
        )

    rows = []
    row_number = 0
    for domain in DOMAIN_ORDER:
        entries = sorted(grouped[domain], key=lambda row: row["name"].casefold())
        rows.append(
            rf"\addlinespace[3pt]\multicolumn{{9}}{{@{{}}l}}{{\textbf{{{domain}}} ($n={len(entries)}$)}} \\*"
        )
        for entry in entries:
            row_number += 1
            rows.append(
                " & ".join(
                    [
                        str(row_number),
                        _tex_identifier(entry["name"]),
                        tex_equation_symbol(entry["name"]),
                        entry["unit"],
                        entry["median"],
                        entry["interval"],
                        entry["cv"],
                        entry["targets"],
                        entry["structure"],
                    ]
                )
                + r" \\"
            )
    if row_number != 152:
        raise ValueError(f"expected 152 inventory rows, generated {row_number}")

    return "\n".join(
        [
            "% Generated by paper/figures/build_evidence_corpus.py; do not edit by hand.",
            r"\begingroup",
            r"\hbadness=10000",
            r"\setlength{\LTleft}{0pt}",
            r"\setlength{\LTright}{\fill}",
            r"\setlength{\tabcolsep}{3pt}",
            r"\scriptsize",
            r"\begin{longtable}{@{}r>{\raggedright\arraybackslash}p{0.125\linewidth}>{\raggedright\arraybackslash}p{0.075\linewidth}>{\raggedright\arraybackslash}p{0.075\linewidth}>{\raggedleft\arraybackslash}p{0.06\linewidth}>{\raggedright\arraybackslash}p{0.12\linewidth}>{\raggedleft\arraybackslash}p{0.035\linewidth}>{\raggedright\arraybackslash}p{0.21\linewidth}>{\raggedright\arraybackslash}p{0.145\linewidth}@{}}",
            r"\caption{Inventory of evidence-derived parameter priors. Each row is one of the 152 empirical log-marginals passed from the evidence-specific mechanistic analyses to whole-model calibration. The interval is the 2.5th--97.5th percentile range interpolated from the stored quantile grid; CV is the marginal coefficient of variation. Evidence targets identify the quantitative records informing the parameter; \textit{pool only} denotes a family member informed through partial pooling without a direct quantitative target. Direct denotes separate marginal inference, joint denotes inference in an evidence-connected component, and partially pooled denotes hierarchical family inference. C01--C23 identify retained nonzero Gaussian-copula blocks and give their sizes; ind. denotes independence in the aggregate. \chaserevision{Equation symbols link parameter identifiers to the displayed equations, with subtype indices expanded. A dash indicates that no separate symbol is assigned in those equations.}}\label{tab:submodel-prior-inventory}\\",
            r"\toprule",
            r"\# & Parameter & \chaserevision{Equation symbol} & Units & Median & 95\% interval & CV & Evidence target(s) & Structure; dependence \\",
            r"\midrule",
            r"\endfirsthead",
            r"\caption[]{Inventory of evidence-derived parameter priors (continued).}\\",
            r"\toprule",
            r"\# & Parameter & \chaserevision{Equation symbol} & Units & Median & 95\% interval & CV & Evidence target(s) & Structure; dependence \\",
            r"\midrule",
            r"\endhead",
            r"\midrule",
            r"\multicolumn{9}{r}{Continued on next page}\\",
            r"\endfoot",
            r"\bottomrule",
            r"\endlastfoot",
            *rows,
            r"\end{longtable}",
            r"\noindent\textit{Structural prior outside this inventory:} "
            r"\texttt{k\_CD8\_T\_vac\_pro} is applied downstream as a noisy, mechanistically linked child of the constitutive intratumoral CD8 proliferation rate; it is not one of the 152 empirical submodel marginals.",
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
    corpus, cohorts, targets = _load_data()
    counts = _scenario_counts(targets, cohorts)
    evidence_record = _evidence_record(corpus, cohorts, targets, counts)
    model_root = Path(
        os.environ.get("MODEL_ROOT", str(ROOT.parent / "qspio-pdac"))
    ).resolve()

    SUPPLEMENT_TABLE_PATH.parent.mkdir(parents=True, exist_ok=True)
    SUPPLEMENT_TABLE_PATH.write_text(
        _render_supplement_table(cohorts, targets), encoding="utf-8"
    )
    SUBMODEL_PRIOR_TABLE_PATH.write_text(
        _render_submodel_prior_inventory(), encoding="utf-8"
    )
    EVIDENCE_NUMBERS_PATH.write_text(
        json.dumps(evidence_record, indent=2) + "\n", encoding="utf-8"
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
    outputs = [
        SUPPLEMENT_TABLE_PATH,
        SUBMODEL_PRIOR_TABLE_PATH,
        EVIDENCE_NUMBERS_PATH,
    ]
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
