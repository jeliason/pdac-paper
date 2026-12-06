"""Summarize the fixed-diagnosis-state density-scale intervention pilot."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp/matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / "tmp/cache"))
from paper.analysis.native.run_pex_counterfactuals import CASES, DATA, SELECTION, sha256  # noqa: E402

OUT = Path(__file__).resolve().parent
LABELS = {
    "original": "Original",
    "renewal_scale_half": "CD8 renewal scale × 0.5",
    "renewal_scale_double": "CD8 renewal scale × 2",
    "pex_headroom_half": "Unused progenitor niche × 0.5",
    "pex_headroom_double": "Unused progenitor niche × 2",
}


def quantiles(values):
    values = np.asarray(values, float)
    if not np.all(np.isfinite(values)):
        raise ValueError("summary contains nonfinite values")
    return dict(zip(("q10", "median", "q90"), np.quantile(values, [.1, .5, .9]).tolist()))


def validate_endpoints(frame, run):
    if run["n_complete"] != run["n_requested"]:
        raise ValueError("pilot contains incomplete patients; review failures before summarizing")
    if len(frame) != run["n_requested"] * 15 or frame.duplicated(["sample_index", "case", "arm"]).any():
        raise ValueError("pilot is not a complete paired intervention design")
    if set(frame.sample_index) != set(run["sample_indices"]):
        raise ValueError("patient identities differ from the recorded run")
    if not frame.initial_species_identical.all() or (frame.minimum_pex_available < -1e-5).any():
        raise ValueError("baseline matching or niche-gate validation failed")
    if run["manifest"]["script_sha256"] != sha256(OUT / "run_pex_counterfactuals.py"):
        raise ValueError("runner has changed since the recorded simulations")
    for sample_index, g in frame.groupby("sample_index"):
        if g.snapshot_sha256.nunique() != 1 or g.original_xml_sha256.nunique() != 1:
            raise ValueError("branches do not share original snapshot provenance")
        original = g[(g.case == "original") & (g.arm == "untreated")].iloc[0]
        for _, row in g.iterrows():
            if row.case.startswith("pex_headroom"):
                factor = .5 if row.case.endswith("half") else 2
                volume = original.tumor_volume_ml__day0
                pex = original.progenitor_cd8__day0
                old_headroom = original.rho_pex_max * volume + 1 - pex
                new_headroom = row.rho_pex_max * volume + 1 - pex
                if not np.isclose(new_headroom, factor * old_headroom, rtol=1e-10):
                    raise ValueError("recorded niche intervention did not change the requested headroom")
            for key in ("functional_cd8", "progenitor_cd8", "terminal_cd8", "treg", "tumor_volume_ml"):
                if row[f"{key}__day0"] != original[f"{key}__day0"]:
                    raise ValueError("recorded baseline differs between branches")


def check_reproduction(frame):
    errors = []
    original = frame[frame.case == "original"].set_index(["sample_index", "arm"])
    for arm in ("untreated", "cy_only", "gvax"):
        old = pd.read_parquet(ROOT / f"tmp/longitudinal_biomarker_data/{arm}.parquet")
        for _, row in old.iterrows():
            key = (int(row.sample_index), arm)
            if key not in original.index:
                continue
            actual = original.loc[key]
            for species, endpoint in (("V_T.CD8", "functional_cd8"), ("V_T.CD8_pex", "progenitor_cd8"), ("V_T.Treg", "treg")):
                expected = np.interp(21, np.asarray(row.time, float), np.asarray(row[species], float))
                errors.append(abs(actual[f"{endpoint}__day21"] - expected) / max(abs(expected), 1e-12))
    maximum = max(errors)
    if len(errors) != len(original) * 3 or maximum > 1e-3:
        raise ValueError(f"original trajectories were not reproduced: maximum relative error {maximum}")
    return {"n_endpoint_checks": len(errors), "maximum_relative_error": float(maximum)}


def contrasts(frame):
    p = frame.pivot(index=["sample_index", "case"], columns="arm")
    result = pd.DataFrame(index=p.index)
    result["baseline_pex_fraction"] = p["baseline_pex_fraction"]["untreated"]
    for arm in ("cy_only", "gvax"):
        result[f"{arm}_balance_log2"] = np.log2(p["cd8_treg__day21"][arm] / p["cd8_treg__day21"]["untreated"])
        for endpoint in ("total_cd8", "functional_cd8", "progenitor_cd8", "terminal_cd8", "treg", "cd8_fraction"):
            result[f"{arm}_{endpoint}_difference"] = p[f"{endpoint}__day21"][arm] - p[f"{endpoint}__day21"]["untreated"]
    result["gvax_increment_balance_log2"] = result.gvax_balance_log2 - result.cy_only_balance_log2
    original = result.xs("original", level="case")
    for column in list(result):
        if column != "baseline_pex_fraction":
            matched_original = result.index.get_level_values("sample_index").map(original[column])
            result[f"{column}_interaction"] = result[column].to_numpy() - np.asarray(matched_original)
    return result.reset_index()


def summarize(frame, result):
    original = result[result.case == "original"].set_index("sample_index")
    summaries = []
    for case in CASES:
        g = result[result.case == case].set_index("sample_index").loc[original.index]
        baseline = frame[(frame.case == case) & (frame.arm == "untreated")].set_index("sample_index").loc[original.index]
        original_baseline = frame[(frame.case == "original") & (frame.arm == "untreated")].set_index("sample_index").loc[original.index]
        summaries.append({
            "case": case, "label": LABELS[case], "n_patients": len(g),
            "spearman_baseline_pex_vs_gvax_balance": float(spearmanr(g.baseline_pex_fraction, g.gvax_balance_log2).statistic),
            "gvax_balance_log2": quantiles(g.gvax_balance_log2),
            "gvax_balance_interaction_log2": quantiles(g.gvax_balance_log2_interaction),
            "gvax_balance_interaction_percent": quantiles(100 * (np.exp2(g.gvax_balance_log2_interaction) - 1)),
            "cy_only_balance_interaction_log2": quantiles(g.cy_only_balance_log2_interaction),
            "gvax_increment_balance_interaction_log2": quantiles(g.gvax_increment_balance_log2_interaction),
            "gvax_total_cd8_difference": quantiles(g.gvax_total_cd8_difference),
            "gvax_total_cd8_difference_interaction": quantiles(g.gvax_total_cd8_difference_interaction),
            "gvax_functional_cd8_difference_interaction": quantiles(g.gvax_functional_cd8_difference_interaction),
            "initial_pex_gate_ratio": quantiles(baseline.pex_available__day0 / original_baseline.pex_available__day0),
            "initial_renewal_gate_ratio": quantiles(baseline.renewal_gate__day0 / original_baseline.renewal_gate__day0),
            "rho_pex_max_ratio": quantiles(baseline.rho_pex_max / original_baseline.rho_pex_max),
        })
    return summaries


def plot(summary, result):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Serif", "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    blue, orange = "#2166C1", "#C46B20"
    changed = summary[1:]
    short = ["CD8 scale × 0.5", "CD8 scale × 2", "Unused niche × 0.5", "Unused niche × 2"]
    for ax, key, scale, title, xlabel in [
        (axes[0], "gvax_balance_interaction_log2", 1, "A  Change in relative treatment contrast", "Change in log2 CD8/Treg contrast"),
        (axes[1], "gvax_total_cd8_difference_interaction", 1e-6, "B  Change in the absolute CD8 increment", "Change in added CD8 cells (millions)"),
    ]:
        for i,row in enumerate(changed):
            q=row[key]; color=blue if i<2 else orange
            ax.errorbar(q["median"]*scale, i, xerr=[[(q["median"]-q["q10"])*scale],[(q["q90"]-q["median"])*scale]],fmt="o",color=color,capsize=3)
        ax.set_yticks(range(4),short); ax.set_ylim(3.5,-.5)
        ax.axvline(0,color="#777777",ls="--",lw=.7)
        ax.set_xlabel(xlabel+"\nMedian and central 80% patient range")
        ax.set_title(title,loc="left",fontsize=12)
    fig.savefig(OUT / "pex_counterfactual_diagnostics.png",dpi=180,bbox_inches="tight")
    plt.close(fig)


def main():
    run_path=OUT / "pex_counterfactual_run.json"
    endpoint_path=OUT / "pex_counterfactual_endpoints.csv"
    run=json.loads(run_path.read_text());frame=pd.read_csv(endpoint_path)
    validate_endpoints(frame,run)
    reproduction=check_reproduction(frame)
    result=contrasts(frame)
    summary=summarize(frame,result)
    result.to_csv(OUT / "pex_counterfactual_patient_contrasts.csv",index=False)
    report={"population_id":run["population_id"], "n_patients":run["n_requested"],
            "scope":"existing representative population; patient quantiles are not posterior uncertainty intervals",
            "provenance":{"run_sha256":sha256(run_path),"endpoints_sha256":sha256(endpoint_path),"analysis_script_sha256":sha256(Path(__file__)),"selection_sha256":sha256(SELECTION)},
            "baseline_species_match":bool(frame.initial_species_identical.all()),
            "minimum_pex_available":float(frame.minimum_pex_available.min()),
            "original_run_reproduction":reproduction,"cases":summary}
    (OUT / "pex_counterfactual_summary.json").write_text(json.dumps(report,indent=2)+"\n")
    write_review(report)
    plot(summary,result)
    for row in summary:
        print(row["case"],"interaction",row["gvax_balance_interaction_log2"],"rho",row["spearman_baseline_pex_vs_gvax_balance"],"CD8 interaction",row["gvax_total_cd8_difference_interaction"])
    print("Reproduction:",reproduction)


def write_review(report):
    lines = [
        "# Fixed-baseline CD8 renewal and progenitor-niche intervention pilot",
        "",
        "Completed 19 November 2026. The pilot uses the previously selected 60 patients",
        "from posterior population 60. It tests whether changing two density-dependent",
        "mechanisms after diagnosis changes the relative treatment contrast or its",
        "association with the baseline progenitor-exhausted fraction of total CD8.",
        "",
        "The interventions produced little change in the median relative CD8/Treg",
        "contrast. Changing CD8 renewal saturation had a clearer effect on the absolute",
        "CD8 increment. The baseline-fraction correlation remained similar in every",
        "setting. These are results from one representative population, with patient",
        "ranges describing heterogeneity rather than posterior uncertainty.",
        "",
        "## Experimental design",
        "",
        "Each patient was evolved to diagnosis once using the original parameters.",
        "The complete diagnosis snapshot was then reused for all five settings and",
        "three arms: untreated progression, cyclophosphamide alone, and GVAX plus",
        "cyclophosphamide. Only one density parameter was changed per intervention.",
        "All 900 branches preserved the initial species vector exactly.",
        "",
        "- CD8 renewal scale: half or twice `rho_CD8_max`. A smaller value makes",
        "  local renewal more strongly saturated at a given functional-CD8 density.",
        "- Progenitor niche: half or twice the unused absolute niche space at diagnosis",
        "  by changing `rho_pex_max`. This is not a direct half/double perturbation of",
        "  that parameter. Directly halving capacity would overfill the niche in",
        "  43 of the 60 frozen baseline states and make the model's inflow gate negative.",
        "",
        "For progenitor count P, tumor volume V, and original density rho, unused",
        "space is H = rho × V + 1 cell − P. The intervention sets",
        "rho_new = (P + factor × H − 1 cell)/V, with factor 0.5 or 2.",
        "",
        "The primary contrast is log2[(CD8/Treg)_GVAX+Cy / (CD8/Treg)_untreated].",
        "The intervention effect subtracts the same patient's original contrast",
        "from their perturbed contrast. Absolute CD8 effects similarly compare",
        "the paired difference GVAX+Cy minus untreated, then subtract its original value.",
        "",
        "## Results",
        "",
        "| Setting | Median change in log2 CD8/Treg contrast | Median change in absolute CD8 increment (millions) | Baseline-fraction correlation |",
        "| --- | ---: | ---: | ---: |",
    ]
    for row in report["cases"]:
        effect=row["gvax_balance_interaction_log2"]["median"]
        count=row["gvax_total_cd8_difference_interaction"]["median"]/1e6
        rho=row["spearman_baseline_pex_vs_gvax_balance"]
        lines.append(f"| {row['label']} | {effect:+.5g} | {count:+.4g} | {rho:.3f} |")
    lines += [
        "",
        "The original median relative contrast was 1.030 log2 units. The central",
        "80% patient ranges for the intervention effects are shown in",
        "`pex_counterfactual_diagnostics.png` and recorded in the summary JSON.",
        "",
        "Changing unused niche space altered the intended inflow gate substantially:",
        "the median initial gate ratio was approximately 0.52 for halving unused",
        "space and 1.85 for doubling it. Nevertheless, median treatment-contrast",
        "changes were smaller than 0.0001 log2 units. Some patients had larger effects,",
        "so the per-patient distributions should accompany this median result.",
        "",
        "Changing the CD8 renewal scale shifted the median paired absolute CD8",
        "increment by approximately −9.3 million or +10.3 million cells. Its median",
        "effect on the relative contrast was about −0.013 or +0.012 log2 units.",
        "These mechanisms affect both untreated and treated trajectories, which helps",
        "explain why changes in cell numbers need not yield comparable changes in",
        "their relative treatment contrast.",
        "",
        "## Interpretation and next question",
        "",
        "This pilot establishes sensitivity to these specific post-diagnosis",
        "interventions. It does not establish that a mechanism is absent merely",
        "because the rank correlation persists: applying a common scaling can preserve",
        "patient ordering, and the original baseline composition remains fixed.",
        "",
        "The results do not support unused progenitor-niche space as a strong",
        "determinant of the median relative treatment contrast over the tested range.",
        "CD8 renewal saturation does influence the absolute cellular increment.",
        "The population-wide abundance adjustment and absolute-versus-relative",
        "decomposition remain the clearest explanation of why the baseline fraction",
        "associates with a larger fold change. A direct test of baseline composition",
        "or vaccine-dependent renewal would address the remaining biological question.",
        "",
        "## Validation and reproduction",
        "",
        "All 60 patients completed all 15 branches. All sampled progenitor inflow",
        "gates remained nonnegative. The original runs reproduced 540 saved day-21",
        f"cell-count endpoints with maximum relative error {report['original_run_reproduction']['maximum_relative_error']:.3g}.",
        "Snapshot headers and hashes were verified against the original parameter",
        "XML. Intervention XML hashes were recorded separately, without retagging",
        "the original snapshots. All parameter and species checks are repeated by",
        "the summary script.",
        "",
        "```sh",
        ".venv/bin/python -m paper.analysis.native.run_pex_counterfactuals --n 60 --workers 4",
        ".venv/bin/python paper/analysis/summarize_pex_counterfactuals.py",
        "```",
        "",
        "Run inputs, hashes, case definitions, and completion counts are in",
        "`pex_counterfactual_run.json`. Endpoints and patient-level paired contrasts",
        "are in `pex_counterfactual_endpoints.csv` and",
        "`pex_counterfactual_patient_contrasts.csv`. Raw restart snapshots and",
        "trajectories are retained under `tmp/pex_counterfactuals/`.",
        "",
    ]
    (OUT / "PEX_COUNTERFACTUAL_REVIEW.md").write_text("\n".join(lines))


if __name__=="__main__":
    main()
