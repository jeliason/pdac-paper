"""Fixed-diagnosis sensitivity of the vaccine-specific tumor CD8 proliferation rate.

Original and changed branches restart from one original-theta diagnosis snapshot.
Snapshot binding is explicitly verified by the shared runner; snapshots are never
retagged to altered parameters. Raw trajectories are cached outside Git under tmp/.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp/matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / "tmp/cache"))

from paper.analysis.native import run_pex_counterfactuals as shared  # noqa: E402

OUT = Path(__file__).resolve().parent
DATA = ROOT / "tmp/gvax_proliferation_sensitivity"
FACTORS = {"original": 1.0, "half": 0.5, "double": 2.0}
ARMS = ("cy_only", "gvax")
PARAMETER = "k_CD8_T_vac_pro"
ENDPOINTS = ("total_cd8", "functional_cd8", "progenitor_cd8", "terminal_cd8", "treg", "cd8_fraction")


def intervention(original, factor):
    if factor not in FACTORS.values() or not np.isfinite(original[PARAMETER]) or original[PARAMETER] <= 0:
        raise ValueError("positive original rate and a prespecified factor required")
    changed = dict(original)
    changed[PARAMETER] *= factor
    expected = set() if factor == 1 else {PARAMETER}
    if {key for key in original if original[key] != changed[key]} != expected:
        raise ValueError("intervention changed unexpected parameters")
    return changed


def run_patient(sample_index, params, manifest_hash):
    folder = DATA / str(sample_index)
    folder.mkdir(parents=True, exist_ok=True)
    record_path = folder / "record.json"
    if record_path.exists():
        record = json.loads(record_path.read_text())
        if record["manifest_hash"] == manifest_hash and record["complete"]:
            return record
    renderer = shared.ParamXMLRenderer(shared.TEMPLATE)
    xml_bytes = renderer.render(params)
    original_hash = hashlib.sha256(xml_bytes).hexdigest()
    snapshot = folder / "diagnosis.qsth"
    runner = shared.CppRunner(shared.BINARY, shared.TEMPLATE,
                              healthy_state_yaml=shared.HEALTHY, default_timeout_s=180)
    runner.dump_evolve_state(params, shared.wire_hash(original_hash), snapshot, folder)
    snapshot_hash = shared.sha256(snapshot)
    baseline_species = None
    rows = []
    for case, factor in FACTORS.items():
        altered = intervention(params, factor)
        xml = folder / f"{case}.xml"
        xml.write_bytes(renderer.render(altered))
        for arm in ARMS:
            output = folder / f"{case}__{arm}"
            trajectory, names, header, initial = shared.run_branch(
                altered, xml, snapshot, original_hash, snapshot_hash, output, arm, baseline_species)
            if baseline_species is None:
                baseline_species = initial.copy()
            values = shared.derived_trajectories(trajectory, names, altered, runner.template_defaults)
            if values["pex_available"].min() < -1e-5:
                raise ValueError("negative progenitor-niche gate")
            row = {"sample_index": sample_index, "case": case, "factor": factor, "arm": arm,
                   PARAMETER: altered[PARAMETER], "initial_species_identical": True,
                   "original_xml_sha256": original_hash, "branch_xml_sha256": shared.sha256(xml),
                   "snapshot_sha256": snapshot_hash,
                   "trajectory_sha256": shared.sha256(output.with_suffix(".bin")),
                   "minimum_pex_available": float(values["pex_available"].min())}
            for key, value in values.items():
                row[f"{key}__day0"] = float(value[0])
                row[f"{key}__day21"] = float(value[-1])
            rows.append(row)
    record = {"manifest_hash": manifest_hash, "complete": True, "rows": rows}
    record_path.write_text(json.dumps(record, indent=2) + "\n")
    return record


def paired_contrasts(frame):
    if frame.duplicated(["sample_index", "case", "arm"]).any():
        raise ValueError("duplicate branches")
    expected = {(int(i), c, a) for i in frame.sample_index.unique() for c in FACTORS for a in ARMS}
    if set(frame[["sample_index", "case", "arm"]].itertuples(index=False, name=None)) != expected:
        raise ValueError("incomplete paired design")
    p = frame.pivot(index=["sample_index", "case"], columns="arm")
    result = pd.DataFrame(index=p.index)
    if (p["cd8_treg__day21"] <= 0).any().any():
        raise ValueError("positive CD8/Treg balance required")
    result["vaccine_balance_log2"] = np.log2(p["cd8_treg__day21"]["gvax"] / p["cd8_treg__day21"]["cy_only"])
    for endpoint in ENDPOINTS:
        result[f"vaccine_{endpoint}_difference"] = p[f"{endpoint}__day21"]["gvax"] - p[f"{endpoint}__day21"]["cy_only"]
    original = result.xs("original", level="case")
    for column in list(result):
        result[f"{column}_interaction"] = result[column].to_numpy() - result.index.get_level_values("sample_index").map(original[column]).to_numpy()
    return result.reset_index()


def quantiles(values):
    values = np.asarray(values, float)
    if not np.isfinite(values).all():
        raise ValueError("nonfinite summary values")
    return dict(zip(("q10", "median", "q90"), np.quantile(values, [.1, .5, .9]).tolist()))


def validate(frame, indices):
    if set(frame.sample_index) != set(indices) or not frame.initial_species_identical.all():
        raise ValueError("patient identity or initial-state matching failed")
    if not np.isfinite(frame.select_dtypes(include="number")).all().all():
        raise ValueError("nonfinite endpoints")
    errors, cy_errors = [], []
    reference = pd.read_csv(OUT / "pex_counterfactual_endpoints.csv")
    reference = reference[reference.case == "original"].set_index(["sample_index", "arm"])
    for sample_index, group in frame.groupby("sample_index"):
        if group.snapshot_sha256.nunique() != 1 or group.original_xml_sha256.nunique() != 1:
            raise ValueError("branches do not share original-state provenance")
        original = group[(group.case == "original") & (group.arm == "cy_only")].iloc[0]
        for _, row in group.iterrows():
            if not np.isclose(row[PARAMETER], original[PARAMETER] * FACTORS[row.case], rtol=1e-12):
                raise ValueError("incorrect rate scaling")
            for column in [c for c in frame if c.endswith("__day0")]:
                if row[column] != original[column]:
                    raise ValueError("baseline endpoint changed")
            for endpoint in ENDPOINTS:
                key = f"{endpoint}__day21"
                if row.case == "original":
                    old = reference.loc[(sample_index, row.arm), key]
                    errors.append(abs(row[key] - old) / max(abs(old), 1e-12))
                if row.arm == "cy_only":
                    cy_errors.append(abs(row[key] - original[key]) / max(abs(original[key]), 1e-12))
    if max(errors) > 1e-8 or max(cy_errors) > 1e-8:
        raise ValueError("original reproduction or vaccine-absent control failed")
    return {"original_endpoint_checks": len(errors), "maximum_original_relative_error": max(errors),
            "vaccine_absent_control_checks": len(cy_errors), "maximum_cy_only_relative_change": max(cy_errors)}


def plot(summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Serif", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4), constrained_layout=True)
    for ax, key, scale, title, xlabel in [
        (axes[0], "vaccine_balance_log2_interaction", 1, "A  Relative vaccine effect", "Change in log2 CD8/Treg vaccine effect"),
        (axes[1], "vaccine_total_cd8_difference_interaction", 1e-6, "B  Absolute vaccine effect", "Change in vaccine-added CD8 cells\n(millions)")]:
        for y, case in enumerate(("half", "double")):
            q = summary[case][key]
            ax.errorbar(q["median"] * scale, y,
                        xerr=[[(q["median"] - q["q10"]) * scale], [(q["q90"] - q["median"]) * scale]],
                        fmt="o", capsize=3, color="#2166C1")
        ax.set_yticks([0, 1], ["Vaccine proliferation × 0.5", "Vaccine proliferation × 2"])
        ax.set_ylim(1.5, -.5)
        ax.axvline(0, color="#777777", ls="--", lw=.8)
        ax.set_title(title, loc="left", fontsize=12)
        ax.set_xlabel(xlabel + "\nMedian and central 80% patient range")
    fig.savefig(OUT / "gvax_proliferation_sensitivity.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def summarize(frame, manifest, indices):
    validation = validate(frame, indices)
    contrasts = paired_contrasts(frame)
    contrasts.to_csv(OUT / "gvax_proliferation_patient_contrasts.csv", index=False)
    summary = {case: {column: quantiles(group[column]) for column in contrasts
                     if column not in ("sample_index", "case")}
               for case, group in contrasts.groupby("case")}
    report = {"population_id": manifest["population_id"], "n_patients": len(indices),
              "n_successful_branches": len(frame), "scope": "one representative population; ranges describe patients, not posterior uncertainty",
              "comparison": "GVAX plus cyclophosphamide versus cyclophosphamide alone at day 21",
              "validation": validation, "cases": summary, "manifest": manifest,
              "endpoints_sha256": shared.sha256(OUT / "gvax_proliferation_endpoints.csv")}
    (OUT / "gvax_proliferation_summary.json").write_text(json.dumps(report, indent=2) + "\n")
    plot(summary)
    lines = ["# GVAX-specific tumor CD8 proliferation sensitivity", "",
             "The same frozen patients restart from their original diagnosis states.",
             "Only k_CD8_T_vac_pro changes. Each setting is simulated under Cy alone",
             "and GVAX plus Cy. The vaccine effect compares those two arms at day 21.",
             "Effects below subtract each patient's original vaccine effect before summarizing.", "",
             "| Rate factor | Median change in log2 CD8/Treg vaccine effect (80% patient range) | Median change in vaccine-added CD8 cells, millions (80% patient range) |",
             "| --- | --- | --- |"]
    for case in ("half", "double"):
        q = summary[case]["vaccine_balance_log2_interaction"]
        c = summary[case]["vaccine_total_cd8_difference_interaction"]
        lines.append(f"| {FACTORS[case]} | {q['median']:+.4f} ({q['q10']:+.4f}, {q['q90']:+.4f}) | {c['median']/1e6:+.3f} ({c['q10']/1e6:+.3f}, {c['q90']/1e6:+.3f}) |")
    lines += ["", f"Patients: {len(indices)}; successful branches: {len(frame)}.",
              "These are patient ranges in one representative population, not posterior uncertainty intervals.",
              "This tests sensitivity to one implemented vaccine route; it does not estimate its biological causal effect or an additive fraction of the total response.", "",
              "Reproduce: make paper-gvax-proliferation", "", "Validation:", "", json.dumps(validation, indent=2)]
    (OUT / "GVAX_PROLIFERATION_REVIEW.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({"validation": validation, "cases": summary}, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=60)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    selection = json.loads(shared.SELECTION.read_text())
    if not 1 <= args.n <= len(selection["sample_indices"]) or args.workers < 1:
        raise ValueError("invalid patient count or worker count")
    theta_path = ROOT / "artifacts/exact_treatment_pool/theta.csv"
    if shared.sha256(shared.BINARY) != selection["qsp_sim_sha256"] or shared.sha256(theta_path) != selection["theta_pool_sha256"]:
        raise ValueError("binary or parameter pool differs from the frozen selection")
    indices = selection["sample_indices"][:args.n]
    theta = pd.read_csv(theta_path).set_index("sample_index").loc[indices]
    manifest = {"protocol": "fixed-diagnosis-gvax-proliferation-v1", "population_id": selection["population_id"],
                "script_sha256": shared.sha256(Path(__file__)), "shared_runner_sha256": shared.sha256(Path(shared.__file__)),
                "selection_sha256": shared.sha256(shared.SELECTION), "binary_sha256": shared.sha256(shared.BINARY),
                "theta_sha256": shared.sha256(theta_path), "template_sha256": shared.sha256(shared.TEMPLATE),
                "healthy_state_sha256": shared.sha256(shared.HEALTHY), "drug_metadata_sha256": shared.sha256(shared.DRUGS),
                "observables_sha256": shared.sha256(Path(shared.observables.__file__)),
                "reference_endpoints_sha256": shared.sha256(OUT / "pex_counterfactual_endpoints.csv"),
                "scenarios": {arm: {"path": str(shared.SCENARIOS[arm]), "sha256": shared.sha256(shared.SCENARIOS[arm])} for arm in ARMS},
                "parameter": PARAMETER, "factors": FACTORS,
                "snapshot_policy": "original-theta binding explicitly verified; branch XML hashes recorded; no retagging"}
    manifest_hash = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    records = []
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        jobs = {executor.submit(run_patient, int(i), theta.loc[i].to_dict(), manifest_hash): i for i in indices}
        for future in as_completed(jobs):
            records.append(future.result())
            print(f"{len(records)}/{len(indices)} patients complete", flush=True)
    frame = pd.DataFrame([row for record in records for row in record["rows"]]).sort_values(["sample_index", "case", "arm"])
    frame.to_csv(OUT / "gvax_proliferation_endpoints.csv", index=False)
    summarize(frame, manifest, indices)


if __name__ == "__main__":
    main()
