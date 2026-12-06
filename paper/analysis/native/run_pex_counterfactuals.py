"""Run post-diagnosis density-scale interventions in the existing 60 patients.

Every patient is evolved once with their original parameters. All branches
restart from that snapshot. Intervention XMLs intentionally differ from the
snapshot's original theta, so we verify the snapshot binding ourselves and use
the CLI's optional-hash restart interface. Snapshot headers are never retagged.
Original and intervention XML hashes are recorded separately.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from campaign.generated import observables  # noqa: E402
from qsp_hpc.cpp.param_xml import ParamXMLRenderer  # noqa: E402
from qsp_hpc.cpp.qsth import QsthHeader, wire_hash  # noqa: E402
from qsp_hpc.cpp.runner import CppRunner, read_binary_trajectory  # noqa: E402

from scripts.model_root import MODEL_ROOT

MODEL = MODEL_ROOT.resolve()
DATA = ROOT / "tmp/pex_counterfactuals"
SELECTION = ROOT / "paper/analysis/longitudinal_biomarker_selection.json"
BINARY = MODEL / "cpp/sim/build/qsp_sim"
TEMPLATE = MODEL / "resources/cpp/param_all.xml"
HEALTHY = MODEL / "resources/cpp/healthy_state.yaml"
DRUGS = MODEL / "resources/cpp/drug_metadata.yaml"
SCENARIOS = {
    "untreated": ROOT / "reduce/scenarios/clinical_progression_day21.yaml",
    "cy_only": ROOT / "paper/figures/longitudinal_biomarker/cyclophosphamide_only_day21.yaml",
    "gvax": MODEL / "scenarios/gvax_neoadjuvant_zheng2022.yaml",
}
CASES = ("original", "renewal_scale_half", "renewal_scale_double", "pex_headroom_half", "pex_headroom_double")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def intervention_parameters(original, case, pex_count, volume):
    altered = dict(original)
    if case.startswith("renewal_scale_"):
        factor = 0.5 if case.endswith("half") else 2.0
        altered["rho_CD8_max"] *= factor
    elif case.startswith("pex_headroom_"):
        factor = 0.5 if case.endswith("half") else 2.0
        capacity = original["rho_pex_max"] * volume + 1.0
        headroom = capacity - pex_count
        if not (volume > 0 and headroom > 0):
            raise ValueError("positive volume and unused progenitor niche required")
        altered["rho_pex_max"] = (pex_count + factor * headroom - 1.0) / volume
        if altered["rho_pex_max"] <= 0:
            raise ValueError("intervention produced nonpositive density scale")
    elif case != "original":
        raise ValueError(f"unknown intervention {case}")
    changed = {k for k in original if altered[k] != original[k]}
    expected = set() if case == "original" else {"rho_CD8_max" if case.startswith("renewal") else "rho_pex_max"}
    if changed != expected:
        raise ValueError(f"intervention changed {changed}, expected {expected}")
    return altered


def derived_trajectories(trajectory, names, params, defaults):
    columns = {name: trajectory[:, i] for i, name in enumerate(names)}
    constants = {k: params.get(k, defaults.get(k, v)) for k, v in observables.CONSTANTS.items()}
    species = observables.observables({name: columns[name] for name in observables.STATES}, constants)
    e, p, x = columns["V_T.CD8"], columns["V_T.CD8_pex"], columns["V_T.CD8_exh"]
    volume, total = species["V_T"], species["CD8_total_T"]
    treg, nucleated = columns["V_T.Treg"], species["nucleated_total_T"]
    return {
        "functional_cd8": e, "progenitor_cd8": p, "terminal_cd8": x,
        "total_cd8": total, "treg": treg, "tumor_volume_ml": volume,
        "cd8_fraction": total / nucleated, "treg_fraction": treg / nucleated,
        "cd8_treg": total / treg,
        "pex_available": 1 - p / (params["rho_pex_max"] * volume + 1),
        "renewal_gate": 1 / (1 + e / (params["rho_CD8_max"] * volume + 1)),
    }


def run_branch(params, xml, snapshot, original_hash, snapshot_hash, output, arm, baseline_species=None):
    if QsthHeader.parse(snapshot).params_hash != wire_hash(original_hash):
        raise ValueError("diagnosis snapshot does not belong to the original theta")
    if sha256(snapshot) != snapshot_hash:
        raise ValueError("diagnosis snapshot changed between branches")
    binary = output.with_suffix(".bin")
    species_path = output.with_suffix(".species.txt")
    comps_path = output.with_suffix(".comps.txt")
    rules_path = output.with_suffix(".rules.txt")
    command = [str(BINARY), "--param", str(xml), "--initial-state", str(snapshot),
               "--binary-out", str(binary), "--species-out", str(species_path),
               "--compartments-out", str(comps_path), "--rules-out", str(rules_path),
               "--t-end-days", "21", "--min-cadence-hours", "6",
               "--scenario", str(SCENARIOS[arm]), "--drug-metadata", str(DRUGS)]
    process = subprocess.run(command, capture_output=True, text=True, timeout=180)
    output.with_suffix(".log").write_text(process.stdout + process.stderr)
    if process.returncode:
        raise RuntimeError(f"simulator exit {process.returncode}: {process.stderr[-500:]}")
    trajectory, header = read_binary_trajectory(binary)
    species = species_path.read_text().splitlines()
    names = species + comps_path.read_text().splitlines() + rules_path.read_text().splitlines()
    if trajectory.shape[1] != len(names) or not np.all(np.isfinite(trajectory)):
        raise ValueError("nonfinite or incomplete simulator output")
    if abs(header.time_days[0]) > 1e-9 or abs(header.time_days[-1] - 21) > 1e-6:
        raise ValueError("trajectory does not span diagnosis to day 21")
    initial = trajectory[0, :len(species)]
    if baseline_species is not None and not np.array_equal(initial, baseline_species):
        raise ValueError("intervention changed the diagnosis species vector")
    # Only the two density scales are changed. Rules depending on them may
    # differ immediately, while all species must remain exactly identical.
    return trajectory, names, header, initial


def run_patient(sample_index, params, manifest_hash):
    folder = DATA / str(sample_index)
    folder.mkdir(parents=True, exist_ok=True)
    record_path = folder / "record.json"
    if record_path.exists():
        record = json.loads(record_path.read_text())
        if record["manifest_hash"] == manifest_hash and record["complete"]:
            return record
    renderer = ParamXMLRenderer(TEMPLATE)
    original_xml = renderer.render(params)
    original_hash = hashlib.sha256(original_xml).hexdigest()
    snapshot = folder / "diagnosis.qsth"
    runner = CppRunner(BINARY, TEMPLATE, healthy_state_yaml=HEALTHY, default_timeout_s=180)
    runner.dump_evolve_state(params, wire_hash(original_hash), snapshot, folder)
    snapshot_hash = sha256(snapshot)
    header = QsthHeader.parse(snapshot)
    rows, trajectory_rows, failures = [], [], []
    baseline_species = None
    pex0 = volume0 = None
    for case in CASES:
        altered = params if case == "original" else intervention_parameters(params, case, pex0, volume0)
        xml = folder / f"{case}.xml"
        xml.write_bytes(renderer.render(altered))
        for arm in SCENARIOS:
            output = folder / f"{case}__{arm}"
            start = time.monotonic()
            try:
                trajectory, names, result_header, initial = run_branch(
                    altered, xml, snapshot, original_hash, snapshot_hash, output, arm, baseline_species
                )
                values = derived_trajectories(trajectory, names, altered, runner.template_defaults)
                if baseline_species is None:
                    baseline_species = initial.copy()
                    pex0, volume0 = values["progenitor_cd8"][0], values["tumor_volume_ml"][0]
                if values["pex_available"].min() < -1e-5:
                    raise ValueError("negative progenitor-niche inflow gate")
                row = {
                    "sample_index": sample_index, "case": case, "arm": arm,
                    "rho_CD8_max": altered["rho_CD8_max"], "rho_pex_max": altered["rho_pex_max"],
                    "diagnosis_time_days": header.t_diagnosis_days,
                    "initial_species_identical": True,
                    "baseline_pex_fraction": pex0 / values["total_cd8"][0],
                    "original_xml_sha256": original_hash, "branch_xml_sha256": sha256(xml),
                    "snapshot_sha256": snapshot_hash, "trajectory_sha256": sha256(output.with_suffix(".bin")),
                    "elapsed_seconds": time.monotonic() - start,
                    "minimum_pex_available": float(values["pex_available"].min()),
                }
                for key, value in values.items():
                    row[f"{key}__day0"] = float(value[0])
                    row[f"{key}__day21"] = float(value[-1])
                rows.append(row)
                trajectory_rows.append({"sample_index": sample_index, "case": case, "arm": arm,
                                        "time": result_header.time_days.tolist(),
                                        **{key: value.tolist() for key, value in values.items()}})
            except Exception as exc:
                failures.append({"case": case, "arm": arm, "error": str(exc)})
                if baseline_species is None:
                    raise
    pd.DataFrame(trajectory_rows).to_parquet(folder / "derived_trajectories.parquet", index=False)
    record = {"sample_index": sample_index, "manifest_hash": manifest_hash,
              "complete": len(rows) == len(CASES) * len(SCENARIOS), "rows": rows, "failures": failures}
    record_path.write_text(json.dumps(record, indent=2) + "\n")
    return record


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=60, help="first n patients from the previously frozen selection")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    selection = json.loads(SELECTION.read_text())
    if not 1 <= args.n <= len(selection["sample_indices"]):
        raise ValueError("n must be within the frozen 60-patient selection")
    if sha256(BINARY) != selection["qsp_sim_sha256"]:
        raise ValueError("simulator differs from the released longitudinal analysis")
    theta_path = ROOT / "artifacts/exact_treatment_pool/theta.csv"
    if sha256(theta_path) != selection["theta_pool_sha256"]:
        raise ValueError("patient parameter pool differs from the frozen selection")
    indices = selection["sample_indices"][:args.n]
    theta = pd.read_csv(theta_path).set_index("sample_index").loc[indices]
    manifest = {
        "protocol": "post-diagnosis-density-scale-counterfactual-v1",
        "script_sha256": sha256(Path(__file__)), "selection_sha256": sha256(SELECTION),
        "binary_sha256": sha256(BINARY), "template_sha256": sha256(TEMPLATE),
        "healthy_state_sha256": sha256(HEALTHY), "drug_metadata_sha256": sha256(DRUGS),
        "theta_pool_sha256": sha256(theta_path), "observables_sha256": sha256(Path(observables.__file__)),
        "scenarios": {k: {"path": str(v), "sha256": sha256(v)} for k, v in SCENARIOS.items()},
        "cases": list(CASES), "snapshot_policy": "original-theta diagnosis snapshot, identical species in every branch",
        "restart_hash_policy": "original snapshot header and SHA verified explicitly; branch XML hashes recorded separately; no snapshot retagging",
        "pex_intervention": "halve/double unused absolute niche capacity at diagnosis, preserving positive initial inflow gate",
    }
    manifest_hash = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    records = []
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(run_patient, int(index), theta.loc[index].to_dict(), manifest_hash): index for index in indices}
        for future in as_completed(futures):
            index = futures[future]
            try:
                record = future.result()
                records.append(record)
                print(f"{len(records)}/{len(indices)} patient {index}: {len(record['rows'])}/15 branches; {len(record['failures'])} failures", flush=True)
            except Exception as exc:
                records.append({"sample_index": int(index), "complete": False, "rows": [], "failures": [{"error": str(exc)}]})
                print(f"{len(records)}/{len(indices)} patient {index}: FAILED {exc}", flush=True)
    rows = [row for record in records for row in record["rows"]]
    out = ROOT / "paper/analysis/pex_counterfactual_endpoints.csv"
    pd.DataFrame(rows).sort_values(["sample_index", "case", "arm"]).to_csv(out, index=False)
    summary = {"manifest": manifest, "manifest_hash": manifest_hash,
               "population_id": selection["population_id"], "sample_indices": indices,
               "n_requested": len(indices), "n_complete": sum(r["complete"] for r in records),
               "n_successful_branches": len(rows), "failures": [r for r in records if not r["complete"]]}
    (ROOT / "paper/analysis/pex_counterfactual_run.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k:summary[k] for k in ["n_requested", "n_complete", "n_successful_branches"]}), flush=True)


if __name__ == "__main__":
    main()
