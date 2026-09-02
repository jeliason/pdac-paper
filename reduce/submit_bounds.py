#!/usr/bin/env python
"""Submit the auxiliary natural-history run used to learn diagnosis bounds."""

from __future__ import annotations

import argparse
import json
import tempfile
from pathlib import Path

import yaml

from qsp_hpc.batch.hpc_job_manager import HPCJobManager


MODEL = Path(__file__).resolve().parents[2] / "qspio-pdac"
ARM = "diagnosis_bounds"
CADENCE_DAYS = 20.0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pool-dir", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--model-root", type=Path, default=MODEL)
    ap.add_argument("--cpp-branch", default=None)
    ap.add_argument("--jobs-per-chunk", type=int, default=100)
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--start-offset", type=int, default=0)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    model = args.model_root.resolve()
    scenario = model / "scenarios" / f"{ARM}.yaml"
    drug = model / "resources/cpp/drug_metadata.yaml"
    healthy = model / "resources/cpp/healthy_state.yaml"
    for path in (scenario, drug, healthy):
        if not path.exists():
            raise SystemExit(f"missing {path}")

    jm = HPCJobManager(verbose=True)
    if args.cpp_branch:
        jm.config.cpp_branch = args.cpp_branch
    n = args.n
    if n is None:
        status, out = jm.transport.exec(f'cat "{args.pool_dir}/pool_meta.json"')
        if status:
            raise SystemExit(out)
        n = int(json.loads(out)["n_total"]) - args.start_offset

    print(f"{ARM}: {n} draws from offset {args.start_offset}, "
          f"{CADENCE_DAYS:g}-day cadence")
    if args.dry_run:
        return

    config = yaml.safe_load(healthy.read_text())
    config["evolve"]["healthy_state_only"] = True
    with tempfile.TemporaryDirectory() as tmp:
        healthy_bounds = Path(tmp) / "healthy_state_bounds.yaml"
        healthy_bounds.write_text(yaml.safe_dump(config, sort_keys=False))
        jm.begin_deferred_shared_uploads()
        scenario_remote = jm.upload_shared_scenario_yaml(str(scenario))
        drug_remote = jm.upload_shared_drug_metadata_yaml(str(drug))
        healthy_remote = jm.upload_shared_healthy_state(str(healthy_bounds))
        jm.flush_shared_uploads()

    info = jm.submit_cpp_jobs(
        samples_csv="", samples_csv_remote=f"{args.pool_dir}/theta.csv",
        num_simulations=n, simulation_pool_id=f"{args.tag}_{ARM}",
        scenario=ARM, scenario_yaml_remote=scenario_remote,
        drug_metadata_yaml_remote=drug_remote,
        healthy_state_yaml_remote=healthy_remote,
        t_end_days=7300.0, min_cadence_hours=24.0 * CADENCE_DAYS,
        jobs_per_chunk=args.jobs_per_chunk, per_sim_timeout_s=900.0,
        samples_start_offset=args.start_offset, evolve_cache=False,
    )
    print(info)


if __name__ == "__main__":
    main()
