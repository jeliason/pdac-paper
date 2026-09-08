#!/usr/bin/env python
"""Submit the campaign as ONE fused array. Runs locally, control traffic only.

``submit_cpp_fused_jobs`` evolves each theta once and runs every arm from that
state, instead of one array per arm each redoing the burn-in. Failures in the
campaign smoke test were overwhelmingly properties of theta rather than the
arm, so both the computational cost and failures are concentrated in burn-in.

``t_end_days`` is one fallback for the fused set; each scenario YAML overrides
it. The fallback is therefore derived from those same YAMLs, not repeated here.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from qsp_hpc.batch.hpc_job_manager import HPCJobManager

# The four simulated arms. One trajectory per arm serves every readout time that
# arm carries, so the campaign is four arms per draw, not one per (cohort, time).
ARMS = [
    "baseline_no_treatment",
    "clinical_progression",
    "gvax_neoadjuvant_zheng2022",
    "gvax_nivo_neoadjuvant_zheng2022",
]
CADENCE_HOURS = 12.0
PAPER_SCENARIO_OVERRIDES = {
    "clinical_progression": Path(__file__).resolve().parent
    / "scenarios"
    / "clinical_progression_day21.yaml",
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pool-dir", required=True,
                    help="remote dir holding theta.csv and pool_meta.json")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--cpp-branch", default=None,
                    help="pdac-build branch to build qsp_sim from; must be PUSHED")
    ap.add_argument("--scenarios-dir", default="scenarios")
    # Relative to the repo root, not absolute: these get uploaded, and a path
    # baked to one machine's checkout is not a default anyone else can use.
    ap.add_argument("--resources-dir", default="resources/cpp")
    ap.add_argument("--model-structure", default="model_structure.json")
    ap.add_argument("--jobs-per-chunk", type=int, default=100)
    ap.add_argument("--arms", default=None, help="comma-separated subset")
    ap.add_argument("--n", type=int, default=None,
                    help="simulate only the first n draws (smoke run)")
    ap.add_argument("--start-offset", type=int, default=0,
                    help="skip the first n draws, e.g. to extend an existing pool")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-prune-pools", action="store_true",
                    help="skip the startup prune of stale simulation pools")
    ap.add_argument("--pool-retention-days", type=float, default=3.0,
                    help="age threshold for the startup pool prune (default 3)")
    args = ap.parse_args()

    res = Path(args.resources_dir)
    drug_yaml, healthy_yaml = res / "drug_metadata.yaml", res / "healthy_state.yaml"
    model_structure = Path(args.model_structure)
    arms = args.arms.split(",") if args.arms else list(ARMS)
    for a in arms:
        if a not in ARMS:
            raise SystemExit(f"unknown arm {a!r}; known: {ARMS}")
    scen_yamls = {
        arm: PAPER_SCENARIO_OVERRIDES.get(
            arm, Path(args.scenarios_dir) / f"{arm}.yaml"
        )
        for arm in arms
    }
    for p in [drug_yaml, healthy_yaml, model_structure, *scen_yamls.values()]:
        if not p.exists():
            raise SystemExit(f"missing {p}; run from the pdac-build repo root")
    t_end_days = max(
        float(yaml.safe_load(path.read_text())["sim_config"]["stop_time"])
        for path in scen_yamls.values()
    )

    jm = HPCJobManager(verbose=True)
    if args.cpp_branch:
        jm.config.cpp_branch = args.cpp_branch
    if args.jobs_per_chunk:
        jm.config.jobs_per_chunk = args.jobs_per_chunk

    n_total = args.n
    if n_total is None:
        status, out = jm.transport.exec(f'cat "{args.pool_dir}/pool_meta.json"')
        if status != 0:
            raise SystemExit(f"cannot read pool_meta.json on the cluster: {out}")
        n_total = int(json.loads(out)["n_total"])
    n_sims = n_total - args.start_offset

    print(f"fused: {len(arms)} arms x {n_sims} draws, one evolve per draw")
    if args.dry_run:
        for a in arms:
            print(f"  {a:44s} -> {args.tag}_{a}")
        return

    # Disk hygiene, the same prune sbi_runner does at startup. The tag changes
    # every campaign so old pools are never reused, and a campaign pool is tens
    # of GB per arm: left alone they fill the allocation and a run dies mid-array
    # on `Disk quota exceeded`, which is what happened to 2026-08d. This run's
    # own pool ids are passed as `keep`; they are also too young to be pruned.
    #
    # No `keep_evolve_namespaces`: the namespace folds in the qsp_sim binary and
    # the healthy state, both of which live on the cluster, so submit cannot name
    # it. Age spares it instead, since a live namespace keeps taking fresh shards.
    # A campaign after a long idle period re-evolves rather than losing anything.
    #
    # Retention is 3 days rather than sbi_runner's 2. A campaign pool costs hours
    # to regenerate and the previous campaign's is the fallback if this one fails.
    if not args.no_prune_pools:
        try:
            pruned = jm.prune_simulation_pools(
                keep={f"{args.tag}_{a}" for a in arms},
                retention_days=args.pool_retention_days,
            )
            print(f"  pool prune: deleted {len(pruned['deleted'])}, "
                  f"kept {len(pruned['kept'])} "
                  f"(retention {args.pool_retention_days}d)")
        except Exception as exc:  # noqa: BLE001 -- hygiene, never fatal
            print(f"  pool prune skipped (non-fatal): {exc}")

    # Fusion reads every shared input from HPC paths, so they are uploaded once
    # here rather than per scenario by submit_cpp_jobs.
    jm.begin_deferred_shared_uploads()
    healthy_remote = jm.upload_shared_healthy_state(str(healthy_yaml))
    struct_remote = jm.upload_shared_model_structure(str(model_structure))
    drug_remote = jm.upload_shared_drug_metadata_yaml(str(drug_yaml))
    scen_remote = {a: jm.upload_shared_scenario_yaml(str(p)) for a, p in scen_yamls.items()}
    jm.flush_shared_uploads()

    scenarios = [
        {
            "name": a,
            "simulation_pool_id": f"{args.tag}_{a}",
            # Species only: no test-stat derivation, so no targets CSV and no
            # hash keying a derive subdir. h_r composes on our side.
            "test_stats_hash": "",
            "samples_start_offset": args.start_offset,
            "scenario_yaml_remote": scen_remote[a],
            "drug_metadata_yaml_remote": drug_remote,
        }
        for a in arms
    ]

    info = jm.submit_cpp_fused_jobs(
        scenarios=scenarios,
        samples_csv_remote=f"{args.pool_dir}/theta.csv",
        num_simulations=n_sims,
        samples_start_offset=args.start_offset,
        t_end_days=t_end_days,
        min_cadence_hours=CADENCE_HOURS,
        healthy_state_yaml_remote=healthy_remote,
        model_structure_remote=struct_remote,
        evolve_cache=True,
        seed=2025,
    )
    print(f"\nfused array submitted: {info}")


if __name__ == "__main__":
    main()
