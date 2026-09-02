#!/usr/bin/env python3
"""Fit the submodel targets and regenerate ``parameters/submodel_priors.yaml``.

The target records and aggregate prior are canonical inputs in this repository;
the inference implementation lives in ``qsp-submodel``.  Components with fresh
entries in ``corpus/submodel_targets/.compare_cache`` are reused.

Examples::

    .venv/bin/python scripts/regen_submodel_priors.py --rebuild-all
    .venv/bin/python scripts/regen_submodel_priors.py --invalidate k_Mac_rec
    .venv/bin/python scripts/regen_submodel_priors.py

The last form only re-aggregates a warm cache.  If the cache is empty, it runs
the full fit.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from qsp_submodel.submodel.aggregate import (
    SubmodelConfig,
    _run_inference,
    _write_submodel_priors,
    load_freshness_by_component,
    load_joint_samples,
    load_joint_samples_by_component,
    load_parameter_groups,
    load_population_samples_by_component,
    load_submodel_targets,
)


REPO_ROOT = Path(__file__).resolve().parents[1]


def _config(root: Path) -> SubmodelConfig:
    submodel_dir = root / "corpus" / "submodel_targets"
    return SubmodelConfig(
        project_root=root,
        priors_csv=root / "parameters" / "pdac_priors.csv",
        submodel_dir=submodel_dir,
        param_groups=submodel_dir / "submodel_config.yaml",
        compare_cache=submodel_dir / ".compare_cache",
        submodel_priors_yaml=root / "parameters" / "submodel_priors.yaml",
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fit submodel targets and regenerate submodel_priors.yaml."
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=REPO_ROOT,
        help="pdac-paper root (default: inferred from this script).",
    )
    parser.add_argument(
        "--invalidate",
        nargs="+",
        metavar="PARAM",
        help="Refit components containing these parameters; reuse all others.",
    )
    parser.add_argument(
        "--rebuild-all",
        action="store_true",
        help="Discard the generated comparison cache and refit every component.",
    )
    parser.add_argument(
        "--population-pass",
        action="store_true",
        help="Also fit the optional population-scale posterior block.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Output YAML (default: parameters/submodel_priors.yaml).",
    )
    args = parser.parse_args()

    root = args.project_root.resolve()
    config = _config(root)
    output = args.output or config.submodel_priors_yaml
    if not output.is_absolute():
        output = root / output

    cache_empty = not config.compare_cache.exists() or not any(
        config.compare_cache.glob("comp_*.json")
    )
    if args.rebuild_all:
        if config.compare_cache.exists():
            shutil.rmtree(config.compare_cache)
            print(f"Removed generated cache: {config.compare_cache}")
        _run_inference(
            config, invalidate_params=None,
            run_population_pass=args.population_pass,
        )
    elif args.invalidate:
        _run_inference(
            config, invalidate_params=args.invalidate,
            run_population_pass=args.population_pass,
        )
    elif cache_empty:
        print(f"Cache is empty; running the full submodel fit: {config.compare_cache}")
        _run_inference(
            config, invalidate_params=None,
            run_population_pass=args.population_pass,
        )
    elif args.population_pass:
        _run_inference(
            config, invalidate_params=None, run_population_pass=True
        )

    joint_samples = load_joint_samples(config.compare_cache)
    samples_by_component = load_joint_samples_by_component(config.compare_cache)
    if not joint_samples or not samples_by_component:
        print(f"No fitted component samples found in {config.compare_cache}.")
        return 1

    targets = load_submodel_targets(config.submodel_dir)
    groups = load_parameter_groups(config.param_groups)
    freshness = load_freshness_by_component(config.compare_cache)
    population = load_population_samples_by_component(config.compare_cache)

    print(
        f"Aggregating {len(joint_samples)} parameters across "
        f"{len(samples_by_component)} components -> {output}"
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    _write_submodel_priors(
        samples_by_component,
        targets,
        groups,
        output,
        freshness_by_component=freshness,
        population_samples_by_component=population,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
