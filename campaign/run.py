"""Prepare PDAC priors, clinical evidence, and QSP simulation inputs.

Run ``python -m campaign.run <stage>``. Existing input fingerprints allow
unchanged preparation stages to be skipped; ``--replan`` only prints the plan.
Emulator training, inference, and reconstruction live in bayes-vpop-paper.
"""
from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

from campaign.config import Config, load_config
from campaign.artifacts import Barrier, read_meta, sha256_config, sha256_file, write_meta
from campaign.artifacts import main as ladder_main

__all__ = ["LADDER", "BARRIERS", "main"]


def _arms(cfg: Config) -> list[str]:
    """The simulator's arm names, which are the values of the mechanism map."""
    return sorted(set(cfg.mechanism["arms"].values()))


def _simulate(cfg: Config):
    """Require simulation chunks for every configured arm."""
    root, tag = cfg.simulate["pool_root"], cfg.simulate["tag"]
    pools = {a: f"{root}/{tag}_{a}" for a in _arms(cfg)}
    empty = sorted(a for a, p in pools.items()
                   if not glob.glob(f"{p}/batch_*/chunk_*.parquet")
                   and not glob.glob(f"{p}/batch_*.parquet"))
    if not empty:
        write_meta(cfg, "simulate", {
            "fingerprint": sha256_config(cfg, "simulate"),
            "reads": {"stage:pool": read_meta(cfg, "pool")["fingerprint"],
                      "config:simulate": sha256_config(cfg, "simulate")},
            "tag": tag, "pool_root": root, "arms": sorted(pools),
        })
        print(f"simulate       {len(pools)} arms under {tag} (on the cluster)")
        return

    raise Barrier(
        f"No chunks for {', '.join(empty)} under {root}/{tag}_*.\n"
        "Run from the matching qspio-pdac checkout; --pool-dir is on the cluster:\n\n"
        f"  python {cfg.root / 'reduce/submit.py'} "
        f"--pool-dir {cfg.out / 'pool'} --cpp-branch <model-branch> --tag {tag}\n\n"
        "Build the pool on the cluster first. Use a separate tag and --n 512 "
        "for a smoke run. Inspect eligibility rejections and solver failures "
        "separately before the full run.")


def _reduce(cfg: Config):
    """Require complete per-arm tables from the current reducer and pool."""
    summary = cfg.out / "reduced" / "reduce_summary.json"
    if summary.exists():
        got = json.loads(summary.read_text())
        reducer = Path(__file__).parents[1] / "reduce/reduce_species.py"
        if got.get("_meta", {}).get("reducer_sha256") != sha256_file(reducer):
            raise Barrier(f"{summary} was written by a different reducer; rerun stage 3.")
        n = int(json.loads((cfg.out / "pool" / "pool_meta.json").read_text())
                ["n_total"])
        arms = _arms(cfg)
        short = {a: got[a]["rows"] for a in arms
                 if a in got and got[a]["rows"] != n}
        absent = [a for a in arms if a not in got]
        if not short and not absent:
            write_meta(cfg, "reduce", {
                "fingerprint": sha256_config(cfg, "simulate"),
                "reads": {"stage:simulate": read_meta(cfg, "simulate")["fingerprint"],
                          "config:simulate": sha256_config(cfg, "simulate")},
                "rows": n,
                "survival": {a: got[a]["survival"] for a in arms},
                "ok": {a: got[a]["ok"] for a in arms},
            })
            ok = {a: got[a]["ok"] for a in arms}
            print(f"reduce         {len(arms)} arms x {n} rows, "
                  f"{min(ok.values())}-{max(ok.values())} ok "
                  f"({min(got[a]['survival'] for a in arms):.1%}-"
                  f"{max(got[a]['survival'] for a in arms):.1%})")
            return
        raise Barrier(
            f"{summary} is not this pool's: "
            + (f"absent arms {absent}. " if absent else "")
            + (f"{short} rows against {n}. " if short else "")
            + "Re-run stage 3 over the tag stage 2 wrote.")

    raise Barrier(
        "Reduce on a compute node from the pdac-paper checkout:\n\n"
        "  MODULE=reduce.reduce_species "
        f"ARGS=\"--pool-root {cfg.simulate['pool_root']} "
        f"--tag {cfg.simulate['tag']} --out {cfg.out / 'reduced'} "
        f"--pool-meta {cfg.out / 'pool' / 'pool_meta.json'}\" "
        "sbatch reduce/run.sbatch\n\n"
        "--pool-root holds simulation chunks; --pool-meta belongs to the "
        "input parameter pool and records its expected row count.")


LADDER: tuple[tuple[str, str, str], ...] = (
    ("prior", "pdac", "canonical population prior"),
    ("corpus", "pdac", "canonical clinical evidence"),
    ("pool", "pdac", "patient design for QSP simulation"),
    ("simulate", "pdac", "QSP simulations [cluster]"),
    ("reduce", "pdac", "per-arm simulation tables [cluster]"),
)

BARRIERS = {"simulate": _simulate, "reduce": _reduce}


def _module(name: str):
    import importlib

    return importlib.import_module(f"campaign.stages.{name}")


def main(argv=None) -> int:
    return ladder_main(
        argv, ladder=LADDER, barriers=BARRIERS, load_config=load_config,
        default_config=Path(__file__).resolve().parent / "campaign.yaml",
        module=_module, doc=__doc__,
        owner_legend="stages (all owned by PDAC preparation):\n")


if __name__ == "__main__":
    sys.exit(main())
