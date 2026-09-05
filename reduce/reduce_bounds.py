#!/usr/bin/env python
"""Collect bounds emitted by diagnostic evolve-to-diagnosis runs."""

from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import pandas as pd

def first(values):
    return [x[0] if len(x) else float("nan") for x in values]


def reduce(chunks):
    frames = []
    for path in sorted(chunks):
        df = pd.read_parquet(path, columns=[
            "sample_index", "status", "diagnosis_lower_cm", "diagnosis_upper_cm"
        ])
        frames.append(pd.DataFrame({
            "sample_index": df["sample_index"], "status": df["status"],
            "lower_cm": first(df["diagnosis_lower_cm"]),
            "upper_cm": first(df["diagnosis_upper_cm"]),
        }))
    return pd.concat(frames, ignore_index=True).sort_values("sample_index")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pool-root", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--pool-meta", type=Path)
    args = ap.parse_args()

    pool = f"{args.pool_root}/{args.tag}_diagnosis_bounds"
    chunks = glob.glob(f"{pool}/batch_*/chunk_*.parquet")
    if not chunks:
        raise SystemExit(f"no chunks under {pool}")
    out = reduce(chunks)
    if out["sample_index"].duplicated().any():
        raise SystemExit("duplicate sample_index values in diagnosis-bound chunks")
    if args.pool_meta:
        expected = int(json.loads(args.pool_meta.read_text())["n_total"])
        if len(out) != expected:
            raise SystemExit(f"{len(out)} rows; expected {expected}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(args.out, index=False)
    ok = int((out["status"] == 0).sum())
    print(f"saved {args.out}: {ok} of {len(out)} complete trajectories")


if __name__ == "__main__":
    main()
