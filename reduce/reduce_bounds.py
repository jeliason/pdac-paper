#!/usr/bin/env python
"""Reduce the auxiliary natural-history trajectories to diagnosis bounds."""

from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd


MIN_DAYS = 120.0
MAX_DAYS = 7300.0


def diameter_cm(volume_ml):
    return 2.0 * np.cbrt(3.0 * np.asarray(volume_ml) / (4.0 * np.pi))


def trajectory_bounds(time, volume):
    time = np.asarray(time, dtype=float)
    volume = np.asarray(volume, dtype=float)
    keep = np.isfinite(time) & np.isfinite(volume) & (volume > 0)
    time, volume = time[keep], volume[keep]
    if not len(time) or time.max() < MAX_DAYS - 1.0:
        return np.nan, np.nan
    order = np.argsort(time)
    time, volume = time[order], volume[order]
    diameter = diameter_cm(volume)
    at_min = np.interp(MIN_DAYS, time, diameter)
    before_min = diameter[time < MIN_DAYS]
    lower = max(at_min, before_min.max(initial=-np.inf))
    return lower, diameter[time <= MAX_DAYS].max()


def reduce(chunks):
    frames = []
    for path in sorted(chunks):
        df = pd.read_parquet(path, columns=["sample_index", "status", "time", "V_T"])
        lower, upper, status = [], [], df["status"].to_numpy().copy()
        for i, (t, v) in enumerate(zip(df["time"], df["V_T"])):
            lo, hi = trajectory_bounds(t, v) if status[i] == 0 else (np.nan, np.nan)
            if status[i] == 0 and not np.isfinite(lo + hi):
                status[i] = 1
            lower.append(lo)
            upper.append(hi)
        frames.append(pd.DataFrame({"sample_index": df["sample_index"],
                                    "status": status, "lower_cm": lower,
                                    "upper_cm": upper}))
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
