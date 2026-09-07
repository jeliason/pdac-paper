#!/usr/bin/env python3
"""Reduce exact posterior QSP trajectories to manuscript treatment endpoints."""

from __future__ import annotations

import argparse
import glob
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from campaign.generated import observables
from reduce.reduce_species import check_complete, reduce_arm


ARM_TIMES = {
    "baseline_no_treatment": (0.0,),
    "clinical_progression": (0.0, 21.0),
    "gvax_neoadjuvant_zheng2022": (0.0, 21.0),
    "gvax_nivo_neoadjuvant_zheng2022": (0.0, 21.0),
}


def safe_fraction(numerator, denominator):
    return np.divide(
        numerator,
        denominator,
        out=np.full_like(np.asarray(numerator, dtype=float), np.nan),
        where=np.asarray(denominator) > 0,
    )


def endpoint_columns(frame: pd.DataFrame, time: float) -> dict[str, np.ndarray]:
    states = {
        name: frame[f"sp:{name}@{time:g}"].to_numpy(dtype=float)
        for name in observables.STATES
    }
    constants = {
        name: (
            frame[f"param:{name}"].to_numpy(dtype=float)
            if f"param:{name}" in frame
            else value
        )
        for name, value in observables.CONSTANTS.items()
    }
    species = observables.observables(states, constants=constants)
    cd8 = species["CD8_total_T"]
    treg = species["V_T.Treg"]
    exhausted = species["CD8_exh_total_T"]
    dc_total = species["DC_total_T"]
    return {
        "tumor_volume_ml": species["V_T"],
        "cd8_fraction": safe_fraction(cd8, species["nucleated_total_T"]),
        "treg_fraction": safe_fraction(treg, species["nucleated_total_T"]),
        "exhausted_cd8_fraction": safe_fraction(
            exhausted, species["nucleated_total_T"]
        ),
        "cd8_treg_ratio": safe_fraction(cd8, treg),
        "progenitor_exhausted_fraction_of_cd8": safe_fraction(
            species["V_T.CD8_pex"], cd8
        ),
        "terminally_exhausted_fraction_of_cd8": safe_fraction(
            species["V_T.CD8_exh"], cd8
        ),
        "m1_m2_ratio": safe_fraction(
            species["V_T.Mac_M1"], species["V_T.Mac_M2"]
        ),
        "cdc_density_cells_per_ml": safe_fraction(dc_total, species["V_T"]),
        "mature_cdc_fraction": safe_fraction(species["mDC_total_T"], dc_total),
        "collagen_volume_fraction": species["phi_collagen"],
        "icaf_fraction_of_caf": safe_fraction(
            species["V_T.iCAF"], species["CAF_total_T"]
        ),
    }


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pool-root", required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--pool-meta", type=Path, required=True)
    parser.add_argument("--allow-incomplete", action="store_true")
    args = parser.parse_args()

    expected = int(json.loads(args.pool_meta.read_text())["n_total"])
    args.out.mkdir(parents=True, exist_ok=True)
    summary = {}
    for arm, times in ARM_TIMES.items():
        pool = f"{args.pool_root}/{args.tag}_{arm}"
        chunks = glob.glob(f"{pool}/batch_*/chunk_*.parquet")
        chunks += glob.glob(f"{pool}/batch_*.parquet")
        if not chunks:
            raise SystemExit(f"no chunks under {pool}")
        reduced = reduce_arm(chunks, list(times), emit_growth=False)
        check_complete(
            arm,
            reduced["sample_index"],
            expected,
            pool,
            allow_incomplete=args.allow_incomplete,
        )

        output = {
            "sample_index": reduced["sample_index"].to_numpy(),
            "status": reduced["status"].to_numpy(),
        }
        for time in times:
            output.update(
                {
                    f"{name}@{time:g}": values
                    for name, values in endpoint_columns(reduced, time).items()
                }
            )
        table = pd.DataFrame(output).sort_values("sample_index")
        path = args.out / f"exact_{arm}.parquet"
        table.to_parquet(path, index=False)
        finite = [column for column in table if "@" in column]
        usable = (table["status"] == 0) & np.isfinite(
            table[finite].to_numpy(dtype=float)
        ).all(axis=1)
        summary[arm] = {
            "rows": len(table),
            "status_ok": int((table["status"] == 0).sum()),
            "complete_endpoint_rows": int(usable.sum()),
            "sha256": sha256(path),
            "path": str(path),
        }
        print(
            f"{arm:44s} {len(table):,} rows; {int(usable.sum()):,} complete "
            f"endpoint rows -> {path}",
            flush=True,
        )

    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
