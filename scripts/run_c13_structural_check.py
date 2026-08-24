#!/usr/bin/env python3
"""Eight-simulation retained-arm check for the C13 TLA/urelumab cut.

Runs one archived-prior-centre patient through four retained arms with the
frozen pre-C13 binary and the current cut binary. This is a structural
hidden-dependency diagnostic, not posterior evidence or a calibration claim.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np

import run_c05_ablation as runner


ARMS = {
    "baseline_no_treatment": 1.0,
    "clinical_progression": 365.0,
    "gvax_neoadjuvant_zheng2022": 21.0,
    "gvax_nivo_neoadjuvant_zheng2022": 30.0,
}

STATES = (
    "V_C.CD8", "V_C.nCD8", "V_T.C1", "V_T.CCL2", "V_T.CD8",
    "V_T.CD8_exh", "V_T.CD8_pex", "V_T.C_x", "V_T.IL10", "V_T.IL6",
    "V_T.MDSC", "V_T.Mac_M1", "V_T.Mac_M2", "V_T.Th", "V_T.Th_exh",
    "V_T.Treg", "V_T.VEGF", "V_T.apCAF", "V_T.cDC1", "V_T.cDC2",
    "V_T.collagen", "V_T.iCAF", "V_T.mcDC1", "V_T.mcDC2",
    "V_T.myCAF", "V_T.qPSC",
)

FOCUS = (
    "V_T.C1", "V_T.CD8", "V_T.CD8_exh", "V_T.CD8_pex", "V_T.Th",
    "V_T.Treg", "V_T.Mac_M1", "V_T.Mac_M2", "V_T.apCAF",
)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference-binary", type=Path, required=True)
    p.add_argument("--reference-param-xml", type=Path, required=True)
    p.add_argument("--cut-binary", type=Path, required=True)
    p.add_argument("--model-root", type=Path, required=True)
    p.add_argument("--prior", type=Path, required=True)
    p.add_argument("--output", type=Path,
                   default=root / "paper/c13-structural-check.json")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--timeout", type=float, default=300.0)
    return p.parse_args()


def centre(path: Path) -> tuple[np.ndarray, list[str]]:
    prior = np.load(path, allow_pickle=False)
    names = prior["names"].tolist()
    latent = prior["mu_0"].astype(float)
    theta = np.exp(latent)
    logit = prior["logit"].astype(bool)
    theta[logit] = 1.0 / (1.0 + np.exp(-latent[logit]))
    return theta, names


def rel_change(old: float, new: float) -> float:
    return abs(new - old) / max(abs(old), abs(new), 1e-30)


def main() -> None:
    a = args()
    theta, names = centre(a.prior)
    model_root = a.model_root.resolve()
    runner.ARMS = ARMS
    runner.STATES = STATES
    common = {
        "candidate": 0,
        "theta": theta,
        "names": names,
        "model_root": model_root,
        "timeout_s": a.timeout,
        "filter_parameters": True,
    }
    reference = runner.run_jobs(({
        **common, "condition": "reference", "arm": arm,
        "binary": a.reference_binary.resolve(),
        "param_xml": a.reference_param_xml.resolve(),
    } for arm in ARMS), a.workers, "C13 reference")
    cut = runner.run_jobs(({
        **common, "condition": "cut", "arm": arm,
        "binary": a.cut_binary.resolve(),
    } for arm in ARMS), a.workers, "C13 cut")
    failures = [r for r in [*reference, *cut] if not r.ok]
    if failures:
        raise SystemExit(json.dumps([r.__dict__ for r in failures], indent=2))

    keyed = {(r.condition, r.arm): r for r in [*reference, *cut]}
    comparisons = {}
    all_focus = []
    all_states = []
    for arm, endpoint in ARMS.items():
        old = keyed["reference", arm]
        new = keyed["cut", arm]
        per_state = {}
        for state in STATES:
            x = runner.interpolate(old, state, endpoint)
            y = runner.interpolate(new, state, endpoint)
            delta = rel_change(x, y)
            per_state[state] = {"reference": x, "cut": y,
                                "symmetric_relative_change": delta}
            all_states.append(delta)
            if state in FOCUS:
                all_focus.append(delta)
        comparisons[arm] = {
            "endpoint_day": endpoint,
            "states": per_state,
            "max_focus_relative_change": max(
                per_state[s]["symmetric_relative_change"] for s in FOCUS),
            "max_all_state_relative_change": max(
                v["symmetric_relative_change"] for v in per_state.values()),
        }

    report = {
        "schema": "pdac-c13-structural-check-v1",
        "cut_id": "C13",
        "mechanism": "urelumab PK/dosing and CXCL13-TLA-CD137 state model",
        "posterior_used": False,
        "interpretation": (
            "One archived-prior-centre hidden-dependency check only. The "
            "updated-sampler refit determines calibration adequacy."
        ),
        "design": {
            "patients": 1,
            "arms": list(ARMS),
            "simulation_count": 8,
            "prior": str(a.prior),
            "prior_sha256": sha256(a.prior),
        },
        "structural_delta": {
            "simbiology_species": -7,
            "simbiology_reactions": -17,
            "simbiology_parameters": -37,
            "natural_sampled_parameters": -19,
            "retained_relocated_mechanism": "k_CD8_T_vac_pro bulk GVAX CD8 proliferation",
        },
        "reference": {
            "binary": str(a.reference_binary.resolve()),
            "binary_sha256": sha256(a.reference_binary),
            "param_xml": str(a.reference_param_xml.resolve()),
            "param_xml_sha256": sha256(a.reference_param_xml),
        },
        "cut": {
            "model_root": str(model_root),
            "base_git_commit": subprocess.check_output(
                ["git", "-C", str(model_root), "rev-parse", "HEAD"], text=True
            ).strip(),
            "binary": str(a.cut_binary.resolve()),
            "binary_sha256": sha256(a.cut_binary),
            "param_xml_sha256": sha256(model_root / "resources/cpp/param_all.xml"),
        },
        "summary": {
            "max_focus_endpoint_relative_change": max(all_focus),
            "median_focus_endpoint_relative_change": float(np.median(all_focus)),
            "max_all_endpoint_state_relative_change": max(all_states),
            "focus_states": list(FOCUS),
        },
        "comparisons": comparisons,
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report["summary"], indent=2))
    print(f"wrote {a.output}")


if __name__ == "__main__":
    main()
