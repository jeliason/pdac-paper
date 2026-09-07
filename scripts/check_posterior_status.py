#!/usr/bin/env python3
"""Prevent posterior-dependent analysis from using a superseded fit."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STATUS_PATH = ROOT / "paper" / "posterior_status.json"
RELEASE_FIELDS = ("fit_tag", "source_revision", "artifact_hashes", "reviewed_at")


def require_ready(path: Path = STATUS_PATH) -> dict[str, object]:
    status = json.loads(path.read_text())
    if status.get("status") != "ready":
        reason = status.get("reason", "posterior artifacts have not been released")
        raise SystemExit(
            "POSTERIOR HOLD: " + str(reason) + "\n"
            "See paper/POSTERIOR_REFIT_CHECKLIST.md before releasing this target."
        )
    missing = [field for field in RELEASE_FIELDS if not status.get(field)]
    if missing:
        raise SystemExit(
            "POSTERIOR HOLD: ready status is missing release metadata: "
            + ", ".join(missing)
        )
    return status


if __name__ == "__main__":
    require_ready()
