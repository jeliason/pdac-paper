#!/usr/bin/env python3
"""Prevent posterior-dependent analysis from using a superseded fit."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STATUS_PATH = ROOT / "paper" / "posterior_status.json"


def require_ready(path: Path = STATUS_PATH) -> dict[str, object]:
    status = json.loads(path.read_text())
    if status.get("status") != "ready":
        reason = status.get("reason", "posterior artifacts have not been released")
        raise SystemExit(
            "POSTERIOR HOLD: " + str(reason) + "\n"
            "See paper/POSTERIOR_REFIT_CHECKLIST.md before releasing this target."
        )
    return status


if __name__ == "__main__":
    require_ready()
