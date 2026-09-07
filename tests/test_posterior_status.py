import json
from pathlib import Path

import pytest

from scripts.check_posterior_status import require_ready


ROOT = Path(__file__).resolve().parents[1]


def test_posterior_hold_fails_closed(tmp_path):
    path = tmp_path / "status.json"
    path.write_text(json.dumps({"status": "refit_required", "reason": "bug"}))
    with pytest.raises(SystemExit, match="POSTERIOR HOLD: bug"):
        require_ready(path)


def test_reviewed_posterior_is_released(tmp_path):
    expected = {
        "status": "ready",
        "fit_tag": "corrected",
        "source_revision": "abc123",
        "artifact_hashes": {"chain0.npz": "012345"},
        "reviewed_at": "2026-09-08",
    }
    path = tmp_path / "status.json"
    path.write_text(json.dumps(expected))
    assert require_ready(path) == expected


def test_ready_without_provenance_remains_held(tmp_path):
    path = tmp_path / "status.json"
    path.write_text(json.dumps({"status": "ready", "fit_tag": "corrected"}))
    with pytest.raises(SystemExit, match="missing release metadata"):
        require_ready(path)


def test_generated_numerical_record_matches_release_state():
    release = json.loads((ROOT / "paper" / "posterior_status.json").read_text())
    numbers = json.loads((ROOT / "paper" / "numbers.json").read_text())
    if release["status"] == "ready":
        assert numbers["valid_for_inference"] is True
        assert numbers["posterior_release"]["fit_tag"] == release["fit_tag"]
    else:
        assert numbers["valid_for_inference"] is False
        assert numbers["status"].startswith("superseded_")
