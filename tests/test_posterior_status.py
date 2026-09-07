import json

import pytest

from scripts.check_posterior_status import require_ready


def test_posterior_hold_fails_closed(tmp_path):
    path = tmp_path / "status.json"
    path.write_text(json.dumps({"status": "refit_required", "reason": "bug"}))
    with pytest.raises(SystemExit, match="POSTERIOR HOLD: bug"):
        require_ready(path)


def test_reviewed_posterior_is_released(tmp_path):
    expected = {"status": "ready", "fit_tag": "corrected"}
    path = tmp_path / "status.json"
    path.write_text(json.dumps(expected))
    assert require_ready(path) == expected
