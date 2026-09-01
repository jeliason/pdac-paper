from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import yaml
from pydantic import ValidationError

from inventory.schema import DatasetCandidate, ScoutReport
from inventory.verification import VerificationReport

REPO = Path(__file__).resolve().parents[1]


def _load_runner():
    path = REPO / "scripts" / "run_data_inventory.py"
    spec = importlib.util.spec_from_file_location("run_data_inventory", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_assignments_have_explicit_overlap():
    document = yaml.safe_load((REPO / "inventory" / "assignments.yaml").read_text())
    assignments = document["assignments"]
    ids = [item["id"] for item in assignments]
    assert len(ids) == len(set(ids))
    groups: dict[str, int] = {}
    for assignment in assignments:
        groups[assignment["overlap_group"]] = groups.get(assignment["overlap_group"], 0) + 1
        assert assignment["objective"].strip()
        assert len(assignment["search_seeds"]) >= 2
    assert all(count >= 2 for count in groups.values())


def test_schema_requires_unverified_scout_status():
    candidate = DatasetCandidate(
        canonical_title="Example",
        short_name="example",
        novelty="unknown",
        known_corpus_matches=[],
        evidence_domain="test",
        biological_scale=["patient"],
        disease_scope="PDAC",
        clinical_setting="unspecified",
        treatments=[],
        modalities=["test"],
        endpoints=["test"],
        data_resolution="unclear",
        sample_size="unknown",
        accession_ids=[],
        publication_ids=[],
        access_status="unclear",
        available_data="unknown",
        temporal_structure="unknown",
        censoring_or_missingness="unknown",
        candidate_model_mappings=[],
        candidate_likelihoods=[],
        cohort_overlap_clues=[],
        limitations=[],
        source_support=[
            {
                "url": "https://example.org/data",
                "source_type": "data_repository",
                "supports": "Example dataset landing page",
            }
        ],
        verification_notes=[],
    )
    report = ScoutReport(
        assignment_id="test",
        search_strategy="test",
        searches_performed=[],
        repositories_checked=[],
        candidates=[candidate],
        blind_spots=[],
        follow_up_queries=[],
    )
    assert report.candidates[0].verification_status == "unverified_scout"


def test_scout_schema_caps_candidates():
    candidate = DatasetCandidate(
        canonical_title="Example",
        short_name="example",
        novelty="unknown",
        known_corpus_matches=[],
        evidence_domain="test",
        biological_scale=["patient"],
        disease_scope="PDAC",
        clinical_setting="unspecified",
        treatments=[],
        modalities=["test"],
        endpoints=["test"],
        data_resolution="unclear",
        sample_size="unknown",
        accession_ids=[],
        publication_ids=[],
        access_status="unclear",
        available_data="unknown",
        temporal_structure="unknown",
        censoring_or_missingness="unknown",
        candidate_model_mappings=[],
        candidate_likelihoods=[],
        cohort_overlap_clues=[],
        limitations=[],
        source_support=[
            {
                "url": "https://example.org/data",
                "source_type": "data_repository",
                "supports": "Example dataset landing page",
            }
        ],
        verification_notes=[],
    )
    try:
        ScoutReport(
            assignment_id="test",
            search_strategy="test",
            searches_performed=[],
            repositories_checked=[],
            candidates=[candidate] * 9,
            blind_spots=[],
            follow_up_queries=[],
        )
    except ValidationError:
        pass
    else:
        raise AssertionError("ScoutReport accepted more than eight candidates")


def test_known_source_tags_are_loaded():
    runner = _load_runner()
    tags = runner._known_source_tags()
    assert tags
    assert all(isinstance(tag, str) and tag for tag in tags)


def test_env_file_key_loading_does_not_mutate_environment(tmp_path, monkeypatch):
    runner = _load_runner()
    monkeypatch.setenv("OPENAI_API_KEY", "existing-key")
    env_file = tmp_path / ".env"
    env_file.write_text("IGNORED=value\nexport OPENAI_API_KEY='file-key'\n")
    assert runner._resolve_api_key(env_file) == "file-key"
    assert runner.os.environ["OPENAI_API_KEY"] == "existing-key"


def test_verification_report_requires_claim_sources():
    report = VerificationReport(
        cluster_id="round1_001",
        canonical_title="Example dataset",
        overall_verdict="partially_verified",
        claims=[
            {
                "claim_name": f"claim_{index}",
                "scout_claim": "claim",
                "status": "unresolved",
                "finding": "The official landing page does not establish this claim.",
                "sources": [
                    {
                        "url": "https://example.org/dataset",
                        "source_type": "official_repository",
                        "supports": "Landing page checked",
                    }
                ],
            }
            for index in range(6)
        ],
        assets=[],
        verified_usable_observations=[],
        model_utility="not_currently_usable",
        model_utility_rationale="Required variables remain unresolved.",
        blocking_questions=["Are patient-level files available?"],
        recommended_next_action="Inspect the repository manifest.",
    )
    assert report.verification_status == "source_checked_machine_verification"
