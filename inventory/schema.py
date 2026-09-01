"""Structured records emitted by the PDAC evidence-inventory scouts."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field


class StrictModel(BaseModel):
    model_config = ConfigDict(extra="forbid")


class SourceSupport(StrictModel):
    url: str = Field(description="Direct source URL, not a search-results URL.")
    source_type: Literal[
        "primary_publication",
        "data_repository",
        "trial_registry",
        "supplement",
        "data_descriptor",
        "review_or_index",
        "other",
    ]
    supports: str = Field(description="The narrow claim this source supports.")


class DatasetCandidate(StrictModel):
    canonical_title: str
    short_name: str
    novelty: Literal["likely_new", "possibly_in_current_corpus", "unknown"]
    known_corpus_matches: list[str]
    evidence_domain: str
    biological_scale: list[str] = Field(max_length=8)
    disease_scope: str
    clinical_setting: str
    treatments: list[str] = Field(max_length=8)
    modalities: list[str] = Field(max_length=8)
    endpoints: list[str] = Field(max_length=8)
    data_resolution: Literal[
        "individual_patient",
        "patient_resolved_figure_or_table",
        "aggregate_summary",
        "time_to_event_curve",
        "sample_level_omics",
        "image_level",
        "mixed",
        "unclear",
    ]
    sample_size: str
    accession_ids: list[str] = Field(max_length=8)
    publication_ids: list[str] = Field(max_length=8)
    access_status: Literal[
        "open_download",
        "controlled_access",
        "available_on_request",
        "supplement_only",
        "summary_only",
        "unclear",
    ]
    available_data: str
    temporal_structure: str
    censoring_or_missingness: str
    candidate_model_mappings: list[str] = Field(max_length=6)
    candidate_likelihoods: list[str] = Field(max_length=6)
    cohort_overlap_clues: list[str] = Field(max_length=6)
    limitations: list[str] = Field(max_length=6)
    source_support: list[SourceSupport] = Field(min_length=1, max_length=4)
    verification_notes: list[str] = Field(max_length=6)
    verification_status: Literal["unverified_scout"] = "unverified_scout"


class ScoutReport(StrictModel):
    assignment_id: str
    search_strategy: str
    searches_performed: list[str] = Field(max_length=16)
    repositories_checked: list[str] = Field(max_length=12)
    candidates: list[DatasetCandidate] = Field(min_length=1, max_length=8)
    blind_spots: list[str] = Field(max_length=8)
    follow_up_queries: list[str] = Field(max_length=8)
