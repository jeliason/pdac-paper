"""Pydantic models for source-checking one unverified scout candidate."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field


class StrictModel(BaseModel):
    model_config = ConfigDict(extra="forbid")


class VerificationSource(StrictModel):
    url: str
    source_type: Literal[
        "official_repository",
        "primary_publication",
        "supplement",
        "trial_registry",
        "dataset_documentation",
    ]
    supports: str


class ClaimCheck(StrictModel):
    claim_name: str
    scout_claim: str
    status: Literal["verified", "partially_verified", "contradicted", "unresolved"]
    finding: str
    sources: list[VerificationSource] = Field(min_length=1, max_length=3)


class VerifiedAsset(StrictModel):
    label: str
    accession: str
    url: str
    access_status: Literal[
        "open_download",
        "controlled_access",
        "registration_required",
        "available_on_request",
        "metadata_only",
        "not_found",
        "unclear",
    ]
    download_verified: bool
    file_types: list[str] = Field(max_length=10)
    row_level_resolution: str
    patient_or_donor_linkage: str
    source: VerificationSource


class VerificationReport(StrictModel):
    cluster_id: str
    canonical_title: str
    overall_verdict: Literal[
        "verified_as_claimed",
        "verified_with_corrections",
        "partially_verified",
        "metadata_only",
        "contradicted",
        "not_found",
    ]
    claims: list[ClaimCheck] = Field(min_length=6, max_length=10)
    assets: list[VerifiedAsset] = Field(max_length=8)
    verified_usable_observations: list[str] = Field(max_length=10)
    model_utility: Literal[
        "direct_current_model",
        "needs_observation_model",
        "needs_scenario_extension",
        "needs_mechanistic_extension",
        "not_currently_usable",
    ]
    model_utility_rationale: str
    blocking_questions: list[str] = Field(max_length=8)
    recommended_next_action: str
    verification_status: Literal["source_checked_machine_verification"] = (
        "source_checked_machine_verification"
    )
