"""Canonical cohort registry and counted patient sharing."""

from __future__ import annotations
from pathlib import Path
import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator


class EligibilityInterval(BaseModel):
    model_config = ConfigDict(extra="forbid")
    target_id: str = Field(
        description="Target whose observable the criterion applies to."
    )
    lo: float | None = Field(
        default=None, description="Inclusive lower bound. Omit if one-sided."
    )
    hi: float | None = Field(
        default=None, description="Inclusive upper bound. Omit if one-sided."
    )
    units: str = Field(description="Units the bounds are stated in.")
    rationale: str = Field(description="Where the source states the criterion.")

    @model_validator(mode="after")
    def _bounds_are_usable(self) -> "EligibilityInterval":
        if self.lo is None and self.hi is None:
            raise ValueError(
                f"EligibilityInterval on {self.target_id!r} has neither lo nor hi; it selects everyone. Drop it instead."
            )
        if self.lo is not None and self.hi is not None and (self.lo >= self.hi):
            raise ValueError(
                f"EligibilityInterval on {self.target_id!r} has lo={self.lo} >= hi={self.hi}, which selects nobody."
            )
        return self


class Cohort(BaseModel):
    model_config = ConfigDict(extra="forbid")
    cohort_id: str = Field(
        description="Stable id. Name it for the patients, not a measurement."
    )
    description: str = Field(description="Who these patients are and on what occasion.")
    scenarios: list[str] = Field(
        description="Scenario(s) this cohort's rows are evaluated under. More than one when the cohort reports a contrast in the same patients, such as a paired pre/post fold change."
    )
    n_c: int = Field(
        ge=1,
        description="Patients the reported statistics are computed over. The resampling n, not the number enrolled or screened, and never a sum across studies.",
    )
    n_c_is_floor: bool = Field(
        default=False,
        description="True when n_c is a lower bound rather than an exact count.",
    )
    source_tag: str = Field(
        description="The single source reporting this cohort. A row drawing on several sources is a pooled estimate, not a cohort, and must be split."
    )
    eligibility: list[EligibilityInterval] = Field(
        default_factory=list,
        description="Inclusion criteria the study applied. Empty when it reports its full sample.",
    )
    notes: str | None = Field(
        default=None, description="Anything the fields above miss."
    )

    @model_validator(mode="after")
    def _well_formed(self) -> "Cohort":
        if not self.scenarios:
            raise ValueError(f"Cohort {self.cohort_id!r} declares no scenarios.")
        if len(set(self.scenarios)) != len(self.scenarios):
            raise ValueError(f"Cohort {self.cohort_id!r} repeats a scenario.")
        return self


class Stratum(BaseModel):
    model_config = ConfigDict(extra="forbid")
    cohorts: list[str] = Field(
        min_length=1,
        description="Every cohort_id these patients belong to. A single entry means patients only that cohort measured.",
    )
    n: int = Field(
        ge=1, description="How many patients. Omit the stratum rather than write 0."
    )

    @model_validator(mode="after")
    def _cohorts_distinct(self) -> "Stratum":
        if len(set(self.cohorts)) != len(self.cohorts):
            raise ValueError(f"Stratum {sorted(self.cohorts)} repeats a cohort_id.")
        return self

    @property
    def key(self) -> frozenset[str]:
        return frozenset(self.cohorts)


class PatientBlock(BaseModel):
    model_config = ConfigDict(extra="forbid")
    block_id: str = Field(description="Stable id. Name it for the study or trial.")
    description: str = Field(
        description="Who these patients are and how the cohorts divide them."
    )
    cohorts: list[str] = Field(
        min_length=2,
        description="The cohort_ids this block spans. A block records sharing BETWEEN cohorts, so one cohort is not a block.",
    )
    strata: list[Stratum] | None = Field(
        default=None,
        description="The partition of the block's patients. Omit when the overlap is known but nobody has counted it.",
    )
    notes: str | None = Field(
        default=None,
        description="Where the source states the split, or why it does not.",
    )

    @model_validator(mode="after")
    def _well_formed(self) -> "PatientBlock":
        if len(set(self.cohorts)) != len(self.cohorts):
            raise ValueError(f"Block {self.block_id!r} repeats a cohort_id.")
        if self.strata is None:
            return self
        if not self.strata:
            raise ValueError(
                f"Block {self.block_id!r} has an empty strata list. Omit the key to declare an uncounted overlap; an empty partition describes no patients."
            )
        keys = [s.key for s in self.strata]
        if len(set(keys)) != len(keys):
            raise ValueError(
                f"Block {self.block_id!r} repeats a stratum. Two lines naming the same cohorts describe one group of patients; sum them."
            )
        declared, named = (set(self.cohorts), set().union(*keys))
        if named - declared:
            raise ValueError(
                f"Block {self.block_id!r} has strata naming {sorted(named - declared)}, which are not in its cohorts."
            )
        if declared - named:
            raise ValueError(
                f"Block {self.block_id!r} spans {sorted(declared - named)} but no stratum places them. Every member needs patients, or it does not belong to the block."
            )
        return self

    @property
    def is_quantified(self) -> bool:
        return self.strata is not None

    @property
    def members(self) -> frozenset[str]:
        return frozenset(self.cohorts)

    @property
    def n_patients(self) -> int | None:
        return None if self.strata is None else sum((s.n for s in self.strata))

    def size_of(self, cohort_id: str) -> int | None:
        if self.strata is None:
            return None
        return sum((s.n for s in self.strata if cohort_id in s.key))

    def overlap(self, a: str, b: str) -> int | None:
        if self.strata is None:
            return None
        return sum((s.n for s in self.strata if a in s.key and b in s.key))


class CohortRegistry(BaseModel):
    model_config = ConfigDict(extra="forbid")
    cohorts: list[Cohort] = Field(default_factory=list)
    blocks: list[PatientBlock] = Field(
        default_factory=list,
        description="Groups of cohorts sharing patients. Cohorts sharing nobody are their own block and need no entry.",
    )

    @model_validator(mode="after")
    def _ids_unique_and_blocks_resolve(self) -> "CohortRegistry":
        ids = [c.cohort_id for c in self.cohorts]
        if len(set(ids)) != len(ids):
            raise ValueError(
                f"Duplicate cohort_id(s): {sorted({i for i in ids if ids.count(i) > 1})}"
            )
        bids = [b.block_id for b in self.blocks]
        if len(set(bids)) != len(bids):
            raise ValueError(
                f"Duplicate block_id(s): {sorted({b for b in bids if bids.count(b) > 1})}"
            )
        by_id = {c.cohort_id: c for c in self.cohorts}
        claimed: dict[str, str] = {}
        for b in self.blocks:
            missing = sorted(set(b.cohorts) - set(by_id))
            if missing:
                raise ValueError(
                    f"Block {b.block_id!r} names {missing}, not in the registry."
                )
            if not b.is_quantified:
                continue
            for cid in b.cohorts:
                if cid in claimed:
                    raise ValueError(
                        f"Cohort {cid!r} is counted by blocks {claimed[cid]!r} and {b.block_id!r}. Its patients can be divided up once; leave one block's strata off to declare an uncounted overlap instead."
                    )
                claimed[cid] = b.block_id
                size = b.size_of(cid)
                if size != by_id[cid].n_c:
                    raise ValueError(
                        f"Block {b.block_id!r} places {size} patients in cohort {cid!r}, which declares n_c={by_id[cid].n_c}. The strata are that cohort's patients, so they have to add up to it."
                    )
        return self

    def as_dict(self) -> dict[str, Cohort]:
        return {c.cohort_id: c for c in self.cohorts}

    def get(self, cohort_id: str) -> Cohort | None:
        return self.as_dict().get(cohort_id)

    def counted_block_for(self, cohort_id: str) -> PatientBlock | None:
        for b in self.blocks:
            if b.is_quantified and cohort_id in b.members:
                return b
        return None

    def uncounted_blocks_for(self, cohort_id: str) -> list[PatientBlock]:
        return [
            b for b in self.blocks if not b.is_quantified and cohort_id in b.members
        ]

    @property
    def uncounted_blocks(self) -> list[PatientBlock]:
        return [b for b in self.blocks if not b.is_quantified]


def load_cohorts(path: Path | str) -> CohortRegistry:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Cohort registry not found: {path}")
    raw = yaml.safe_load(path.read_text()) or {}
    if isinstance(raw, list):
        raw = {"cohorts": raw}
    return CohortRegistry.model_validate(raw)
