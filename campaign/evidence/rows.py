"""Validated published targets and their resolved calibration rows."""

from __future__ import annotations
import statistics as _stats
from dataclasses import dataclass
from pathlib import Path
import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator
from campaign.evidence.cohorts import CohortRegistry, load_cohorts
from campaign.evidence.stats import (
    LOGIT_KINDS,
    SCALE_BY_KIND,
    SCALE_STATS,
    SUPPORTED_STATS,
    TRANSFORMS,
    StatKind,
    scale_for_kind,
)

KNOWN_CONVENTIONS = frozenset({"type2", "type4", "type6", "type7", "type8"})


class Statistic(BaseModel):
    model_config = ConfigDict(extra="forbid")
    stat: StatKind = Field(description="Which estimator this number is.")
    value: float = Field(description="The printed number, in the target's units.")
    p: float | None = Field(
        default=None,
        ge=0.0,
        le=1.0,
        description="Which quantile, for stat: quantile. Required there, absent otherwise.",
    )

    @model_validator(mode="after")
    def _p_matches_stat(self) -> "Statistic":
        if self.stat is StatKind.QUANTILE and self.p is None:
            raise ValueError("a quantile statistic must say which quantile, via p")
        if self.stat is not StatKind.QUANTILE and self.p is not None:
            raise ValueError(
                f"stat {self.stat.value!r} carries a p, which only quantile takes"
            )
        if self.stat in SCALE_STATS and self.value < 0:
            raise ValueError(
                f"stat {self.stat.value!r} is a width and cannot be negative"
            )
        return self


class Target(BaseModel):
    model_config = ConfigDict(extra="forbid")
    target_id: str = Field(description="Stable id, unique across the corpus.")
    cohort_id: str = Field(description="The cohort these patients are. Exactly one.")
    readout: str = Field(
        description="What the model must produce. Resolved by the Surrogate."
    )
    quantity_kind: str = Field(
        description="What sort of quantity it is (fraction, concentration, ...). Decides the scale the residual is measured on; see stats.SCALE_BY_KIND."
    )
    units: str = Field(description="Units the values are stated in.")
    assay_modality: str = Field(
        description="Closed-category measurement technology. It may be activated as one reference-coded measurement-correction field."
    )
    measurement_context: dict[str, str] = Field(
        description="Closed-category factual measurement metadata. The fit explicitly selects which fields, if any, create correction columns."
    )
    n: int | None = Field(
        default=None,
        ge=1,
        description="Reserved for target-specific sample sizes. The current covariance model cannot determine dependence among partially observed targets from their sample sizes alone, so this must be omitted or equal the cohort's n_c.",
    )
    quantile_convention: str | None = Field(
        default=None,
        description="The estimator convention, if the source recorded one. Almost none do.",
    )
    statistics: list[Statistic] = Field(
        min_length=1, description="What the source printed."
    )
    notes: str | None = Field(default=None)

    @model_validator(mode="after")
    def _well_formed(self) -> "Target":
        if (
            self.quantile_convention is not None
            and self.quantile_convention not in KNOWN_CONVENTIONS
        ):
            raise ValueError(
                f"Target {self.target_id!r} records convention {self.quantile_convention!r}; known: {sorted(KNOWN_CONVENTIONS)}"
            )
        bad = sorted(
            {s.stat.value for s in self.statistics if s.stat not in SUPPORTED_STATS}
        )
        if bad:
            raise ValueError(
                f"Target {self.target_id!r} carries {bad}, which have no evaluator. That is corpus work, not a silent drop."
            )
        seen = {(s.stat, s.p) for s in self.statistics}
        if len(seen) != len(self.statistics):
            raise ValueError(
                f"Target {self.target_id!r} prints the same statistic twice."
            )
        return self

    @property
    def scale_ref(self) -> float:
        levels = [abs(s.value) for s in self.statistics if s.stat not in SCALE_STATS]
        positive = [v for v in levels if v > 0]
        return float(_stats.median(positive)) if positive else 1.0

    @property
    def is_logit_channel(self) -> bool:
        return self.quantity_kind in LOGIT_KINDS


@dataclass(frozen=True)
class RowSpec:
    target_id: str
    cohort_id: str
    stat: StatKind
    value: float
    n: int
    readout: str
    quantity_kind: str
    assay_modality: str
    measurement_context: dict[str, str]
    scale: str
    scale_ref: float
    p: float | None = None
    convention: str = "type7"
    convention_recorded: bool = False

    @property
    def is_scale(self) -> bool:
        return self.stat in SCALE_STATS

    @property
    def commutes(self) -> bool:
        return self.stat in (StatKind.QUANTILE, StatKind.MIN, StatKind.MAX)

    @property
    def label(self) -> str:
        p = f"q{self.p:g}" if self.stat is StatKind.QUANTILE else self.stat.value
        return f"{self.target_id}/{p}"


class Corpus(BaseModel):
    model_config = ConfigDict(extra="forbid")
    targets: list[Target] = Field(min_length=1)
    cohorts: CohortRegistry = Field(default_factory=CohortRegistry)
    default_convention: str = Field(
        default="type7",
        description="Assumed where a target records none, which is nearly everywhere.",
    )
    scale_kinds: dict[str, str] = Field(
        default_factory=dict,
        description="Extra quantity_kind -> scale entries, for kinds the built-in table does not carry. The built-ins are cell-biology heavy (density, count, concentration); a pressure, a volume or a rate needs declaring. Values are one of TRANSFORMS. An entry here overrides a built-in of the same name.",
    )

    @property
    def scale_of_kind(self) -> dict[str, str]:
        return {**SCALE_BY_KIND, **self.scale_kinds}

    @model_validator(mode="after")
    def _targets_resolve(self) -> "Corpus":
        ids = [t.target_id for t in self.targets]
        if len(set(ids)) != len(ids):
            raise ValueError(
                f"Duplicate target_id(s): {sorted({i for i in ids if ids.count(i) > 1})}"
            )
        if self.default_convention not in KNOWN_CONVENTIONS:
            raise ValueError(
                f"default_convention {self.default_convention!r}; known: {sorted(KNOWN_CONVENTIONS)}"
            )
        bad_scale = sorted(
            {v for v in self.scale_kinds.values() if v not in TRANSFORMS}
        )
        if bad_scale:
            raise ValueError(
                f"scale_kinds names scales {bad_scale}; known: {sorted(TRANSFORMS)}"
            )
        table = self.scale_of_kind
        unkinded = sorted(
            {t.quantity_kind for t in self.targets if t.quantity_kind not in table}
        )
        if unkinded:
            raise ValueError(
                f"quantity kinds with no scale: {unkinded}. Known: {sorted(table)}. Declare them in scale_kinds. Raw units are not a fallback: they assert the quantity may sit anywhere on the line."
            )
        known = self.cohorts.as_dict()
        for t in self.targets:
            if t.cohort_id not in known:
                raise ValueError(
                    f"Target {t.target_id!r} names cohort {t.cohort_id!r}, not in the registry."
                )
            if t.n is not None and t.n != known[t.cohort_id].n_c:
                raise ValueError(
                    f"Target {t.target_id!r} declares n={t.n} on cohort {t.cohort_id!r}, which has n_c={known[t.cohort_id].n_c}. Target-specific sample sizes are not supported yet: V^boot also needs the overlap of the evaluable patient subsets across targets. Omit target n to use n_c."
                )
        return self

    @property
    def rows(self) -> list[RowSpec]:
        n_of = {c.cohort_id: c.n_c for c in self.cohorts.cohorts}
        table = self.scale_of_kind
        out: list[RowSpec] = []
        for t in sorted(self.targets, key=lambda t: t.target_id):
            ref, conv = (t.scale_ref, t.quantile_convention)
            for s in t.statistics:
                out.append(
                    RowSpec(
                        target_id=t.target_id,
                        cohort_id=t.cohort_id,
                        stat=s.stat,
                        value=s.value,
                        n=t.n if t.n is not None else n_of[t.cohort_id],
                        readout=t.readout,
                        quantity_kind=t.quantity_kind,
                        assay_modality=t.assay_modality,
                        measurement_context=dict(t.measurement_context),
                        scale=scale_for_kind(t.quantity_kind, s.stat, table),
                        scale_ref=ref,
                        p=s.p,
                        convention=conv or self.default_convention,
                        convention_recorded=conv is not None,
                    )
                )
        return out

    def by_cohort(self) -> dict[str, list[RowSpec]]:
        out: dict[str, list[RowSpec]] = {}
        for r in self.rows:
            out.setdefault(r.cohort_id, []).append(r)
        return out

    @property
    def row_cohorts(self) -> list[frozenset[str]]:
        return [frozenset({t.cohort_id}) for t in self.targets]


def load_corpus(path: Path | str, cohorts: Path | str | None = None) -> Corpus:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Corpus not found: {path}")
    raw = yaml.safe_load(path.read_text()) or {}
    if isinstance(raw, list):
        raw = {"targets": raw}
    if cohorts is not None:
        if "cohorts" in raw:
            raise ValueError(
                f"{path} already carries cohorts and a separate registry was given; one of the two is stale."
            )
        raw["cohorts"] = load_cohorts(cohorts).model_dump()
    return Corpus.model_validate(raw)
