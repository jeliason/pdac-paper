#!/usr/bin/env python3
"""Inventory measurement metadata on the PDAC CalibrationTarget corpus.

This is deliberately a read-only audit.  It distinguishes empirical calibration
targets from mechanistic constraints and from prediction YAMLs before reporting
which empirical records can receive a structured ``measurement_context``.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import yaml


@dataclass(frozen=True)
class Record:
    path: Path
    target_id: str
    excluded: bool
    epistemic_basis: str | None
    cohort_id: str | None
    source_tag: str | None
    quantity_kind: str | None
    assay_modality: str | None
    experimental_denominator: str | None
    system: str | None
    species: str | None
    spread_source: str | None
    has_readout: bool

    @property
    def mechanistic(self) -> bool:
        return self.epistemic_basis == "mechanistic"

    @property
    def migration_class(self) -> str:
        if self.mechanistic:
            return "mechanistic_exempt"
        if self.has_readout:
            return "empirical_modern_excluded" if self.excluded else "empirical_modern_active"
        return "empirical_legacy_excluded" if self.excluded else "empirical_legacy_active"


def _mapping(path: Path) -> dict[str, Any] | None:
    try:
        value = yaml.safe_load(path.read_text())
    except yaml.YAMLError as exc:
        raise SystemExit(f"cannot parse {path}: {exc}") from exc
    return value if isinstance(value, dict) else None


def _source_tag(doc: dict[str, Any]) -> str | None:
    source = doc.get("primary_data_source") or {}
    return source.get("source_tag")


def records(root: Path) -> tuple[list[Record], Counter[str]]:
    found: list[Record] = []
    non_targets: Counter[str] = Counter()
    for path in sorted(root.rglob("*.yaml")):
        doc = _mapping(path)
        if doc is None:
            non_targets["non_mapping_yaml"] += 1
            continue
        if "calibration_target_id" not in doc:
            if "observable" in doc:
                non_targets["observable_without_calibration_target_id"] += 1
            elif "target_id" in doc and "calibration" in doc:
                non_targets["submodel_target"] += 1
            else:
                non_targets["supporting_yaml"] += 1
            continue

        observable = doc.get("observable") or {}
        readout = observable.get("readout") or {}
        context = doc.get("experimental_context") or {}
        observed = (doc.get("empirical_data") or {}).get("observed_distribution") or {}
        found.append(
            Record(
                path=path,
                target_id=str(doc["calibration_target_id"]),
                excluded="excluded" in path.parts,
                epistemic_basis=doc.get("epistemic_basis"),
                cohort_id=doc.get("cohort_id"),
                source_tag=_source_tag(doc),
                quantity_kind=readout.get("quantity_kind"),
                assay_modality=readout.get("assay_modality"),
                experimental_denominator=readout.get("experimental_denominator"),
                system=context.get("system"),
                species=context.get("species"),
                spread_source=observed.get("spread_source"),
                has_readout=bool(readout),
            )
        )
    return found, non_targets


def _table(counter: Counter[Any], first_heading: str) -> Iterable[str]:
    yield f"| {first_heading} | Targets |"
    yield "|---|---:|"
    for value, count in counter.most_common():
        yield f"| `{value}` | {count} |"


def markdown(found: list[Record], non_targets: Counter[str], root: Path) -> str:
    lines = [
        "# Calibration-target measurement metadata inventory",
        "",
        f"Corpus: `{root}`",
        "",
        f"CalibrationTarget records: **{len(found)}**",
        "",
        "## Migration classes",
        "",
    ]
    lines.extend(_table(Counter(r.migration_class for r in found), "Class"))

    empirical = [r for r in found if not r.mechanistic]
    modern = [r for r in empirical if r.has_readout]
    lines.extend(["", "## Existing empirical readouts", ""])
    lines.extend(_table(Counter(r.quantity_kind for r in modern), "Quantity kind"))
    lines.extend(["", "### Assays", ""])
    lines.extend(_table(Counter(r.assay_modality for r in modern), "Assay modality"))
    lines.extend(["", "### Experimental systems", ""])
    lines.extend(_table(Counter(r.system for r in empirical), "System"))

    by_source: dict[str, list[Record]] = defaultdict(list)
    for record in [r for r in modern if not r.excluded]:
        by_source[record.source_tag or "MISSING"].append(record)
    lines.extend(
        [
            "",
            "## Active targets by source",
            "",
            "| Source tag | Targets | Target IDs |",
            "|---|---:|---|",
        ]
    )
    for source, source_records in sorted(
        by_source.items(), key=lambda item: (-len(item[1]), item[0])
    ):
        ids = ", ".join(f"`{r.target_id}`" for r in source_records)
        lines.append(f"| `{source}` | {len(source_records)} | {ids} |")

    legacy = [r for r in empirical if not r.has_readout]
    lines.extend(
        [
            "",
            "## Empirical legacy targets without a readout",
            "",
            "These require a readout migration before measurement context can be required.",
            "",
        ]
    )
    lines.extend(f"- `{r.path}`" for r in legacy)

    denominators = Counter(
        r.experimental_denominator for r in modern if r.experimental_denominator
    )
    lines.extend(
        [
            "",
            "## Denominator strings already present",
            "",
            f"Distinct non-empty strings: **{len(denominators)}**",
            "",
        ]
    )
    for value, count in denominators.most_common():
        lines.append(f"- {count} x `{value}`")

    lines.extend(["", "## YAMLs outside CalibrationTarget migration scope", ""])
    lines.extend(_table(non_targets, "Class"))
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", type=Path, default=Path("corpus"))
    args = parser.parse_args()
    found, non_targets = records(args.corpus)
    print(markdown(found, non_targets, args.corpus))


if __name__ == "__main__":
    main()
