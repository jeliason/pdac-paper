#!/usr/bin/env python3
"""Combine Pydantic-valid scout reports into an unverified round index."""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from inventory.schema import ScoutReport  # noqa: E402


ACCESS_SCORE = {
    "open_download": 5,
    "supplement_only": 3,
    "controlled_access": 2,
    "available_on_request": 1,
    "unclear": 0,
    "summary_only": -2,
}
RESOLUTION_SCORE = {
    "individual_patient": 5,
    "sample_level_omics": 4,
    "mixed": 4,
    "image_level": 3,
    "patient_resolved_figure_or_table": 2,
    "time_to_event_curve": 2,
    "aggregate_summary": 0,
    "unclear": 0,
}


def _normal(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", value.lower())


def _nonempty_key(prefix: str, value: str) -> str | None:
    normalized = value.strip().lower().rstrip("/")
    if normalized in {"", "none", "unknown", "n/a"}:
        return None
    return f"{prefix}:{normalized}"


def _candidate_keys(candidate: dict[str, Any]) -> set[str]:
    keys = {f"title:{_normal(candidate['canonical_title'])}"}
    for value in candidate["accession_ids"]:
        if key := _nonempty_key("accession", value):
            keys.add(key)
    for value in candidate["publication_ids"]:
        if key := _nonempty_key("publication", value):
            keys.add(key)
    for support in candidate["source_support"]:
        if key := _nonempty_key("url", support["url"]):
            keys.add(key)
    return keys


def _priority(candidate: dict[str, Any]) -> int:
    return (
        ACCESS_SCORE[candidate["access_status"]]
        + RESOLUTION_SCORE[candidate["data_resolution"]]
        + (2 if candidate["accession_ids"] else 0)
        + (2 if any(s["source_type"] == "data_repository" for s in candidate["source_support"]) else 0)
        + (1 if candidate["novelty"] == "likely_new" else 0)
    )


def _cluster(records: list[dict[str, Any]]) -> list[list[dict[str, Any]]]:
    parent = list(range(len(records)))

    def find(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left: int, right: int) -> None:
        left_root, right_root = find(left), find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    by_key: dict[str, list[int]] = defaultdict(list)
    for index, record in enumerate(records):
        for key in _candidate_keys(record["candidate"]):
            by_key[key].append(index)
    for indexes in by_key.values():
        for index in indexes[1:]:
            union(indexes[0], index)

    grouped: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for index, record in enumerate(records):
        grouped[find(index)].append(record)
    return list(grouped.values())


def _join(values: list[str]) -> str:
    return " | ".join(values)


def _write_csv(path: Path, clusters: list[dict[str, Any]]) -> None:
    fields = [
        "cluster_id",
        "priority_score",
        "discovery_count",
        "assignments",
        "canonical_title",
        "short_name",
        "novelty",
        "access_status",
        "data_resolution",
        "sample_size",
        "clinical_setting",
        "accession_ids",
        "publication_ids",
        "modalities",
        "endpoints",
        "available_data",
        "source_urls",
        "verification_notes",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for cluster in clusters:
            candidate = cluster["representative"]
            writer.writerow(
                {
                    "cluster_id": cluster["cluster_id"],
                    "priority_score": cluster["priority_score"],
                    "discovery_count": cluster["discovery_count"],
                    "assignments": _join(cluster["assignments"]),
                    "canonical_title": candidate["canonical_title"],
                    "short_name": candidate["short_name"],
                    "novelty": candidate["novelty"],
                    "access_status": candidate["access_status"],
                    "data_resolution": candidate["data_resolution"],
                    "sample_size": candidate["sample_size"],
                    "clinical_setting": candidate["clinical_setting"],
                    "accession_ids": _join(candidate["accession_ids"]),
                    "publication_ids": _join(candidate["publication_ids"]),
                    "modalities": _join(candidate["modalities"]),
                    "endpoints": _join(candidate["endpoints"]),
                    "available_data": candidate["available_data"],
                    "source_urls": _join([s["url"] for s in candidate["source_support"]]),
                    "verification_notes": _join(candidate["verification_notes"]),
                }
            )


def _table(counter: Counter[str]) -> list[str]:
    return ["| Value | Count |", "|---|---:|"] + [
        f"| `{name}` | {count} |" for name, count in counter.most_common()
    ]


def _write_summary(path: Path, index: dict[str, Any]) -> None:
    clusters = index["clusters"]
    records = [record for cluster in clusters for record in cluster["records"]]
    candidates = [record["candidate"] for record in records]
    assignments = Counter(record["assignment_id"] for record in records)
    access = Counter(candidate["access_status"] for candidate in candidates)
    resolution = Counter(candidate["data_resolution"] for candidate in candidates)
    multi = [cluster for cluster in clusters if cluster["discovery_count"] > 1]

    lines = [
        "# PDAC data inventory: scouting round 1",
        "",
        "> These are unverified scout findings, not curated evidence records or Maple targets.",
        "> Accessions, cohort definitions, data resolution, and reuse rights require independent verification.",
        "",
        "## Result",
        "",
        f"- {index['report_count']} completed scout assignments",
        f"- {index['raw_candidate_count']} raw candidate records",
        f"- {index['candidate_cluster_count']} exact-linkage candidate clusters",
        f"- {index['raw_candidate_count'] - index['candidate_cluster_count']} repeated discoveries merged",
        f"- {len(multi)} candidates discovered by more than one scout",
        "",
        "Deduplication is conservative and deterministic: records merge only when they share an exact normalized title, accession, publication identifier, or direct source URL. Near-duplicates may remain.",
        "",
        "## Candidates by scout",
        "",
        *_table(assignments),
        "",
        "## Access status",
        "",
        *_table(access),
        "",
        "## Data resolution",
        "",
        *_table(resolution),
        "",
        "## High-priority verification queue",
        "",
        "This ordering is a triage heuristic, not an evidence grade. It favors open access, patient/sample-level resolution, explicit accessions, repository support, and repeated discovery.",
        "",
        "| Rank | Candidate | Access | Resolution | Hits | Accessions |",
        "|---:|---|---|---|---:|---|",
    ]
    for rank, cluster in enumerate(clusters[:20], 1):
        candidate = cluster["representative"]
        accessions = ", ".join(candidate["accession_ids"]) or "—"
        title = candidate["canonical_title"].replace("|", "/")
        lines.append(
            f"| {rank} | {title} | `{candidate['access_status']}` | "
            f"`{candidate['data_resolution']}` | {cluster['discovery_count']} | {accessions} |"
        )

    lines.extend(
        [
            "",
            "## Repeated discoveries",
            "",
        ]
    )
    for cluster in multi:
        candidate = cluster["representative"]
        lines.append(
            f"- **{candidate['canonical_title']}** — {cluster['discovery_count']} records from "
            f"{', '.join(cluster['assignments'])}."
        )
    lines.extend(
        [
            "",
            "## Next step",
            "",
            "Verify the top candidate clusters against primary publications and repository landing pages, then record whether the claimed files, patient identifiers, endpoints, timing, and cohort links are actually present. No candidate should enter the calibration corpus solely from this scouting output.",
            "",
        ]
    )
    path.write_text("\n".join(lines))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", nargs="+", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    records: list[dict[str, Any]] = []
    report_ids: list[str] = []
    for path in args.reports:
        report = ScoutReport.model_validate_json(path.read_text())
        if report.assignment_id in report_ids:
            raise ValueError(f"Duplicate assignment report: {report.assignment_id}")
        report_ids.append(report.assignment_id)
        for candidate in report.candidates:
            records.append(
                {
                    "assignment_id": report.assignment_id,
                    "candidate": candidate.model_dump(mode="json"),
                }
            )

    clusters = []
    for records_in_cluster in _cluster(records):
        representative_record = max(
            records_in_cluster,
            key=lambda item: _priority(item["candidate"]),
        )
        representative = representative_record["candidate"]
        discovery_count = len(records_in_cluster)
        clusters.append(
            {
                "priority_score": _priority(representative) + min(3, discovery_count - 1),
                "discovery_count": discovery_count,
                "assignments": sorted({item["assignment_id"] for item in records_in_cluster}),
                "representative": representative,
                "records": records_in_cluster,
            }
        )
    clusters.sort(
        key=lambda item: (
            -item["priority_score"],
            -item["discovery_count"],
            item["representative"]["canonical_title"].lower(),
        )
    )
    for index, cluster in enumerate(clusters, 1):
        cluster["cluster_id"] = f"round1_{index:03d}"

    output = {
        "schema_version": 1,
        "status": "unverified_scout_round",
        "report_count": len(report_ids),
        "reports": report_ids,
        "raw_candidate_count": len(records),
        "candidate_cluster_count": len(clusters),
        "clusters": clusters,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "scout-index.json").write_text(json.dumps(output, indent=2) + "\n")
    _write_csv(args.output_dir / "scout-index.csv", clusters)
    _write_summary(args.output_dir / "README.md", output)
    print(
        f"Wrote {len(records)} records in {len(clusters)} clusters from "
        f"{len(report_ids)} reports to {args.output_dir}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
