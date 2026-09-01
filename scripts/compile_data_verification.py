#!/usr/bin/env python3
"""Validate and compile source-checked dataset reports into review artifacts."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from inventory.verification import VerificationReport  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reports-dir", type=Path, required=True)
    parser.add_argument(
        "--output-stem",
        type=Path,
        default=REPO_ROOT / "inventory/rounds/round1/verification-priority1",
    )
    return parser.parse_args()


def load_reports(reports_dir: Path) -> list[VerificationReport]:
    reports = [
        VerificationReport.model_validate_json(path.read_text())
        for path in sorted(reports_dir.glob("*.json"))
    ]
    if not reports:
        raise SystemExit(f"No JSON reports found in {reports_dir}")
    cluster_ids = [report.cluster_id for report in reports]
    if len(cluster_ids) != len(set(cluster_ids)):
        raise SystemExit("Duplicate cluster IDs in verification reports")
    return reports


def source_urls(report: VerificationReport) -> list[str]:
    urls = {
        source.url
        for claim in report.claims
        for source in claim.sources
    }
    urls.update(asset.url for asset in report.assets)
    return sorted(urls)


def render_markdown(reports: list[VerificationReport]) -> str:
    lines = [
        "# Priority dataset verification — round 1",
        "",
        "Status: source-checked machine verification with targeted file-level spot checks. "
        "This is a review artifact, not an evidence registry or calibration admission list.",
        "",
        "All reports passed the strict `VerificationReport` Pydantic model. A dataset is "
        "not calibration-ready merely because its identity and files are verified.",
        "",
    ]
    for report in reports:
        lines.extend(
            [
                f"## {report.cluster_id}: {report.canonical_title}",
                "",
                f"- Verdict: `{report.overall_verdict}`",
                f"- Model utility: `{report.model_utility}`",
                f"- Interpretation: {report.model_utility_rationale}",
                "",
                "Verified usable observations:",
                "",
            ]
        )
        lines.extend(f"- {observation}" for observation in report.verified_usable_observations)
        lines.extend(["", "Corrections and unresolved claims:", ""])
        for claim in report.claims:
            if claim.status != "verified":
                lines.append(f"- `{claim.status}` — {claim.claim_name}: {claim.finding}")
        lines.extend(["", "Remaining blockers:", ""])
        lines.extend(f"- {question}" for question in report.blocking_questions)
        lines.extend(
            [
                "",
                f"Next action: {report.recommended_next_action}",
                "",
                "Primary/official sources:",
                "",
            ]
        )
        lines.extend(f"- {url}" for url in source_urls(report))
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def main() -> None:
    args = parse_args()
    reports = load_reports(args.reports_dir)
    output_stem = args.output_stem
    output_stem.parent.mkdir(parents=True, exist_ok=True)

    payload = {
        "artifact_type": "dataset_verification_review",
        "verification_status": "source_checked_machine_verification",
        "report_count": len(reports),
        "reports": [report.model_dump(mode="json") for report in reports],
    }
    output_stem.with_suffix(".json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n"
    )
    output_stem.with_suffix(".md").write_text(render_markdown(reports))
    print(
        json.dumps(
            {
                "reports": len(reports),
                "json": str(output_stem.with_suffix(".json")),
                "markdown": str(output_stem.with_suffix(".md")),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
