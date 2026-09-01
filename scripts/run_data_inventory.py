#!/usr/bin/env python3
"""Fan out reproducible PDAC dataset-discovery scouts through the Responses API."""

from __future__ import annotations

import argparse
import asyncio
import json
import os
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml
from openai import AsyncOpenAI

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from inventory.schema import ScoutReport  # noqa: E402


SCOUT_INSTRUCTIONS = """\
You are a biomedical evidence scout helping build a calibration-data inventory
for a mechanistic quantitative-systems-pharmacology model of pancreatic ductal
adenocarcinoma (PDAC). Search the web extensively and return only structured
output matching the supplied schema.

This is discovery, not curation. Include promising datasets even when access is
controlled or details remain uncertain, but label every record unverified and
state uncertainty explicitly. Never invent an accession, sample size, endpoint,
or URL. Prefer primary publications, repository landing pages, trial registries,
and supplements. Reviews and search indexes may generate leads but do not by
themselves verify a dataset. Distinguish PDAC from mixed pancreatic neoplasms.

For each candidate, determine what observations are actually reusable—not just
what analyses a paper reports. Record patient/donor count rather than cell count
where possible. Look for cohort reuse, nested subsets, multiple publications
from one trial, informative selection, censoring, assay limits, and whether
purported patient-level values are merely digitizable figures. Suggest model
mappings and likelihood families conservatively.

Search beyond the seed queries. Follow accession links and data-availability
statements. Continue until additional searches mostly repeat candidates. Direct
source URLs must accompany narrow support claims. If a fact is not supported,
put it in verification_notes rather than presenting it as established.

Return only the 4-8 strongest distinct candidates. Prefer fewer well-supported
records over a long list. Keep every field concise: enough to support triage,
not a prose review of the paper.
"""


@dataclass(frozen=True)
class RunConfig:
    model: str
    reasoning_effort: str
    concurrency: int
    max_tool_calls: int
    max_output_tokens: int


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")
    tmp.replace(path)


def _load_assignments(path: Path) -> list[dict[str, Any]]:
    document = yaml.safe_load(path.read_text())
    if document.get("version") != 1:
        raise ValueError(f"Unsupported assignment version in {path}")
    assignments = document.get("assignments")
    if not isinstance(assignments, list) or not assignments:
        raise ValueError(f"No assignments found in {path}")
    ids = [item.get("id") for item in assignments]
    if any(not item for item in ids) or len(ids) != len(set(ids)):
        raise ValueError("Every assignment must have a unique non-empty id")
    return assignments


def _known_source_tags() -> list[str]:
    path = REPO / "corpus" / "cohorts.yaml"
    if not path.exists():
        return []
    document = yaml.safe_load(path.read_text()) or {}
    tags = {
        cohort.get("source_tag")
        for cohort in document.get("cohorts", [])
        if isinstance(cohort, dict) and cohort.get("source_tag")
    }
    return sorted(tags)


def _api_key_from_env_file(path: Path) -> str:
    """Read only OPENAI_API_KEY from a dotenv-style file without exporting it."""
    if not path.is_file():
        raise ValueError(f"Environment file does not exist: {path}")
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        name, value = line.split("=", 1)
        name = name.strip()
        if name.startswith("export "):
            name = name.removeprefix("export ").strip()
        if name != "OPENAI_API_KEY":
            continue
        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in {"'", '"'}:
            value = value[1:-1]
        if not value:
            raise ValueError(f"OPENAI_API_KEY is empty in {path}")
        return value
    raise ValueError(f"OPENAI_API_KEY is not defined in {path}")


def _resolve_api_key(env_file: Path | None) -> str:
    if env_file is not None:
        return _api_key_from_env_file(env_file.expanduser().resolve())
    value = os.getenv("OPENAI_API_KEY")
    if not value:
        raise RuntimeError(
            "OPENAI_API_KEY is not configured. Export a project-scoped key or "
            "pass --env-file; never commit it or pass it as a command-line value."
        )
    return value


def _assignment_prompt(assignment: dict[str, Any], known_tags: list[str]) -> str:
    return json.dumps(
        {
            "assignment": assignment,
            "known_corpus_source_tags": known_tags,
            "instructions": {
                "minimum_search_behavior": (
                    "Use multiple distinct queries and follow primary-source or "
                    "repository links before returning a candidate."
                ),
                "known_data_policy": (
                    "Do not suppress known datasets: mark likely matches so the "
                    "inventory can measure coverage, while emphasizing additions."
                ),
            },
        },
        indent=2,
    )


async def _run_scout(
    client: AsyncOpenAI,
    assignment: dict[str, Any],
    known_tags: list[str],
    config: RunConfig,
    output_dir: Path,
    semaphore: asyncio.Semaphore,
) -> dict[str, Any]:
    assignment_id = assignment["id"]
    started_at = _utc_now()
    async with semaphore:
        try:
            response = await client.responses.parse(
                model=config.model,
                instructions=SCOUT_INSTRUCTIONS,
                input=_assignment_prompt(assignment, known_tags),
                tools=[{"type": "web_search"}],
                include=["web_search_call.action.sources"],
                text_format=ScoutReport,
                reasoning={"effort": config.reasoning_effort},
                max_tool_calls=config.max_tool_calls,
                max_output_tokens=config.max_output_tokens,
                store=False,
                metadata={
                    "project": "pdac-evidence-inventory",
                    "assignment": assignment_id,
                },
            )
            parsed = response.output_parsed
            if parsed is None:
                raise RuntimeError("Response completed without parsed scout output")
            if parsed.assignment_id != assignment_id:
                raise RuntimeError(
                    f"Response assignment_id {parsed.assignment_id!r} does not "
                    f"match {assignment_id!r}"
                )
            _write_json(output_dir / "reports" / f"{assignment_id}.json", parsed.model_dump(mode="json"))
            _write_json(
                output_dir / "responses" / f"{assignment_id}.json",
                response.model_dump(mode="json", warnings=False),
            )
            usage = response.usage.model_dump(mode="json") if response.usage else None
            return {
                "assignment_id": assignment_id,
                "status": "completed",
                "response_id": response.id,
                "candidate_count": len(parsed.candidates),
                "usage": usage,
                "started_at": started_at,
                "completed_at": _utc_now(),
            }
        except Exception as exc:  # preserve other scouts if one request fails
            error = {
                "assignment_id": assignment_id,
                "status": "failed",
                "error_type": type(exc).__name__,
                "error": str(exc),
                "started_at": started_at,
                "completed_at": _utc_now(),
            }
            _write_json(output_dir / "errors" / f"{assignment_id}.json", error)
            return error


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--assignments-file",
        type=Path,
        default=REPO / "inventory" / "assignments.yaml",
    )
    parser.add_argument("--assignment", action="append", default=[])
    parser.add_argument("--limit", type=int)
    parser.add_argument("--model", default=os.getenv("PDAC_INVENTORY_MODEL", "gpt-5.6-terra"))
    parser.add_argument(
        "--reasoning-effort",
        choices=["low", "medium", "high", "xhigh"],
        default="medium",
    )
    parser.add_argument("--concurrency", type=int, default=4)
    parser.add_argument("--max-tool-calls", type=int, default=12)
    parser.add_argument("--max-output-tokens", type=int, default=18000)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument(
        "--env-file",
        type=Path,
        help="Read OPENAI_API_KEY from this dotenv file without exporting or copying it.",
    )
    parser.add_argument("--dry-run", action="store_true")
    return parser


async def _async_main(args: argparse.Namespace) -> int:
    assignments = _load_assignments(args.assignments_file)
    if args.assignment:
        wanted = set(args.assignment)
        assignments = [item for item in assignments if item["id"] in wanted]
        missing = wanted - {item["id"] for item in assignments}
        if missing:
            raise ValueError(f"Unknown assignments: {', '.join(sorted(missing))}")
    if args.limit is not None:
        if args.limit < 1:
            raise ValueError("--limit must be positive")
        assignments = assignments[: args.limit]
    if args.concurrency < 1:
        raise ValueError("--concurrency must be positive")

    planned = {
        "model": args.model,
        "reasoning_effort": args.reasoning_effort,
        "concurrency": args.concurrency,
        "max_tool_calls": args.max_tool_calls,
        "max_output_tokens": args.max_output_tokens,
        "env_file": str(args.env_file.resolve()) if args.env_file else None,
        "assignments": [item["id"] for item in assignments],
        "overlap_groups": {
            item["id"]: item["overlap_group"] for item in assignments
        },
    }
    if args.dry_run:
        print(json.dumps(planned, indent=2))
        return 0
    api_key = _resolve_api_key(args.env_file)

    run_stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    output_dir = args.output_dir or REPO / "inventory" / "runs" / run_stamp
    output_dir.mkdir(parents=True, exist_ok=False)
    _write_json(output_dir / "plan.json", planned)
    (output_dir / "assignments.yaml").write_text(args.assignments_file.read_text())

    config = RunConfig(
        model=args.model,
        reasoning_effort=args.reasoning_effort,
        concurrency=args.concurrency,
        max_tool_calls=args.max_tool_calls,
        max_output_tokens=args.max_output_tokens,
    )
    client = AsyncOpenAI(api_key=api_key)
    semaphore = asyncio.Semaphore(config.concurrency)
    known_tags = _known_source_tags()
    records = await asyncio.gather(
        *[
            _run_scout(client, assignment, known_tags, config, output_dir, semaphore)
            for assignment in assignments
        ]
    )
    manifest = {
        "created_at": _utc_now(),
        "output_dir": str(output_dir),
        "plan": planned,
        "results": records,
        "completed": sum(item["status"] == "completed" for item in records),
        "failed": sum(item["status"] == "failed" for item in records),
        "candidate_count": sum(item.get("candidate_count", 0) for item in records),
    }
    _write_json(output_dir / "manifest.json", manifest)
    print(json.dumps(manifest, indent=2))
    return 1 if manifest["failed"] else 0


def main() -> int:
    args = _parser().parse_args()
    try:
        return asyncio.run(_async_main(args))
    except (RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
