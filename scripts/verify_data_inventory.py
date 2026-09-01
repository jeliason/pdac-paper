#!/usr/bin/env python3
"""Source-check selected PDAC scout candidates through parallel API verifiers."""

from __future__ import annotations

import argparse
import asyncio
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from openai import AsyncOpenAI

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from inventory.verification import VerificationReport  # noqa: E402


INSTRUCTIONS = """\
You are verifying one candidate dataset for a PDAC quantitative-systems-
pharmacology evidence inventory. This is a source audit, not another discovery
summary. Return only the supplied Pydantic structure.

Use primary sources: official repository/accession landing pages and manifests,
the primary publication, its supplements, dataset documentation, and official
trial records. Search indexes and snippets can lead you to sources but cannot
verify claims. Open the source itself before citing it. Never invent an
accession, patient count, file, variable, linkage field, license, or URL.

Independently check at least these claims: dataset identity/accessions; PDAC
specificity; unique patient/donor count versus samples/ROIs/cells; access and
downloadability; released file types; patient/donor identifiers and cross-file
linkage; longitudinal or paired structure; treatment/arm linkage; endpoint and
censoring variables; and overlap with the study described by the publication.
Correct the scout record explicitly when necessary. If the landing page does
not establish a fact, mark it unresolved rather than inferring it.

`download_verified=true` means the official page or manifest exposes actual
downloadable files, not merely that a publication says data are available.
Describe the reusable observations that are truly present. Assess current-model
utility conservatively: the present model has tumor burden, immune, myeloid,
CAF, cytokine, collagen, vascular, GVAX, and anti-PD-1 mechanisms, but no CA19-9
or ctDNA observation model, no survival/recurrence hazard, no metastatic lesion
compartment, and no chemotherapy/paricalcitol mechanism.

Keep the report concise. Every claim check requires a direct source that shows
what was verified, contradicted, or left unresolved.
"""


def _write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")
    temporary.replace(path)


def _api_key(path: Path) -> str:
    if not path.is_file():
        raise ValueError(f"Environment file does not exist: {path}")
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        name, value = line.split("=", 1)
        name = name.strip().removeprefix("export ").strip()
        if name != "OPENAI_API_KEY":
            continue
        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in {"'", '"'}:
            value = value[1:-1]
        if value:
            return value
    raise ValueError(f"OPENAI_API_KEY is not defined in {path}")


def _load_clusters(path: Path, cluster_ids: list[str]) -> list[dict[str, Any]]:
    index = json.loads(path.read_text())
    by_id = {cluster["cluster_id"]: cluster for cluster in index["clusters"]}
    missing = sorted(set(cluster_ids) - set(by_id))
    if missing:
        raise ValueError(f"Unknown cluster IDs: {', '.join(missing)}")
    return [by_id[cluster_id] for cluster_id in cluster_ids]


def _prompt(cluster: dict[str, Any]) -> str:
    representative = cluster["representative"]
    alternate_sources = sorted(
        {
            source["url"]
            for record in cluster["records"]
            for source in record["candidate"]["source_support"]
        }
    )
    return json.dumps(
        {
            "cluster_id": cluster["cluster_id"],
            "scout_candidate": representative,
            "all_scout_source_urls": alternate_sources,
            "required_output_identity": {
                "cluster_id": cluster["cluster_id"],
                "canonical_title": representative["canonical_title"],
            },
        },
        indent=2,
    )


async def _verify_one(
    client: AsyncOpenAI,
    cluster: dict[str, Any],
    output_dir: Path,
    semaphore: asyncio.Semaphore,
    args: argparse.Namespace,
) -> dict[str, Any]:
    cluster_id = cluster["cluster_id"]
    started_at = datetime.now(timezone.utc).isoformat()
    async with semaphore:
        try:
            response = await client.responses.parse(
                model=args.model,
                instructions=INSTRUCTIONS,
                input=_prompt(cluster),
                tools=[{"type": "web_search"}],
                include=["web_search_call.action.sources"],
                text_format=VerificationReport,
                reasoning={"effort": args.reasoning_effort},
                max_tool_calls=args.max_tool_calls,
                max_output_tokens=args.max_output_tokens,
                store=False,
                metadata={"project": "pdac-evidence-verification", "cluster": cluster_id},
            )
            report = response.output_parsed
            if report is None:
                raise RuntimeError("Response completed without parsed verification output")
            if report.cluster_id != cluster_id:
                raise RuntimeError(
                    f"Response cluster_id {report.cluster_id!r} does not match {cluster_id!r}"
                )
            _write_json(output_dir / "reports" / f"{cluster_id}.json", report.model_dump(mode="json"))
            _write_json(
                output_dir / "responses" / f"{cluster_id}.json",
                response.model_dump(mode="json", warnings=False),
            )
            usage = response.usage.model_dump(mode="json") if response.usage else None
            return {
                "cluster_id": cluster_id,
                "status": "completed",
                "verdict": report.overall_verdict,
                "response_id": response.id,
                "usage": usage,
                "started_at": started_at,
                "completed_at": datetime.now(timezone.utc).isoformat(),
            }
        except Exception as exc:
            error = {
                "cluster_id": cluster_id,
                "status": "failed",
                "error_type": type(exc).__name__,
                "error": str(exc),
                "started_at": started_at,
                "completed_at": datetime.now(timezone.utc).isoformat(),
            }
            _write_json(output_dir / "errors" / f"{cluster_id}.json", error)
            return error


async def _run(args: argparse.Namespace) -> int:
    clusters = _load_clusters(args.index, args.cluster_id)
    plan = {
        "model": args.model,
        "reasoning_effort": args.reasoning_effort,
        "max_tool_calls": args.max_tool_calls,
        "max_output_tokens": args.max_output_tokens,
        "clusters": args.cluster_id,
    }
    if args.dry_run:
        print(json.dumps(plan, indent=2))
        return 0

    stamp = datetime.now(timezone.utc).strftime("verify-%Y%m%dT%H%M%SZ")
    output_dir = args.output_dir or REPO / "inventory" / "runs" / stamp
    output_dir.mkdir(parents=True, exist_ok=False)
    _write_json(output_dir / "plan.json", plan)
    client = AsyncOpenAI(api_key=_api_key(args.env_file))
    semaphore = asyncio.Semaphore(args.concurrency)
    results = await asyncio.gather(
        *[_verify_one(client, cluster, output_dir, semaphore, args) for cluster in clusters]
    )
    manifest = {
        "output_dir": str(output_dir),
        "plan": plan,
        "results": results,
        "completed": sum(result["status"] == "completed" for result in results),
        "failed": sum(result["status"] == "failed" for result in results),
    }
    _write_json(output_dir / "manifest.json", manifest)
    print(json.dumps(manifest, indent=2))
    return 1 if manifest["failed"] else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--index",
        type=Path,
        default=REPO / "inventory" / "rounds" / "round1" / "scout-index.json",
    )
    parser.add_argument("--cluster-id", action="append", required=True)
    parser.add_argument("--env-file", type=Path, default=REPO / ".env")
    parser.add_argument("--model", default=os.getenv("PDAC_INVENTORY_MODEL", "gpt-5.6-terra"))
    parser.add_argument(
        "--reasoning-effort",
        choices=["low", "medium", "high", "xhigh"],
        default="medium",
    )
    parser.add_argument("--concurrency", type=int, default=4)
    parser.add_argument("--max-tool-calls", type=int, default=16)
    parser.add_argument("--max-output-tokens", type=int, default=14000)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    try:
        return asyncio.run(_run(args))
    except (RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
