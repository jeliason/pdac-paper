# PDAC evidence inventory

This directory defines a reproducible, API-driven search for datasets that can
constrain the PDAC QSP model. It is deliberately separate from `corpus/`:
records produced here are **candidates**, not calibration targets.

## Scope

The round reports preserve candidate discovery and source-verification history.
They are not inputs to the released fit or manuscript build. Retain them as
research provenance; admission to `corpus/` requires a separate extraction and
review. The runnable discovery tools remain separate from canonical preparation.

## Design

The first pass fans out overlapping scout assignments along two axes:

- evidence domain (clinical outcomes, biomarkers, microenvironment, omics,
  imaging/natural history, and pharmacology), and
- discovery lens (publication-first versus repository/registry-first).

Overlap is intentional. Independent discovery paths improve recall and make it
possible to measure whether a candidate was found repeatedly. Scout output is
always labelled unverified. A later verification pass must confirm accessions,
cohort definitions, endpoint semantics, and source support before a record can
be promoted into a curated registry or a Maple calibration target.

## Setup

Use a project-scoped OpenAI API key. Do not put the key in this repository.

```bash
export OPENAI_API_KEY='...'
.venv/bin/pip install -r inventory/requirements.txt
```

`.env` is ignored, and the runner intentionally does not load one implicitly:
secret loading stays under the caller's control. A key already stored in another
checkout can be selected explicitly without sourcing it into the shell:

```bash
.venv/bin/python scripts/run_data_inventory.py \
  --env-file ../pdac-build/.env \
  --limit 4
```

The runner reads only `OPENAI_API_KEY`, does not print or copy its value, and
passes it directly to the SDK client.

## Run

Inspect the planned fan-out without making API calls:

```bash
.venv/bin/python scripts/run_data_inventory.py --dry-run
```

Run a four-assignment pilot:

```bash
.venv/bin/python scripts/run_data_inventory.py --limit 4
```

Run selected assignments or the full discovery wave:

```bash
.venv/bin/python scripts/run_data_inventory.py \
  --assignment clinical_registry \
  --assignment clinical_literature

.venv/bin/python scripts/run_data_inventory.py
```

Defaults can be overridden with `--model`, `--reasoning-effort`,
`--concurrency`, `--max-tool-calls`, and `--output-dir`. Generated runs live
under `inventory/runs/`, which is intentionally ignored by Git. Each run keeps:

- the exact assignment configuration,
- one structured scout report per assignment,
- the complete API response (including web-search source metadata), and
- a manifest containing response IDs, token usage, failures, and timestamps.

The default scout model is `gpt-5.6-terra`; it is configurable so a run never
depends on a hard-coded account entitlement.
