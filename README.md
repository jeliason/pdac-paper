# pdac-paper

The canonical PDAC calibration corpus, population prior, and QSP staging
pipeline for the application paper. The active posterior fitter is
[`vpop2`](../vpop2); the QSP model lives in
[`qspio-pdac`](https://github.com/popellab/qspio-pdac).

This repository was split from `qspio-pdac` on 2026-08-19 with history
preserved.

## What is here

| Path | Contents |
|---|---|
| `corpus/` | Source-backed extraction records and the cohort registry |
| `parameters/` | Marginal priors, submodel posteriors, and between-patient width inputs |
| `elicitation/` | Composite prior, loading, and omega-role assembly |
| `campaign/` | The content-fingerprinted preparation and legacy end-to-end ladder |
| `reduce/` | QSP submission and simulation-output reduction |
| `scripts/` | Prior/model synchronization and observable generation |
| `paper/` | Manuscript, independent supplement, references, generated results, and figure code |

## Reproducible manuscript build

The manuscript does not maintain a second, hand-copied set of fit results.
`make paper-reproduce` rebuilds the model schematic, evidence figure and tables,
posterior figures and numerical record, exact-QSP treatment analysis, generated
LaTeX macros, and both manuscript PDFs in dependency order. The final macro
step verifies the released fit tag and SHA-256 hashes of the posterior summary,
output diagnostics, exact-treatment record, fitted emulator, reduction basis,
prior, and model structure before formatting any reported value. Held-out
emulator scores and their Rockfish-log provenance are retained in
`paper/emulator_accuracy.json`.

For a quick manuscript-only rebuild after editing prose, use `make paper-pdfs`.
It regenerates `paper/generated/results_macros.tex` from the existing validated
analysis records before compiling in isolated build directories, so it does not
race an IDE's background LaTeX process. `make check-paper-sync` is a non-writing
CI check that fails when the committed macro file differs from those records.

Figures 3--6 and 8 are generated from the canonical evidence corpus or released
posterior chains. Figure 7 is generated from the reduced exact QSP simulations.
Figure 1 is source-controlled TikZ, and Figure 2 is rebuilt from the D2 model
schematic in `qspio-pdac`; these two describe structure rather than fit results.

## The `vpop2` boundary

`vpop2/tools/make_pool.py` imports `campaign.config.load_config` and
`campaign.stages.prior.build` from this checkout. The prior builder consumes the
canonical `campaign/campaign.yaml`, `parameters/`, and `elicitation/` inputs.
The simulator staging and reductions here supply the QSP data used to train the
new emulator.

**Planned `vpop2` cleanup:** load the whole-model corpus through this
repository's canonical corpus loader, just as the prior is loaded here, instead
of maintaining `vpop2/data/calibration_targets.csv` as a separate hardcoded
table. Until that refactor is complete, the table is a temporary compatibility
artifact and must be regenerated and parity-checked before a production fit,
including target identifiers, statistic and cohort counts, observable mappings,
and counted patient-sharing blocks.

From sibling checkouts, the current pool build is:

```bash
cd ../vpop2
python -m tools.make_pool
```

The reusable campaign stages remain available for validating or rebuilding the
inputs:

```bash
PYTHONPATH=.:../vpop/src python -m campaign.run emit --replan
PYTHONPATH=.:../vpop/src python -m campaign.run corpus
```

Each stage fingerprints the files and configuration it reads. Generated pools,
simulations, emulators, and fits are intentionally ignored by Git; active
`vpop2` outputs belong under `../vpop2/artifacts/` and `../vpop2/data/`.

## Exact posterior treatment simulations

Posterior-dependent targets are fail-closed through
`paper/posterior_status.json`. The corrected four-ensemble posterior was
released on 2026-09-07; `paper/POSTERIOR_REFIT_CHECKLIST.md` records the release
and exact-analysis checks.

The manuscript treatment analysis can be recalculated with the mechanistic QSP
simulator rather than the emulator. `make exact-treatment-pool` reconstructs the
same 100 posterior populations and 500 eligibility-weighted patients per
population. It writes natural-unit simulator inputs under
`artifacts/exact_treatment_pool/`. Duplicate selections within a population are
simulated once; `patient_index.csv` preserves the complete 50,000-row paired
population for analysis. A deterministic within-population ordering makes the
first 125, 250, and 500 patients nested Monte Carlo convergence subsets.

Submit the resulting pool with `reduce/submit.py` from the `qspio-pdac` checkout
using the baseline, clinical-progression, GVAX, and GVAX-plus-nivolumab arms.
After the fused simulations finish, run `reduce.reduce_exact_treatment` on a
compute node. The reducer evaluates diagnosis and day-21 endpoints using the
same generated model aggregates as the calibration corpus and retains the
sample index needed to restore posterior-population and patient pairing. Its
summary records the input-pool hash, fit provenance, campaign tag, row counts,
solver failures, endpoint completeness, and reduced-output hashes. For a smoke
campaign submitted with `--n N`, pass `--expected N` to the reducer.

Copy the compact reduced files to `artifacts/exact_treatment_reduced/` and run
`make paper-exact-treatment`. This regenerates the exact treatment figure,
endpoint inventory, threshold-sensitivity and nested-convergence tables, and
`paper/exact_treatment_numbers.json`; it also removes stale emulator treatment
fields from `paper/numbers.json`. The completed production campaign and Slurm
job identifiers are recorded in `paper/exact_treatment_campaign.json`.

## Submodel-prior fitting

The source-backed submodel targets live in `corpus/submodel_targets/`, and the
fitted aggregate is `parameters/submodel_priors.yaml`. Install the optional,
pinned fitting environment and rebuild all components with:

```bash
uv pip install --python .venv/bin/python -r requirements-submodel.txt
.venv/bin/python scripts/regen_submodel_priors.py --rebuild-all
```

The fit cache is written under `corpus/submodel_targets/.compare_cache/` and is
ignored by Git. A warm cache can be re-aggregated by omitting arguments, or a
subset can be refit with `--invalidate PARAM [PARAM ...]`. Add
`--population-pass` only when regenerating the optional population-scale block.

## Model synchronization

The sync checks compare this repository's inputs with the sibling model
checkout:

```bash
git clone git@github.com:popellab/qspio-pdac.git ../qspio-pdac
make check-priors-sync
make check-cpp-sync
make check-observables-sync
```

`MODEL_ROOT` defaults to `../qspio-pdac`; both the Makefile and Python tooling
use the same setting. Run `make help` for the remaining maintenance commands.
