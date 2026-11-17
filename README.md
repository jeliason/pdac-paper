# pdac-paper

The canonical PDAC calibration corpus, population prior, and QSP staging
pipeline for the application paper. The active posterior fitter is
**bayes-vpop-paper**, using the **bayes-vpop** package; the QSP model lives in
[`qspio-pdac`](https://github.com/popellab/qspio-pdac).

This repository was split from `qspio-pdac` on 2026-08-19 with history
preserved.

## What is here

| Path | Contents |
|---|---|
| `corpus/` | Source-backed extraction records and the cohort registry |
| `parameters/` | Marginal priors, submodel posteriors, and between-patient width inputs |
| `elicitation/` | Composite prior, loading, and omega-role assembly |
| `campaign/` | Canonical prior/corpus preparation and QSP simulation stages |
| `reduce/` | QSP submission and simulation-output reduction |
| `scripts/` | Prior/model synchronization and observable generation |
| `inventory/` | Evidence discovery and verification history, separate from calibration |
| `paper/` | Manuscript, independent supplement, references, generated results, and figure code |

## Reproducible manuscript build

The manuscript does not maintain a second, hand-copied set of fit results.
`make paper-reproduce` rebuilds the model schematic, evidence figure and tables,
posterior figures and numerical record, exact-QSP treatment analysis, generated
LaTeX macros, and both manuscript PDFs in dependency order. The final macro
step verifies the released fit tag and SHA-256 hashes of the posterior summary,
output diagnostics, exact-treatment record, reduction basis, prior, and model
structure before formatting any reported value.

For a quick manuscript-only rebuild after editing prose, use `make paper-pdfs`.
It regenerates `paper/generated/results_macros.tex` from the existing validated
analysis records before compiling in isolated build directories, so it does not
race an IDE's background LaTeX process. `make check-paper-sync` is a non-writing
CI check that fails when the committed macro file differs from those records.

Figures 2--4 and 7 and Supplementary Figure S3 are generated from the canonical
evidence corpus or released posterior chains. Figure 5 is generated from the reduced exact QSP simulations.
Figure 6 and Supplementary Figure S2 rerun a versioned representative subset
with the full QSP simulator; the latter adds a versioned cyclophosphamide-only
counterfactual. Figure 1 is source-controlled TikZ, and Supplementary Figure S1 is rebuilt from
the D2 model schematic in `qspio-pdac`; these two describe structure rather than
fit results.

## Boundary with Bayes-VPop

This repository owns canonical evidence and prior preparation, QSP staging,
bundle export and application-paper figures. `bayes-vpop` owns generic inference,
population transforms and training-pool sampling. `bayes-vpop-paper` reproduces
the methods-paper analyses from a pinned PDAC bundle, without this checkout or
the legacy `vpop` framework at runtime.

Export a new bundle from the selected analysis artifacts:

```sh
python -m scripts.export_bayes_bundle \
  --analysis-root ../bayes-vpop-paper \
  --output artifacts/bayes_bundles/NEW_RELEASE
```

The exporter uses the canonical corpus loader to check all 93 calibration rows,
then copies the historical prior, emulators, reduction inputs, short/long fits and
PDAC reports unchanged. It records file hashes and canonical-source provenance.
It refuses to overwrite a bundle. Review the resulting `manifest.json` before
selecting it as `bayes-vpop-paper/config/pdac_bundle.json`.

The current local export is `artifacts/bayes_bundles/pdac-methods-2026-09-14`.
Bundles remain ignored release artifacts. Full methods-paper reproduction also
needs the separate synthetic benchmark/eligibility artifact release.

Raw prior/corpus rebuilding uses this repository’s local evidence and prior
loaders, `bayes-vpop` population transforms and sampler, and the QSP tooling.
Neither preparation nor reproduction requires the legacy `vpop` checkout. Cross-cohort patient sharing
in the canonical registry remains unmodeled in the released methods-paper fits;
exporting a bundle does not change that scientific limitation.

The application-paper posterior and exact-treatment builders accept
`--bayes-vpop-paper-root PATH`, and
`BAYES_VPOP_PAPER_ROOT` overrides discovery. They share the methods project's
posterior reconstruction code rather than maintaining a second implementation.

## Exact posterior treatment simulations

Posterior-dependent targets are fail-closed through
`paper/posterior_status.json`. The corrected four-ensemble posterior was
updated on 2026-09-14; `paper/POSTERIOR_REFIT_CHECKLIST.md` records the release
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

## Rebuild the Bayes methods-paper inputs

`scripts/prepare_bayes_inputs.py` rebuilds the prior, canonical calibration table,
and generated observables. `scripts/build_bayes_simulator.py` compiles the pinned
simulator; `scripts/bayes_simulations.py` stages Rockfish arrays. The complete
[Bayes rebuild workflow](../bayes-vpop-paper/PDAC_REBUILD.md) owns stage receipts
and the transfer to Delta. `export_bayes_bundle.py` remains the historical
snapshot exporter.

For standalone prior/corpus and simulation preparation, see
[`campaign/README.md`](campaign/README.md). The retired inference stages are
recoverable from Git history.

## Local machine settings

Copy `.env.example` to `.env`, edit it, then run `source .env` before submitting
batch scripts from this repository root. `SBATCH_ACCOUNT` and `SBATCH_PARTITION`
configure Slurm; `REPO` and `VENV` locate this checkout and its preparation
environment. Without overrides, batch jobs use the submission directory and its
`.venv`. `.env` and `.env.<site>` are ignored; examples contain no personal values.

SSH-based `reduce/submit.py` and `reduce/submit_bounds.py` use the existing
`qsp-hpc setup` configuration in `~/.config/qsp-hpc/credentials.yaml`, with optional
ignored `.qsp-hpc/credentials.yaml` project overrides. Those remote submissions
use that tool's scheduler settings rather than local `SBATCH_*` variables.
Keep SSH configuration there instead of duplicating it in `.env`.

Dependency URLs use HTTPS. Private repositories still require access through
your normal Git authentication; no credentials belong in requirements files.

## Selected artifact release

`paper/artifacts.json` pins the small application supplement: reduced exact-treatment
outputs, patient pairing and application reports. Shared Bayes posteriors and
emulators are staged with `python scripts/stage_bayes_inputs.py` after installing
the matching Bayes bundle. See [the artifact guide](../bayes-vpop-paper/ARTIFACTS.md).
No full simulation trajectories or duplicate posterior release are added to Git.
