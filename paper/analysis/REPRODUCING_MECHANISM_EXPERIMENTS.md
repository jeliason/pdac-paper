# Reproducing the mechanism experiments

The experiments run the full QSP simulator from paired diagnosis states.
Patient selection, treatment scenarios and intervention definitions are
versioned separately from generated trajectories and result tables. Run the
following commands from the repository root.

## Software and inputs

Use Python 3.12 and `paper/analysis/requirements-mechanisms.txt`. This focused
requirements file pins Python packages and the QSP tooling revisions:

| Repository | Revision |
| --- | --- |
| `qspio-pdac` | `f09759068c4843e4383e72d863f8e4c29c291653` |
| `qsp-codegen` | `d4b1e99b4b67e2c68b7ea593be21946f0b36c690` |
| `qsp-hpc-tools` | `029bbf7352ec5dadd688ebd87fe3ea96fa4c68ab` |

The model checkout defaults to the sibling `../qspio-pdac`. `MODEL_ROOT`
overrides this location. Compile its committed C++ sources using the Makefiles
CMake generator, which supplies the compile/link instructions used by the
isolated diagnostic builders:

```bash
python -m pip install -r paper/analysis/requirements-mechanisms.txt
export MODEL_ROOT=../qspio-pdac
cmake -S "$MODEL_ROOT/cpp/sim" -B "$MODEL_ROOT/cpp/sim/build" \
  -G 'Unix Makefiles' -DPython3_EXECUTABLE="$(command -v python)"
cmake --build "$MODEL_ROOT/cpp/sim/build" --target qsp_sim -j4
```

The `qsp_sim_core` package supplied by `qsp-codegen` requires its documented
C++/SUNDIALS/yaml-cpp dependencies. No model regeneration or refitting is
needed to run the frozen experiments.

Required application inputs:

- `artifacts/exact_treatment_pool/theta.csv`
- `artifacts/exact_treatment_pool/patient_index.csv`
- `artifacts/exact_treatment_pool/pool_meta.json`
- `artifacts/exact_treatment_reduced/summary.json` and its four Parquet files

These inputs are stored outside Git. `paper/artifacts.json` pins the compact
application artifacts. The root README describes how `make exact-treatment-pool`
reconstructs `theta.csv` from the matching posterior release. The frozen
selection additionally records the required pool and model-resource hashes.
Running a frozen selection requires the parameter pool and model resources.
Creating a new selection also requires the reduced files, patient mapping and
`paper/analysis/treatment_followup_summary.json` from the matching analysis
outputs, which supplies the released input hashes.

The runner checks the released executable hash by default. On another
platform, pass `--allow-rebuilt-binary` to permit a platform-specific build
while still enforcing the scientific input hashes. The new binary hash and
its original-versus-diagnostic numerical comparisons are recorded. Use fresh
work and result directories for a different binary.

## Frozen designs

Protocols are under `confirmation/protocols/` and patient selections under
`confirmation/selections/`, relative to this directory.

| Design | Protocol | Selection |
| --- | --- | --- |
| Selected mechanisms, 8 posterior draws × 20 patients | `protocol_posterior_v2.json` | `selection_posterior_v2.json` |
| Collagen/CXCL12 comparison, same patients | `protocol_stromal_v3.json` | `selection_stromal_v3.json` |
| Nivolumab comparison, nested 20/40/60 patients per draw | `protocol_nivolumab_v4.json` | `selection_nivolumab_v4.json` |

The initial population selection samples two released posterior draws from
each of four fitting runs. Patients are sampled uniformly from eligible unique
parameter vectors, retaining original assignment multiplicities for weighted
sensitivity. The stromal extension preserves the selection. The nivolumab
extension retains the original 20 patients and appends fixed-seed random
patients without replacement. Outcomes do not determine these selections.

Validate the default design without simulating:

```bash
make paper-confirmation-preflight
```

Run a one-patient smoke check into ignored working directories:

```bash
python -m paper.analysis.confirmation.reproduce_mechanisms \
  --selection paper/analysis/confirmation/selections/selection_posterior_v2.json \
  --output-dir work/mechanism_smoke/results \
  --work-dir work/mechanism_smoke/raw --limit-patients 1 --workers 1
```

Run the complete default design with configurable storage and interpreter:

```bash
make paper-confirmation PY=/path/to/python MODEL_ROOT=/path/to/qspio-pdac \
  CONFIRMATION_WORK=/scratch/pdac-mechanisms/raw \
  CONFIRMATION_OUTPUT=/scratch/pdac-mechanisms/results \
  CONFIRMATION_WORKERS=4
```

For another frozen design, invoke the runner directly with its selection and
separate result directory:

```bash
python -m paper.analysis.confirmation.reproduce_mechanisms \
  --selection paper/analysis/confirmation/selections/selection_stromal_v3.json \
  --output-dir work/stromal/results --work-dir /scratch/pdac-mechanisms/raw \
  --workers 4
```

The stromal design compares unchanged production, collagen production at 50%,
CXCL12 production at 10% from both modeled sources, and both reductions. Each
setting includes Cy alone and Cy+GVAX at days 21 and 90. The combination is
compared with each single perturbation, and added GVAX is evaluated within
settings. The nivolumab design compares GVAX with GVAX-plus-nivolumab at the
same timepoints.

To create a new design, copy and edit a protocol, then freeze a new selection
with `confirmation.select_confirmation`. The corresponding
`extend_confirmation_selection` and `expand_confirmation_patients` entry points
preserve existing selections when adding experiments or patients. Each offers
`--help`. Use new filenames and freeze selections before examining outcomes.

## Outputs and resume

The runner writes these files to the chosen result directory:

| File | Contents |
| --- | --- |
| `design.json` | Selection identity, patient list, branches and input/scenario hashes |
| `manifest.json` | Analysis hashes, package versions and checkout revisions |
| `diagnostic_build.json` | Diagnostic source, compiler/link and library hashes |
| `endpoints.csv` | Successful branches, including partial patients and budget checks |
| `failures.json` | Failed branches and patients |
| `paired_effects.csv` | Within-patient contrasts for complete designs |
| `population_summary.csv` | Separate summaries for each posterior draw |
| `*_diagnostic_complete.csv` | Sensitivity retaining complete diagnostic runs despite original-executable failures |
| `numerical_controls.csv` | Original-executable and replay-self comparisons |
| `status.json` | Completion counts and numerical-control status |

XMLs, diagnosis snapshots, replay references, logs, compressed trajectories
and branch records go to the work directory. Repeating the same command
resumes matching branches. Simulation identity includes the executable,
XML, original snapshot, scenario, drug metadata, reference and export cadence.
Archive hashes are verified before reuse. Changed analysis code reanalyzes
matching trajectories. The work directory is locked against concurrent writers,
and an output directory cannot be reused for a different design.

Original-executable or diagnostic failures remain recorded without patient
replacement. Incomplete designs or failed controls produce a nonzero exit
status. Inspect these records before interpreting the results.

## Numerical checks and interpretation

Every branch must share the patient's exact initial species vector. Diagnosis
snapshot headers remain bound to the original XML. Changed-parameter branches
verify that original binding explicitly. Diagnostic environment variables are
cleared before each simulation. The isolated diagnostic runner caps steps at
one hour and exports every step for flux integration. Replay factors use the
matched reference trajectory and absolute solver clock.

Cancer-death and capacity calculations are checked against exported rules.
Diagnostic cancer, collagen, CXCL12, CAF, macrophage and CD8 lineage budgets
must close within 0.5% of their state/gross-turnover scale. Endpoint controls
require agreement within 0.1%, using scale floors of one cell for cell counts
and `1e-12` for volume, collagen mass, fractions and ratios.

Percent changes are calculated within patient before aggregation. Cancer
percent changes are undefined for comparison burdens below one cell. Absolute
cell differences and sub-cell flags retain those patients. Each population
has its own median, central 80% patient range, direction fractions and explicit
number of defined percentages. Assignment-weighted sensitivity retains the
original patient multiplicities. Patient ranges describe heterogeneity within
a population. Posterior intervals require aggregation across posterior draws.

Exact-horizon runs stop at the stated day. Older released treatment tables
use the saved row nearest day 21, which can differ from an exact-day result,
especially for the original nivolumab scenario ending at day 30.

## Reporting and experiment entry points

Generate a report and figure from a completed confirmation run:

```bash
python -m paper.analysis.confirmation.summarize_mechanism_confirmation \
  --results work/stromal/results
```

An incomplete run requires explicit `--allow-incomplete`. The report retains
quality flags and creates separate validated-patient summaries.

For the nivolumab convergence and trajectory analysis, use
`experiments.nivolumab.nivolumab_population_followup` followed by
`experiments.nivolumab.report_nivolumab_population_followup`. The former takes
the frozen selection, result/work directories and the initial screen's quality
record. It records time-averaged states, native-flux integrals, paired contrasts,
nested-sample summaries and source/input hashes. Flux differences are descriptive
accounting of coupled trajectories, rather than isolated causal contributions.

The individual experiment entry points are:

| Study | Module under `paper.analysis.` | Make target |
| --- | --- | --- |
| Treatment timing | `experiments.treatment.treatment_followup` | `paper-treatment-followup` |
| Collagen reduction | `experiments.stroma.collagen_vaccine_interaction` | `paper-collagen-vaccine` |
| Collagen/CXCL12 and entry balance | `experiments.stroma.stromal_barrier_comparison`, `experiments.stroma.stromal_entry_balance` | `paper-stromal-barriers` |
| Collagen growth restraint | `experiments.stroma.collagen_growth_diagnostic` | `paper-collagen-growth-diagnostic` |
| CAF state and abundance | `experiments.stroma.caf_state_experiment` | `paper-caf-state` |
| CAF growth support | `experiments.stroma.caf_growth_diagnostic` | `paper-caf-growth-diagnostic` |
| Macrophage recruitment/polarization | `experiments.macrophages.macrophage_experiment` | `paper-macrophage` |
| Progenitor-space feedback | `experiments.nivolumab.pex_space_diagnostic` | `paper-pex-space` |
| Cell and cancer balances | `experiments.nivolumab.nivolumab_cell_balance` | `paper-nivolumab-cell-balance` |
| Progenitor capacity | `experiments.nivolumab.progenitor_supply_experiment` | `paper-progenitor-supply` |
| Independent progenitor sources | `experiments.nivolumab.progenitor_source_experiment` | `paper-progenitor-sources` |

These individual targets reproduce their frozen exploratory designs and run
upstream dependencies. The configurable confirmation runner supports the
selected cross-population designs above. Manuscript regeneration is handled
separately by `make paper-reproduce`.

## Final six-question posterior experiments

The final design is `confirmation/protocols/protocol_final_six_v1.json`.
It runs all six questions in 100 released posterior draws (25 per fitting run),
starting with 60 shared, unique patients per draw and nested 20/40/60 summaries.
Patient selection uses diagnosis eligibility only, without treatment outcome
screening. The small top-up uses independently generated patient residuals in
the same reconstructed posterior population. Main-paper comparisons later expand
to 125 and 250 patients per draw before final quantities are accepted.

Freeze patient inputs on a machine with the original Bayes-VPop reconstruction
checkout and released artifacts available:

```sh
python -m paper.analysis.confirmation.prepare_final_patients freeze \
  --inputs work/final-six/inputs
```

Copy this input directory and the source checkout to the HPC workspace. The
workspace must contain sibling `pdac-paper`, `qspio-pdac`, `qsp-codegen` and
`qsp-hpc-tools` checkouts and a `.venv` with the documented CPP runtime. The
production Linux simulator must already be built and smoke-tested. Preview
scripts by omitting `--submit`:

```sh
python -m paper.analysis.confirmation.submit_final_six \
  --workspace /path/to/workspace \
  --inputs /path/to/workspace/pdac-paper/work/final-six/inputs \
  --account YOUR_ACCOUNT --partition YOUR_PARTITION --qos YOUR_QOS \
  --boost-lib /path/to/boost/lib --tag final-six-v1 --submit
```

The submission writes private Slurm scripts and a job receipt under
`WORKSPACE/runs/TAG/slurm/`. A diagnostic build and tests run first. A preparation
array evolves the shared diagnosis states. A one-patient smoke run exercises
all six questions and their numerical controls. Six parallel question arrays
are released only after that smoke run succeeds and their corresponding
population's preparation completes. Each array has 100 tasks, with four tasks
per question running at once by default. Each task uses four worker threads.

Every question can also run directly with `python -m
paper.analysis.confirmation.final_experiments --help`. Repeating its original
command resumes verified completed branches. Branch file locks allow the six
questions to share original/control and overlapping intervention simulations.
All branches restart from the same complete diagnosis state for that patient.
All replay times use the original absolute diagnosis clock.

Each task writes endpoints, paired contrasts, numerical controls, nested
population summaries, failures and a status file. The conservative primary
summary excludes an entire question's patient when a branch fails or its
numerical control exceeds tolerance. All completed contrasts remain available
separately. Cancer percentages are undefined below one comparison cancer cell.
Absolute differences and sub-cell flags remain available.

The isolated runner leaves production sources unchanged. Its direct PD-1 test
changes only the PD-1 multiplier in cancer killing. It exports a gate-free
killing rule so analysis can reconstruct the actual replayed killing rate even
when the natural gate approaches zero. Capacity replays and progenitor sources
likewise receive their corresponding export/flux corrections before budgets
are checked. Progenitor source variants are structural sensitivity tests.

Dense trajectories are integrated and checked before compaction. Successful
branches retain six-hour derived series, exact landmarks, integrated accounting,
source/input identities, native sidecars, logs and trajectory hashes. Original
branches retain dense replay references. Full successful native trajectories
are then removed and can be regenerated from pinned inputs. Failed analyses
retain dense output for numerical review. These generated files are not Git
content. Do not treat the compact six-hour series as the original quadrature
grid. Numerical convergence review at 3600/1800/900-second maximum steps remains
required before scientific claims are finalized.


## Local postprocessing of completed mechanism experiments

These modules run locally and do not modify production or running Slurm sources:

```sh
python -m paper.analysis.experiments.response_patterns.compare_intervention_responses   --output-dir work/response-patterns/pilot-eight-v2
python -m paper.analysis.experiments.pathway_audits.audit_delivery_and_feedback   --output-dir work/pathway-audits/eight-populations-v1
```

They require the validated posterior_v2 and stromal_v3 confirmation tables and
released parameter/baseline inputs. The pathway audit also requires the matching
model source checkout. Generated manifests record input/source hashes. These
first passes use the completed eight-population cohorts. Repeat the selected
comparisons on the broader final results before manuscript claims.

The response analysis keeps within-population patient relationships separate
from between-population variation and checks absolute effects and shared-control
sensitivity. The pathway audit verifies entry-flux factorization, derives a
conditional circulation/peripheral supply balance, audits native feedback
expressions and quantifies cumulative tumor-antigen input. Conditional steady
states and endpoint danger-gate lower bounds are labeled separately from measured
trajectories. The audit does not estimate downstream loop gain from antigen input.

## Reviewing the completed 100-population run

The original run is immutable during review. Create a separate output directory
and freeze every flagged patient plus one fixed-seed passing patient per fitting
run before the step-size tests:

```sh
python -m paper.analysis.confirmation.review_final_six \
  --run-root /path/to/completed-run --output-dir /path/to/review
python -m paper.analysis.confirmation.run_final_convergence \
  --plan /path/to/review/numerical_review_plan.json --task-index 0 \
  --theta /path/to/frozen-inputs/theta.csv \
  --work-dir /path/to/convergence-work --output-dir /path/to/convergence-results
```

Run one independent Slurm task for each frozen task index. The runner compares
3600/1800/900-second maximum steps on identical original diagnosis snapshots.
Missing diagnosis snapshots receive separate source-off dense diagnosis attempts
and state/clock checks. Production failures remain in the provenance. Recovery
does not automatically restore a patient to the original primary analysis.

```sh
python -m paper.analysis.confirmation.summarize_final_convergence \
  --plan /path/to/review/numerical_review_plan.json \
  --results /path/to/convergence-results --output-dir /path/to/convergence-summary
python -m paper.analysis.confirmation.final_numerical_sensitivity \
  --run-root /path/to/completed-run --output-dir /path/to/review
python -m paper.analysis.confirmation.propagate_final_review \
  --plan /path/to/review/numerical_review_plan.json \
  --review-results /path/to/convergence-results \
  --run-root /path/to/completed-run --output-dir /path/to/stricter-sensitivity
python -m paper.analysis.confirmation.analyze_final_summaries \
  --population-summaries /path/to/completed-run/summary/population_summaries.csv \
  --output-dir /path/to/interpretation
python -m paper.analysis.confirmation.profile_final_treatment_mechanisms \
  --run-root /path/to/completed-run --output-dir /path/to/review
```

The all-completed-pair sensitivity retains numerical flags and partial designs.
The propagated-review sensitivity removes any further unstable patient branch
from every question sharing that branch. Neither overwrites the frozen primary.
Patient-count stability records 20/40/60 changes, sign reversals, effect magnitude
and population ordering. Original treatments, mechanism tests and unfitted
progenitor-supply variants are distinguished in the convergence-control report.

The standalone overview figure can be regenerated from the interpretation output:

```sh
python -m paper.analysis.confirmation.plot_final_review \
  --interpretation-dir /path/to/interpretation \
  --population-summaries /path/to/completed-run/summary/population_summaries.csv
```

Generated tables, review documents and figures stay outside Git. They are working
analysis outputs, and do not replace manuscript quantities before the selected
125/250-patient expansions and final reconciliation.


## Nested 250-patient final expansion

`confirmation/protocols/protocol_final_six_250_v2.json` retains the six-question
cases and both progenitor-renewal and external-supply sensitivities. Keep the
original 60 slots and order, append 190 new independently generated patients,
and define 125 as the original 60 plus the first 65 additions before treatment
outcomes are evaluated. Numerical failures retain slots and reviewed exclusions.

`prepare_final_expansion.py freeze` freezes the same full posterior populations
from released parameter vectors and known latent residuals, checks held-out
vectors and canonical posterior reconstruction, and records input identities.
The private inputs include the unmodified canonical NumPy reconstruction source
and the five matching eligibility artifacts. They are not public source content.
`prepare` generates new candidates, screens exact diagnosis eligibility and
persists every decision so resumption preserves the same selected slots.

`run_final_expansion.py` reuses verified original endpoint rows and their reviewed
exclusions. It checks the original scientific source identity and simulates only
new patients using the unchanged scientific runner. It reports nested
20/40/60/125/250 summaries. The newly generated patients use a separate shared
cache with the same verified compaction policy.

`submit_final_expansion.py` writes and submits the catalog, whole preparation
array, fresh-patient startup test, six parallel treatment arrays and automatic
aggregation. Whole-array dependencies avoid the aftercorr issue observed in the
initial run. The generation and treatment records, frozen patient inputs,
canonical-source copies and generated outputs remain outside Git.

### Reduced storage for the 250-patient confirmation

`paper.analysis.storage.run_patient` is the storage adapter used by
`run_final_expansion`. The fitted model, parameter changes, native solver,
dense numerical integration and numerical checks use the frozen
`confirmation/final_experiments.py` implementation. The adapter retains 34
plotting fields daily, with six-hour samples on days 5–9 and exact endpoint
landmarks. Numerical endpoint and integral records are computed before thinning.
Patient orders 0 and 60 retain the full plotting series as fixed examples.
Failed native output remains available for numerical review.

Between calls, each patient's JSON records, native sidecars, parameter XML,
logs and dense replay references are losslessly packed in
`.retained-metadata.tar.gz`. The archive contains SHA-256 hashes for every
member. `storage.retention.patient_cache(folder)` restores these files under an
exclusive patient lock and repacks them on exit. Use this context when inspecting
individual numerical records or replay inputs. Plot NPZ files remain directly
readable. This also serializes concurrent questions that share a patient cache.

Existing full plotting caches can be migrated with:

```sh
python -m paper.analysis.storage.retention \
  --run-root /path/to/completed/run --population 0 \
  --report /path/to/reports/retention-pop0.jsonl
```

Only run migration when the older workers that do not use the patient lock have
finished. Original numerical JSON records are never rewritten. A separate
`.retention.json` receipt binds each reduced plot to the original plot hash and
the unchanged numerical record. The adapter understands both original and
reduced caches. The frozen original runner expects full plotting caches, so use
the storage adapter to resume migrated caches. Additional unretained plotting
fields can be regenerated from pinned inputs and executables. Generated caches,
archives and migration receipts are outputs and must stay outside Git.

On shared Weka storage, the adapter uses an atomic directory lock
(`.retention-owner`) rather than advisory file locking. The owner records its
Slurm job, host and process. An abandoned lock is reclaimed only after the
scheduler confirms that its owning job has ended. A two-node check exercised
mutual exclusion and simultaneous resumption of two questions for the same
patient. Incomplete cache records are preserved under `RECOVERED_*.json` before
their branches are regenerated from unchanged inputs. Recovery events are
recorded separately from scientific numerical failures. Corrupt archives are
preserved for audit, with missing branches regenerated. Storage execution
upgrades retain the previous execution manifests and do not retag the frozen
scientific source identity.

### Final expansion audit and numerical review

Use `confirmation.review_final_six` on a completed expansion to inventory every
failure and control discrepancy and freeze the finer-step review selection.
Coverage uses each task's selected slot count, so it supports both the original
60-slot run and the 250-slot expansion. `confirmation.audit_final_expansion`
checks the frozen catalog, unchanged original rows, exact horizons, pairing,
percentage definitions, exclusions and both patient-level and posterior
summaries. Its absolute-difference check allows CSV round-trip error scaled to
the underlying cancer counts, which matters when subtracting large values.

`confirmation.analyze_final_summaries --target-patients 250` reports the final
contrasts and all nested comparisons, including the prespecified 125-versus-250
comparison. Omitting the option retains the original 60-patient report.

For each task in the frozen numerical review plan, run:

```sh
python -m paper.analysis.confirmation.run_final_convergence \
  --plan /path/to/numerical_review_plan.json --task-index INDEX \
  --theta /path/to/run/patients/POPULATION/theta.csv \
  --work-dir /path/to/review-cache --output-dir /path/to/review-results \
  --reduced-storage
```

The review repeats the selected branches at 3600-, 1800- and 900-second caps.
Missing diagnosis states receive separate source-off diagnosis checks. Recovered
states remain a sensitivity and do not replace original slots. Reduced review
storage retains exact numerical JSON records and replay references, with an
explicit receipt for regenerable plotting output. Main-run plotting retention
is unaffected. Transient file errors are retried and logged as execution events.
Persistent file errors stop the task instead of becoming scientific exclusions.

Collect the review with `confirmation.summarize_final_convergence`, then run
`confirmation.propagate_final_review` to quantify a conservative sensitivity
excluding patients from other questions that share a flagged branch. This
keeps original primary results intact. The summary also reports paired cancer
effect changes across solver steps for the four passing controls, allowing
numerical variation to be compared with small biological effects. Finally,
`confirmation.plot_final_review --target-patients 250` creates an overview from
the matching final summaries.

### Manuscript quantities from the final confirmation

`paper/figures/build_final_biology_macros.py` reads the audited final review's
`interpretation/patient_count_population_changes.csv` and
`consistency/consistency_status.json`. It uses the explicit 125-to-250 records'
250-slot values and requires exactly one finite median for each of the 100
posterior populations. It generates `paper/generated/final_biology_macros.tex`
and `paper/tables/final_treatment_cancer_control.tex` from the same data, with
source hashes. Manuscript prose uses these macros and cross-references the
generated table. `make paper-macros` and `make check-paper-sync` include both
outputs. Set `FINAL_REVIEW_DIR` to the downloaded final review directory.

The nivolumab section also uses `mechanisms/population_treatment_mechanisms.csv`
and `posterior_summary.csv` from that review directory. The generator checks
that the activity profiles and original/held-factor cancer comparisons cover
the same 100 populations and agree on their reference cancer effects. It adds
nivolumab mechanism macros and `paper/tables/final_nivolumab_mechanisms.tex`.
Time-averaged activity covers diagnosis through day 90, while exhausted-cell
counts and cancer comparisons use day-90 endpoints. These quantities use the
common passing mechanism cohort, which can differ from the treatment-only
cohort. Both generation and synchronization checks include this table.

Historical GVAX proliferation results retain their original source hashes.
After source reorganization, use an archive containing the exact recorded files
when generating those legacy macros:

```sh
make paper-pdfs FINAL_REVIEW_DIR=/path/to/final-review \
  RECORDED_SOURCE_ROOT=/path/to/recorded-source-root
make check-paper-sync FINAL_REVIEW_DIR=/path/to/final-review \
  RECORDED_SOURCE_ROOT=/path/to/recorded-source-root
```

The recorded-source root must contain the original
`paper/analysis/gvax_proliferation_sensitivity.py` and
`paper/analysis/run_pex_counterfactuals.py`. Their contents must match the
historical experiment manifest exactly. This option validates the actual
historical source instead of retagging results to a relocated or edited file.
Without this option, validation remains against the current source. No numeric
results are changed by selecting the verified historical source.


The same final-biology generator produces the collagen/CXCL12 macros and
`paper/tables/final_stroma.tex` from day-90, target-250 records in
`posterior_summary.csv`. It requires 100 fitted populations and finite ordered
intervals, and cross-checks cancer summaries against the per-population records
in `interpretation/patient_count_population_changes.csv`. The common-cohort
question-2 comparisons supply collagen, growth-restraint and added-GVAX effects.
Question 3 supplies the CXCL12 factorial contrasts. The combination's incremental
effect is taken directly from its paired comparison with collagen reduction,
not from subtraction of separately summarized effects. Source hashes are
included in both generated outputs, which are covered by `check-paper-sync`.


The CAF section and `paper/tables/final_caf.tex` use question-4, day-90,
250-slot records from those same final summaries. The generator validates
coverage and finite intervals, checks cancer effects against all 100
per-population medians, and records source hashes. It reports the two state
shifts, the direct growth-support test and the separate activated-CAF death
intervention. The main text uses only the state-shift cancer effects and the
held-support contrast. Free-shift CAF growth support is a component of modeled
cancer-growth capacity, not total capacity or cancer proliferation rate.


The macrophage section and `paper/tables/final_macrophages.tex` use question-5,
day-90, 250-slot summaries. The generator validates coverage of 100 fitted
populations, finite ordered intervals and agreement of cancer summaries with
the per-population records. It generates the two Cy+GVAX cancer-effect macros
and a supporting table of cancer, M1, M2 and collagen changes, including cancer
effects under Cy alone. The comparisons change recruitment or the M2-to-M1
transition coefficient; they are not isolated direct-killing pathway tests.
All generated outputs carry source hashes and are checked by `check-paper-sync`.


### Vaccination within each mechanism setting

`build_final_biology_macros.py` also generates
`paper/tables/final_vaccine_effects.tex` and the corresponding manuscript
macros from the final 250-slot `posterior_summary.csv`, cross-checked against
all 100 per-population cancer medians. The table places intervention effects
under Cy and Cy+GVAX beside the added-GVAX effect within each mechanism setting.
These are existing paired treatment effects, not differences of their medians.

For a separate patient-level change-in-effects analysis, run:

```sh
python -m paper.analysis.confirmation.summarize_vaccine_interactions \
  --run-root /path/to/final-six-250-v1 \
  --output-dir /path/to/new-vaccine-interaction-summary \
  --target-patients 250
```

This reads the frozen primary `paired_effects.csv` files, checks identical
patient identities across treatment comparisons, and subtracts vaccine effects
within patients before taking population medians. It writes per-population and
posterior summaries and hashes all source files. Six immune/volume/cancer
percentage readouts are retained, alongside absolute cancer-cell difference-
in-differences. Day-90 cancer percentage-effect change is the primary summary;
the other outcomes and day 21 are descriptive. Relative and additive scales
can disagree, so do not interpret a negative percentage-point change as a
scale-independent synergy claim. The command launches no simulations and does
not change frozen cohorts or production model files.


### Shared intervention comparison figure

`paper/figures/build_intervention_matrix.py` draws aligned rows for matrix,
CAF and macrophage interventions. Panel A places day-90 intervention effects
under Cy alone and Cy+GVAX on one shared axis, using gray circles and blue
squares for the two drug backgrounds. These are already within-patient
intervention-versus-no-intervention percentage changes. Panel B uses the
required paired-interaction summary to show the within-patient change in
added-GVAX benefit, in black. It has a separate percentage-point axis. Both
panels reverse the sign of the underlying cancer-effect quantities so
rightward means greater benefit. Dots show medians and bars the middle 90% of
population medians. The caption defines all four patient-matched conditions,
the distinct controls and the intervention strengths.

```sh
python paper/figures/build_intervention_matrix.py \
  --summary /path/to/final-review/posterior_summary.csv \
  --interactions /path/to/vaccine-interactions/posterior_vaccine_interactions.csv \
  --output-dir /path/to/figure-demo
```

The generator exports PDF, SVG, PNG, a separate caption, plotted values and
source hashes. The figure is a draft for review and is not yet included in the
main manuscript.


The figure generator accepts `--font-family` for an installed family or
`--font-file` for a specific font file. It embeds the selected font in the PDF
and records its family and file hash. The current local typeface preview uses
Optima via `--font-file /System/Library/Fonts/Optima.ttc`; omit that option to
use the portable default until the manuscript-wide typeface is settled.


The reviewed shared figure is now included in the main manuscript as
`fig:intervention-matrix`. `make paper-intervention-figure` regenerates it from
`FINAL_REVIEW_DIR/posterior_summary.csv` and
`FINAL_REVIEW_DIR/vaccine_interactions/posterior_vaccine_interactions.csv`,
then copies only the PDF into `paper/figures/intervention_matrix.pdf`.
Intermediate SVG/PNG, caption, plotted values and provenance remain under the
ignored `paper/figures/out/intervention_matrix/`. `paper-pdfs` includes this
figure target. `FIGURE_FONT=Optima` is the default for this figure; supply an
installed alternative explicitly when reproducing on another machine.


### Treatment overview figure demo

`paper/figures/build_treatment_overview.py` reads the existing
`paper/exact_treatment_numbers.json` immune summaries and the final
`posterior_summary.csv` cancer effects. It validates finite intervals and
100-population coverage, then exports a standalone three-panel PDF/SVG/PNG,
caption, plotted values and source hashes. Panel A retains the original
immune cohort; B and C use final 250-slot treatment/mechanism cohorts.

```sh
python paper/figures/build_treatment_overview.py \
  --summary /path/to/final-review/posterior_summary.csv \
  --font-family Optima \
  --output-dir /path/to/treatment-overview-demo
```

This figure is now main Figure 5. `make paper-treatment-overview` regenerates
it, writes intermediate exports under the ignored
`paper/figures/out/treatment_overview/`, and copies the PDF to
`paper/figures/treatment_overview.pdf`. The target is included in `paper-pdfs`
and uses `FIGURE_FONT`. The original four-panel
`paper/figures/treatment_response.pdf` remains in the supplement as
`fig:detailed-treatment-response`. No simulation data are regenerated. An
installed font family or `--font-file` can be supplied explicitly.


### Foundation figure refresh

`make paper-foundation-figures` renders main Figures 2–4 and 7, the extended
parameter and baseline displays in the supplement, and the calibration-miss
table. It reads the frozen `paper/numbers.json` and parameter-learning CSV.
`prepare_foundation_plot_data.py` reconstructs plotting arrays for the fit and
independent-assessment panels from the recorded draws and seeds. It verifies
artifact hashes and reproduces the recorded summaries before writing an ignored
cache under `work/foundation-figure-review/source`. It does not refit or run ODE
experiments. `build_foundation_figures.py` renders from that cache and writes
its source/font hashes alongside the ignored outputs under
`paper/figures/out/foundation`. The full displays retain ten coordinates per
parameter panel and all eight baseline features.

`make paper-workflow-figure` compiles the TikZ source separately with LuaLaTeX
and `fontspec`, using the same `FIGURE_FONT` as the other main figures. Optima
must be installed, or supply another installed family with `FIGURE_FONT`.
Both targets run as part of `paper-pdfs`. The manuscript itself still uses
pdfLaTeX. Supply the recorded-source argument used by `paper-macros` when
building from the reorganized analysis checkout.
