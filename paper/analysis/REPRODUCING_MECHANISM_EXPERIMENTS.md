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
