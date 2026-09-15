# QSP simulation and reduction

## Exact posterior treatment campaign

This workflow evaluates the final treatment analysis with the compiled QSP
simulator. It must not run
while `paper/posterior_status.json` is `refit_required`.

From `pdac-paper`, build the released posterior pool:

```bash
make exact-treatment-pool
```

This creates 500 eligibility-weighted patients for each of 100 posterior states.
Repeated parameter vectors within a population are simulated once and restored
through `artifacts/exact_treatment_pool/patient_index.csv`. Patient order is
deterministically randomized, so prefixes of 125, 250, and 500 patients per
population form nested convergence subsets.

Copy `theta.csv`, `pool_meta.json`, and `manifest.json` to a fit-specific remote
directory. Run submission locally from the matching `qspio-pdac` checkout,
because the scenario and compiled-model resources live there:

```bash
python ../pdac-paper/reduce/submit.py \
  --pool-dir /remote/path/to/exact_treatment_pool \
  --cpp-branch main \
  --tag pdac_paper_exact_smoke_<fit> \
  --n 512 \
  --jobs-per-chunk 100 \
  --no-prune-pools
```

`reduce/submit.py` calls `HPCJobManager.submit_cpp_fused_jobs` from
`qsp-hpc-tools`. Each parameter vector is evolved once to the common diagnosis
state, then that state is branched into baseline, untreated progression, GVAX
plus low-dose cyclophosphamide, and GVAX plus cyclophosphamide plus nivolumab.
The untreated progression branch uses the paper-specific
`reduce/scenarios/clinical_progression_day21.yaml`, which stops at the paired
day-21 endpoint rather than continuing through the model's one-year
natural-history scenario.
Do not replace this with separate per-arm submissions, which repeat the costly
initialization and weaken the paired-run audit trail.

After the smoke array completes, reduce it on a compute node from the
`pdac-paper` checkout. `POOL_ROOT` is the `simulation_pool_path` configured by
`qsp-hpc-tools`, not the directory holding `theta.csv`:

```bash
POOL_ROOT=$($HOME/qsp-projects/.venv/hpc-qsp-312/bin/python -c \
  'from qsp_hpc.batch.hpc_job_manager import HPCJobManager; print(HPCJobManager(verbose=False).config.simulation_pool_path)')

REPO=$HOME/qsp-projects/pdac-paper \
VENV=$HOME/qsp-projects/.venv/hpc-qsp-312 \
MODULE=reduce.reduce_exact_treatment \
ARGS="--pool-root $POOL_ROOT \
      --tag pdac_paper_exact_smoke_<fit> \
      --out /remote/path/to/smoke_reduced \
      --pool-meta /remote/path/to/exact_treatment_pool/pool_meta.json \
      --expected 512" \
  sbatch reduce/run.sbatch
```

Review solver status, endpoint completeness, and sample-index coverage in
`summary.json`. If the smoke run passes, repeat submission under a new production
tag without `--n`, then reduce without `--expected`. Copy the compact Parquet
files and `summary.json` back to the paper workspace; the large raw trajectory
pools remain on Rockfish. Treatment summaries must use the
`patient_index.csv` mapping and common complete patients across compared arms.

Only after the exact results pass the 125/250/500 convergence comparison should
the treatment figure, tables, abstract, Results, and Discussion be updated.

## Preparing a new Bayes release

The source-to-release orchestration is documented in
[`bayes-vpop-paper/PDAC_REBUILD.md`](../../bayes-vpop-paper/PDAC_REBUILD.md).
This repository builds the simulator, stages simulation jobs, and reduces their
outputs. Emulator training and inference run in the methods project.

| Tool | Purpose |
| --- | --- |
| `scripts/prepare_bayes_inputs.py` | Build canonical priors, calibration rows, and observables |
| `scripts/build_bayes_simulator.py` | Compile the mechanistic simulator |
| `scripts/bayes_simulations.py` | Plan and submit smoke/full simulation jobs |
| `reduce/submit.py` | Submit paired treatment arms from a parameter pool |
| `reduce/submit_bounds.py` | Submit diagnosis-bound simulations |
| `reduce/reduce_species.py` | Reduce trajectories to per-arm training tables |
| `reduce/reduce_bounds.py` | Reduce diagnosis bounds |
| `reduce/reduce_exact_treatment.py` | Reduce paired treatment endpoints |
| `reduce/run.sbatch` | Run a reducer on a compute node |

Reducers check sample-index coverage against the pool metadata. Repeated rows
are errors; solver failures and eligibility rejections remain distinct statuses.
Keep each smoke and production run under a unique tag.

Cluster account and environment paths belong in an ignored local `.env`; see
[local machine settings](../README.md#local-machine-settings). Source it before
calling `sbatch`. Paper settings and resource requests remain in the scripts.
