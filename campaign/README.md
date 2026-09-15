# PDAC preparation

This directory owns canonical prior and clinical-corpus preparation, plus
standalone QSP pool, simulation, and reduction stages. Emulator training,
likelihood construction, dimension reduction, fitting, and posterior
reconstruction belong to `bayes-vpop-paper`, using `bayes-vpop`.

## Canonical inputs

`config.load_config` resolves the evidence, elicitation, and model-observable
inputs. `stages.prior.build` constructs the population prior;
`stages.corpus.build` validates the clinical evidence and cohort registry.
These are used by the application figures and the Bayes preparation scripts.
`prior.py` and `evidence/` own the validated preparation formats; `pool_io.py`
owns the simulator CSV format. The population transforms and sampling arithmetic
come from `bayes-vpop`. The legacy package is no longer required.

Install with `pip install -r requirements.txt` from the repository root, with
`bayes-vpop` beside this checkout. Then:

```sh
python -m campaign.run corpus --replan
python -m campaign.run corpus
```

## Simulation preparation

The remaining stages run in this order:

| Stage | Output |
| --- | --- |
| `prior` | Population prior and width provenance |
| `corpus` | Validated clinical targets, readouts, and cohort registry |
| `pool` | Natural-unit patient parameters and pool metadata |
| `simulate` | Checks for QSP simulation chunks; prints submission instructions |
| `reduce` | Checks complete per-arm tables; prints reduction instructions |

Existing fingerprints skip unchanged preparation stages. `--force` reruns the
requested stage; `--replan` only shows the plan. Simulation and reduction run
through the tools in [`reduce/`](../reduce/README.md).

Set `simulate.pool_root` and a unique `simulate.tag` in a local configuration
before using those stages. Paths are relative to that configuration file.
Use `--config PATH` to select it. Smoke and production runs need separate tags.

For a new Bayes release, use the orchestration in
[`bayes-vpop-paper/PDAC_REBUILD.md`](../../bayes-vpop-paper/PDAC_REBUILD.md).
It calls this repository's preparation and simulation scripts and declares its
own training-pool recipe. The standalone stages above are not a second fitting
workflow. Superseded inference stages remain recoverable from Git history.

The local schemas retain the former preparation validation and on-disk formats,
including counted cohort overlap, but omit the old inference, covariance-design,
and surrogate APIs. Historical artifact provenance keeps its original names and
commits. Existing frozen cluster snapshots remain self-contained.

Cluster account and environment paths belong in an ignored local `.env`; see
[local machine settings](../README.md#local-machine-settings). Source it before
calling `sbatch`. Paper settings and resource requests remain in the scripts.
