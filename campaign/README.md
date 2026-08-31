# The PDAC preparation ladder

This directory turns the source-backed PDAC corpus and elicitation inputs into
reproducible prior, corpus, simulation, and emulator artifacts. The active
posterior implementation is [`vpop2`](../../vpop2), whose `tools.make_pool`
imports this campaign's canonical configuration and prior builder directly.

The remaining rungs are retained because they still stage and validate the QSP
inputs used by `vpop2`, and because their content fingerprints make expensive
cluster products auditable. The original `vpop` fit and emit rungs remain
available for reproducibility, but they are not the active fitting workflow.

## Start here

```bash
uv pip install -e ../../vpop           # or export PYTHONPATH=/path/to/vpop/src
python -m campaign.run emit --replan   # every rung and input, resolved; runs nothing
python -m campaign.run corpus          # seconds, and the cheapest real check
```

`--replan` reads every input path and every artifact and does nothing, so it is
the fastest way to find out that a file moved. Then climb:

```bash
python -m campaign.run corpus          # get me this far, and stop
python -m campaign.run problem --force # rerun the target rung regardless
```

A rung runs everything before it and then stops, so a rung name is a request for
"get me this far". Start low — there is no reason to debug a corpus typo from
inside a NUTS run, and the expensive rungs are all at the top.

**When a stage refuses, read the message.** Every stage here fails loudly and
early rather than producing a plausible wrong answer, and the refusal names what
to do: a cohort the registry does not declare, a scenario `campaign.yaml` does
not map to an arm, a `precomposed` entry no live target matches, an arm trained
on a different parameter vector. Those are the design, not breakage.

## The ladder

| # | rung | owner | what it does |
|---|---|---|---|
| 0 | `prior` | pdac | the submodel elicitation, reduced to eq:pop's five arrays |
| 1 | `corpus` | pdac | 38 extraction records → a `vpop.corpus.Corpus`, 95 rows |
| 2 | `pool` | vpop | the mixture design the simulator runs |
| 3 | `simulate` | pdac | the C++ model over the pool **[cluster barrier]** |
| 4 | `reduce` | pdac | chunks → one training table per arm **[cluster barrier]** |
| 5 | `train` | vpop | the surrogate, one arm per array task **[cluster]**, gated on held-out R² |
| 6 | `gate` | pdac | simulator-initialization diagnostic, scored against the status head |
| 7 | `mechanism` | pdac | eq:crn through eq:readout, assembled and checked |
| 8 | `problem` | vpop | rows, blocks, `V^boot` and `E_B` |
| 9 | `basis` | vpop | the population directions the current rows can determine |
| 10 | `fit` | vpop | the posterior, one chain per array task **[cluster]** |
| 11 | `emit` | vpop | virtual populations, eq:vpop |

`gate` sits after `train` because it is *scored against* the status head, not
because it needs one — what it fits is the reduce's status column. The paper
campaign directly parameterizes diagnosed patients, so neither object weights
`V` or the likelihood; both remain diagnostics of where the simulator can
initialize a patient. A legacy source-population campaign may still use one as
eq:elig by declaring `mechanism.population_target: source`.

`corpus` sits before the cluster deliberately: it reads no artifact of the
simulation chain, and putting it downstream would mean a corpus typo could not be
found without a campaign.

**A rung is skipped when its artifact exists *and* the fingerprints it recorded
still match what its inputs hash to now.** That second half is the point.
Re-running after editing `omega_priors.csv` has to redraw the pool, and a
convention that only checked for an artifact's existence would serve the old one
and be wrong in a way nothing downstream could see — every array would still have
the right shape and every value would still be plausible.

**Four rungs run elsewhere.** `simulate` and `reduce` go through qsp_hpc's own
submission; `train` and `fit` are slurm arrays, one task per arm and per chain. Each prints the command
with this campaign's own paths filled in and stops, and picks up where it left
off when the output appears. The paths it fills in are the paths of the run that
printed them, so climb on the cluster (see below) — `simulate`'s command is then
correct as printed, though `submit.py` itself runs from your laptop against it.

Everything else is configured in [`campaign.yaml`](campaign.yaml), each key
carrying the reason it holds that value. The driver this folder
replaces had 35 command-line flags; nineteen were settled experiments, and those
now sit in code with the measurement that settled them written beside them.

## On the cluster

**Climb on the cluster from `pool` up, not from `train` up.** `simulate` reads
`pool/theta.csv` where it sits — hundreds of megabytes, and nothing copies it for
you — so the pool has to be drawn on the machine the simulator runs on. `prior`
and `corpus` come with it for free, since `pool` runs them first and all three
take seconds. Climbing locally is a rehearsal: it checks that every input
resolves and that the prior and corpus are what you think, and it is worth doing,
but its `pool/` is not the one the campaign consumes.

One script serves every rung—the ladder already skips whatever is current, so a
request for `train` after `reduce` has run costs only the missing stages:

```bash
STAGE=train REPO=~/qsp-projects/pdac-paper VENV=~/qsp-projects/.venv/hpc-qsp-312 \
  VPOP=~/qsp-projects/vpop sbatch campaign/sbatch/climb.sbatch
```

The header carries `--time`/`--mem` guidance for each rung; Slurm's command line
takes precedence over a `#SBATCH` directive. `REPO`, `VENV` and `VPOP` have no
defaults on purpose—a
default pointing at one person's home directory is what makes a job file
unrunnable by anyone else — and both commits are printed into the log, since an
artifact's fingerprint says an input moved without saying what read it.

Asking for a rung above one of the three that run elsewhere prints the command
and exits 2, which in a batch job is the right failure: the log holds the next
command rather than a traceback.

**`train` is an array over the arms**, which are independent given the pool —
same `X`, different `Y`. Parallelising them inside one job would buy nothing,
because torch already takes every core it is given: the last sequential run
measured `user 63m45s` against `real 8m22s` on 8 cores, which is 7.6×. The cores
were saturated, so the parallelism has to come from more of them. slurm will
chain the array to the gate:

```bash
jid=$(REPO=$R VENV=$V VPOP=$P sbatch --parsable --array=0-4         campaign/sbatch/train_arms.sbatch)
STAGE=train REPO=$R VENV=$V VPOP=$P   sbatch --dependency=afterok:$jid --mem=8G campaign/sbatch/climb.sbatch
```

The gate is applied by the climb and never by a task: `min_r2` is a statement
about the campaign rather than about an arm, and a task that refused its own
would leave the other four running and the decision half made.

Historical costs on 8 cores, measured at 271 parameters and a
139,264-row pool: `prior`/`corpus`/`pool` 32 s at 0.9 G peak, `reduce` 4 min at
0.8 G, `train` 8–12 min across the five arms at 2.0 G. `simulate` is the cluster
array, about 30 min for 74k draws over five fused arms at ~160 concurrent tasks.

## Artifacts

Everything lands under `out:` from `campaign.yaml`, one directory per rung, each
with a `meta.json` carrying its own fingerprint and the fingerprints it read.
The active `vpop2` pool builder writes its own generated artifacts under the
`vpop2` checkout instead of reusing an old campaign fit directory.

**`corpus/corpus.yaml`** — the distilled corpus in vpop's schema. Its metadata
is the source for the paper's target and row counts.

**`prior/prior.npz`** — the canonical population prior assembled from this
checkout. `vpop2/tools/make_pool.py` builds the same object directly and records
the `pdac-paper` and `vpop` commits beside its generated pool.

**`reduced/train_*.parquet`** — the staged QSP simulation tables used to build
emulator inputs.

To simulate a population, write one of its `S` slices in the same
`sample_index,<param>...` layout `pool/theta.csv` uses; that is what
`reduce/submit.py` reads.

## What is ours and what is the library's

The `owner` column above is the honest answer to "how much of this is mine to
write", and it is worth stating precisely, because the folder looks larger than
the job is.

| | code lines | who writes it |
|---|---|---|
| `vpop.ladder` | 0 here | the library. Artifacts, staleness, the CLI |
| `campaign/config.py` | 56 | **ours**: 11 input paths, 9 config sections |
| `campaign/run.py` | 70 | **ours**: the 11 rungs and 2 barrier messages |
| `campaign/stages/` | 1,065 | see below |
| `readouts.py` | 99 | **ours**: `h_r`, because our observables arrive as source |
| `elicitation/` | 506 | **ours**: the copula prior and the omega layering |

Of the 1,065 lines in `stages/`, about 350 are adapters for file formats that are
ours and nobody else's — maple calibration targets (158), qsp_hpc parquet tables
(107 in `train`, 44 in `problem`), and 39 in `readouts.py` for observable bodies
that arrive as numpy source. Most of the rest is reporting: the numbers each
stage prints so a reader can check it rather than trust it.

**The five `pdac` rungs sit at exactly the three places vpop declines to have an
opinion:** how a project arrives at a prior (`prior`, `corpus`), how it runs its
own simulator (`simulate`, `reduce`), and where a model states what its published
quantities *are* (`mechanism`). vpop has no observable compiler on purpose —
`Surrogate.readouts_of` is the one function every user writes, and
[`readouts.py`](../readouts.py) opens by showing what it collapses to when your
readouts are not delivered as Python source (about four lines).

**A first fit needs none of this.** `examples/recovery.py` in vpop goes from a
corpus to a posterior in 42 code lines, plus a `species` function, a
`readouts_of` and a `p_ok` — call it 60 lines end to end. This folder is larger
because it also fingerprints its artifacts, survives a cluster round trip, and
parses two foreign formats. Start from that example; come here when a run costs
enough that you mind repeating it.
