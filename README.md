# pdac-paper

The virtual-population fit to published PDAC cohort summaries, and the corpus it
is fitted to. This is the analysis behind the npj Systems Biology manuscript;
the QSP model it simulates lives in [popellab/qspio-pdac](https://github.com/popellab/qspio-pdac).

Split out of `qspio-pdac` on 2026-08-19, with history preserved.

## What is here

| | |
|---|---|
| `corpus/` | the extraction records — one YAML per measured quantity, with its source, reading and assumptions |
| `parameters/` | the priors: `pdac_priors.csv`, the submodel posteriors, the omega elicitation |
| `campaign/` | the ladder — prior, pool, corpus, mechanism, problem, basis, train, gate, fit, emit |
| `elicitation/` | the composite log-space prior: copula, loadings, omega roles |
| `reduce/` | the two cluster rungs, which submit the simulator and reduce its output |
| `scripts/` | the sync checks, the submodel-prior pipeline, the prediction-target schema |
| `paper/` | the application-paper plan, checklist, generated numbers and figure scripts |
| `paper/model-cut-register.md` | the paper-model scope decisions and prespecified ablation contract |
| `paper/c05-ablation.json` | the reproducible, posterior-independent C05 screening report |
| `paper/c05-structural-audit.json` | the immutable-full versus structurally reduced C05 report |

## Running the fit

The campaign reads eleven inputs, all of them in this checkout, and nothing else:

```bash
pip install -r requirements.txt
python -m campaign.run fit            # or any rung; it climbs to the one you name
python -m campaign.run emit --replan  # what is stale, without running anything
```

Each rung is fingerprinted by the content of its inputs, so a rung whose inputs
have not changed is skipped rather than recomputed. `campaign/README.md` has the
rung-by-rung detail.

## The model checkout

The fit needs nothing from the model repository at run time — that is what makes
the command above work from a clone of this one. What does need it is the sync
checks, which exist to compare the two sides:

```bash
git clone git@github.com:popellab/qspio-pdac.git ../qspio-pdac
make check-priors-sync          # parameters_PDAC.m vs pdac_priors.csv
make check-cpp-sync             # live priors vs the C++ param XML
make check-observables-sync     # is the generated observables module stale?
```

`MODEL_ROOT` names that checkout and defaults to `../qspio-pdac`; both the
Makefile and the Python side read it, so they cannot disagree about which
checkout they mean. `make help` lists the rest.

## Where the fitted objects are

Stage artifacts are gitignored and run to gigabytes. The 2026-08 campaign is
archived on Rockfish with checksums; `campaign/where-things-are.md` records the
paths, the provenance and what it costs to rebuild each rung.

The calibration and inference notes were dropped on 2026-08-19 — they documented
the SBI-era work the campaign replaced. Corpus YAMLs still cite `notes/...`
paths as provenance for a reading or an exclusion; those resolve in the frozen
`jeliason/pdac-build` mirror, not in this repository.
