# Analysis code

Run entry points from the repository root with `python -m` or the Make targets.

| Directory | Contents |
| --- | --- |
| `experiments/treatment/` | Treatment timing and cancer growth/death comparisons |
| `experiments/stroma/` | Collagen, CXCL12 and CAF experiments |
| `experiments/macrophages/` | Recruitment and polarization experiments |
| `experiments/nivolumab/` | Exhaustion, progenitor maintenance and treatment-response analyses |
| `native/` | Shared simulator utilities and isolated diagnostic builders |
| `native/cpp/` | C++ diagnostic hooks |
| `confirmation/` | Patient selection, repeat-run and reporting tools |
| `confirmation/protocols/` | Versioned experiment protocols |
| `confirmation/selections/` | Frozen posterior draws and patient IDs |
| `scenarios/treatment_followup/` | Versioned treatment scenarios |
| `../../tests/analysis/` | Analysis and workflow tests |

Calibration and baseline-association scripts also remain in this directory.
The [reproduction guide](REPRODUCING_MECHANISM_EXPERIMENTS.md) lists software
revisions, required input files, commands and numerical checks.

```bash
make paper-confirmation-preflight
python -m paper.analysis.confirmation.reproduce_mechanisms --help
python -m pytest tests/analysis -q
```

Generated trajectories, detailed run outputs and research notes are stored
separately from the source repository. Generated root-level CSV/JSON/PNG files
and confirmation result directories are ignored; protocols and selections
remain versioned in their dedicated subdirectories. Run manifests record the inputs,
source hashes, software versions and numerical checks needed to identify a run.
