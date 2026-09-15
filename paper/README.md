# PDAC paper workspace

[`main.tex`](main.tex) contains the manuscript, [`supplement.tex`](supplement.tex)
contains the independent detailed Methods and Supplementary Information, and
[`references.bib`](references.bib) contains the bibliography. From the
repository root, the complete fit-to-manuscript build is:

```bash
make paper-reproduce
```

For prose-only iteration, `make paper-pdfs` validates the existing generated
analysis records, refreshes `generated/results_macros.tex`, and compiles both
documents. `make check-paper-sync` fails if that committed macro file is stale.

Supplementary Tables S1--S3 are generated inventories of the machine-readable
evidence corpus, submodel-prior aggregate, and posterior parameter-learning
summary. Regenerate the corpus figure and tables from the repository root with
`make paper-evidence`; regenerate the posterior figures, numerical record,
external-cohort table, and response-threshold sensitivity table with
`make paper-results`.

After the fused Rockfish treatment campaign has been reduced and copied to
`artifacts/exact_treatment_reduced/`, run `make paper-exact-treatment`. This
validates campaign provenance, restores the patient mapping, evaluates the
125/250/500 convergence ladder, and generates the exact treatment figure,
endpoint inventory, response-threshold table, and numerical record.

Posterior-dependent regeneration is fail-closed through
[`posterior_status.json`](posterior_status.json). The corrected posterior is
currently released for inference, and the complete release and regeneration
procedure is in
[`POSTERIOR_REFIT_CHECKLIST.md`](POSTERIOR_REFIT_CHECKLIST.md).

The current fit release retains 100,000 iterations per walker after a new
4,000-iteration warm-up from saved preliminary-ensemble positions with fresh
seeds. Parameter mixing remains imperfect; the reviewed diagnostics accompany
the fit release. Exact treatment simulations must use patients from that same
release.

`make paper-results` reads the copied, Git-ignored posterior and reconstruction
inputs under `../artifacts/`. It verifies the supporting reconstruction inputs
against the active `bayes-vpop-paper` copies and records hashes for every frozen input,
posterior draw locations, random seeds, and the source revision in
[`numbers.json`](numbers.json).
The independent Sivakumar comparison and response-threshold analysis appear as
Supplementary Tables S6 and S7.

[`outline.md`](outline.md) records the structure of the PDAC virtual-population
application paper. The model description treats the Wang et al.
(iScience, 2022) and Zhang et al. (PNAS, 2026) models as the cumulative
foundation and reserves full mathematical exposition for new or materially
modified PDAC mechanisms.

The Bayes-VPop methods paper is separate. Its synthetic benchmarks, likelihood
comparisons, and general computational validation are intentionally not part of
this manuscript; only the PDAC application design and diagnostics are reported
here.
