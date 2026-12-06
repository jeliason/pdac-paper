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

Run `make paper-baseline-response` to regenerate the posterior-wide baseline
association record. Run `make paper-biomarker-trajectories` to select and rerun
the representative longitudinal subset, evaluate the versioned
cyclophosphamide-only counterfactual, and regenerate main Figure 6,
Supplementary Figure S2, and their machine-readable numerical record.
After those trajectories are available, `make paper-baseline-mechanism`
regenerates the baseline-abundance diagnostics and the paired post-diagnosis
density-scale perturbations, including Supplementary Figures S4 and S5.
The perturbations reuse the same 60 patients and preserve their diagnosis
states. Matching completed runs under `tmp/pex_counterfactuals/` are reused.
The complete `make paper-reproduce` target runs these steps before generating
LaTeX macros.

The exploratory `make paper-gvax-proliferation` target halves and doubles
vaccine-specific tumor CD8 proliferation in the same frozen 60 patients,
comparing GVAX plus Cy with Cy alone from identical diagnosis states.
It writes the script's numerical summaries, validation record, review, and
figure under `paper/analysis/gvax_proliferation_*` (review:
`GVAX_PROLIFERATION_REVIEW.md`). Matching raw runs are cached under
`tmp/gvax_proliferation_sensitivity/`. Results and Supplementary Figure S7
report this experiment. The complete `paper-reproduce` target runs it before
generating and validating the manuscript macros.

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

The Bayes-VPop methods paper is separate. Its synthetic benchmarks, likelihood
comparisons, and general computational validation are intentionally not part of
this manuscript; only the PDAC application design and diagnostics are reported
here.

The exploratory `make paper-nivolumab-diagnostics` target audits the exhausted-CD8
readout across posterior populations and reruns the frozen subset to examine
PD-1 occupancy and exhaustion-pathway fluxes. Its exact-day21 scenario differs
from the released nivolumab scenario only in the stop time (21 versus 30 days).
The tracked source-audit record distinguishes all-cell PD-1+ density from
PD-1+EOMES- proportions among CD8 in the trial. Results and figures are written
under `paper/analysis/nivolumab_*`; the review is
`paper/analysis/NIVOLUMAB_EXHAUSTION_REVIEW.md`. Raw trajectories are cached in
`tmp/nivolumab_exhaustion/`. These diagnostics are not yet included in the paper.

`make paper-antigen-gate-compensation` tests the direct `(1-H_PD1)` coupling
in the chronic-antigen exhaustion route. It builds an isolated runner using
the local simulator's compiler/link configuration and existing dependency
libraries, with the tracked `paper/analysis/native/cpp/antigen_gate_reference.h` hook.
The production model checkout is read only. For each frozen patient, the
original GVAX gate trajectory is replayed in both arms from the same diagnosis
state. Rebuilt-original and GVAX self-replay controls accompany the intervention.
Scripts, endpoint summaries, numerical-control records, and a review figure
are under `paper/analysis/antigen_gate_compensation*`; raw outputs and the
isolated executable remain under `tmp/`. These exploratory results are not
included in the manuscript or the complete paper reproduction target.

`make paper-exhaustion-turnover` examines progenitor and terminal exhaustion
turnover in the same frozen 60 patients. It halves/doubles reinvigoration,
terminal death, and progenitor-to-terminal differentiation after diagnosis,
applying each changed rate to both arms. It also calculates exact survival
of the terminal cohort present on day 6 and theoretical bounds for fixed
nonnegative marker weights on the three CD8 states across all posterior
populations. The mapping bounds are not a PD-1/EOMES observation model or a
clinical fit test. Outputs are under `paper/analysis/exhaustion_*`, including
`EXHAUSTION_TURNOVER_REVIEW.md`; raw trajectories are cached in
`tmp/exhaustion_turnover/`. This exploratory target is not yet part of the paper.

The point-by-point working response to all 19 Chase comments is
[`chase_responses.tex`](chase_responses.tex). Build it with
`make paper-chase-responses`, which first builds the manuscript/supplement so
its external section, figure, and table references resolve automatically.
The rendered review copy is `paper/chase_responses.pdf`. Each item preserves
the original comment, gives a response and manuscript/analysis location, and
explicitly identifies pending work. Update this document as comments close.

The mechanism-analysis code is organized under `analysis/experiments/`,
`analysis/native/` and `analysis/confirmation/`. The
[analysis directory guide](analysis/README.md) lists the entry points, and the
[reproduction guide](analysis/REPRODUCING_MECHANISM_EXPERIMENTS.md) describes
pinned dependencies, required release inputs, frozen designs, numerical checks
and resume commands. Run `make paper-confirmation-preflight` to validate the
selected confirmation inputs without simulating.
