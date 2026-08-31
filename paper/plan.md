# The PDAC application paper: a plan

Target: **npj Systems Biology and Applications**. Companion to the `vpop` methods
paper (CPT:PSP), which goes up as a preprint first and is cited here by DOI.
`../vpop-paper/notes/paper-boundary.md` is the agreement about which result
belongs to which paper; this file is the plan for our half of it.

Status 2026-08-21: no draft exists. A fit exists (2026-08-18, archived on
Rockfish, partially mirrored to `artifacts/rockfish-mirror-2026-08/`) and **is
about to be re-run**, so its numbers are a snapshot. The headline result does
**not** exist yet, and §3 is about that. `paper/checklist.md` is the task list.

---

## 1. The boundary, restated

The methods paper reports the fit *as an object* — convergence, identification,
whether the checks fired. We report what it *means* — the biology, the
parameters, the endpoints. Two papers reporting the same quantities from one fit
is salami slicing and an editor will say so, so the rule is worth honouring
literally.

Ours, per the boundary note:

- the model: structure, species, arms, dosing, mechanism provenance
- the corpus in full: every target, source, extraction, scale
- the LLM-assisted prior construction: role ladder, loading vocabulary,
  aggregation and provenance
- what the fitted population says: which parameters moved, the widths, and how
  correlation-sensitive outputs change under alternative fixed elicited structures
- the locked clinical endpoints, predicted from the emitted ensemble
- downstream use of the ensemble

Not ours: R-hat, step size, ESS, the 28-of-271 identification spectrum, the
gate comparison (AUC 0.874 vs 0.930), the SBC and coverage tiers. Those are the
methods paper's evidence that the estimator works. We may *state* that the fit
converged and cite; we may not re-report the profile.

**The one contested result** is the width shortfall — the corpus disagreeing
with the constructed prior about how variable patients are (omega pulled to
0.43 of omega_0, 2.8 prior sd of `s`). The proposed split: methods says the
check fired and by how much; we say *which* parameters moved, what mechanisms
could explain the discrepancy, and what was done about it. It is not yet
evidence that an "expert panel was too wide": the prior came from five personas
of one LLM, and model discrepancy, selection, covariance assumptions and the
restricted basis are competing explanations. Confirm the split with the methods
draft before either paper commits to an interpretation. Two caveats stand on the
number itself: it predates the identification restriction, and `what-changed.md`
§3 measures `s` as inert, which is hard to reconcile with a global pull to 0.43.
**Re-measure on the new fit before quoting it anywhere.**

---

## 2. What the paper claims

Three candidate headlines, in descending order of what they'd cost and ascending
order of certainty:

**(A) Locked long-horizon clinical extrapolation.** A population fitted to
baseline histology, day-21 pharmacodynamic measurements, and 90-day untreated
tumour-doubling time predicts long-horizon untreated progression. The clinical
endpoints were locked out of conditioning and model selection on 2026-06-19.
The honest novelty is extrapolation from short-horizon growth to long-horizon
clinical outcomes, not a population fitted only to tissue measurements and not
wholly unseen natural history. §3 is why this is not yet a claim.

**(B) The virtual population as the deliverable.** 200 populations of 1000
patients over 271 parameters, with a between-patient correlation structure
constructed from external elicitation and held fixed during calibration to 122
rows from 21 contributing studies; a corpus and a prior-construction protocol
that another group could re-run on another indication. Correlation-sensitive
outputs are reported under alternative fixed structures rather than described
as learned from these aggregate rows. Defensible today from artifacts that
already exist.

**(C) The prior-construction protocol itself.** A structured, multi-persona,
auditable route from "271 parameters and no per-patient data" to a joint prior
with nine latent axes — with the corpus then updating it in a measurable direction.
This is a real methodological contribution on the *application* side and it is
ours uncontested, but it is a narrower paper.

**Recommendation: test A before committing the paper to it.** If a suitably
matched untreated comparator exists and the locked prediction is informative,
A is the headline, B is the body, and C is the protocol section and supplement.
If either condition fails, the paper is B+C plus a substantive mechanistic use
of the ensemble; the clinical trajectories are exploratory model behaviour, not
validation.

---

## 3. The critical path — decide whether the headline is defensible

The comparator and estimand come before expensive simulation. The next work is a
short go/no-go gate, not the full prediction campaign.

### 3.1 Freeze the comparison contract

Before reading comparator outcomes, write a one-page prospective comparison
contract. It must fix:

- the target population, stage and resectability;
- time zero and how it maps to model day 0;
- the primary endpoint, scoring rule and uncertainty calculation;
- comparator eligibility and permitted treatment history;
- the calibration information already seen, including untreated tumour-doubling
  time;
- secondary endpoints and sensitivity analyses.

For an untreated cohort, OS, tumour growth and time to progression are plausible.
DFS is not: an unresected patient with extant disease is not disease-free.
Untreated RECIST categories may be definable but are unlikely to have a usable
published comparator and should not be promised before the audit.

### 3.2 Establish that a comparator exists

The retired prediction-target definitions contained no empirical data,
provenance, or source and remain available in git history. No observed
long-horizon outcome suitable for the headline is recorded in this repository.

Audit candidate untreated natural-history cohorts against the frozen contract:
population and stage, time origin, treatment-free interval, endpoint definition,
censoring, extractable uncertainty and selection differences. Only after one is
judged comparable should its outcome values be extracted through the same path
as the rest of the corpus. Keep those records in a **separate directory with its
own lock**, so "never conditioned on this" stays mechanically visible.

If no suitably matched comparator exists, stop claim (A) here and make the
ensemble's mechanistic use the biological payoff. Do not build a large prediction
campaign merely because the trajectories can be generated.

### 3.3 Scope: untreated absolute outcomes, treated pharmacodynamics

The treated long-term scenarios model neither resection at day 21 nor adjuvant
FOLFIRINOX. Their output is the pharmacodynamic effect of GVAX or GVAX+nivolumab
alone, not the clinical OS, DFS or post-resection RECIST of the trial cohorts.
Every tumour-diameter endpoint after day 21 is structurally affected immediately;
day-90 or day-365 landmarks are not an escape hatch.

The default scope is therefore:

- test absolute long-horizon outcomes only for a comparable untreated cohort;
- report treated arms, if useful, as hypothetical relative pharmacodynamic
  contrasts without comparison to trial survival;
- model surgery and adjuvant treatment only if treated clinical prediction is
  adopted as a separate scientific objective. That is a model-development
  project, not a small extension of this analysis.

### 3.4 Build and test the forward-prediction rung

The ladder ends at `emit`, which produces `populations.npz` — parameter draws,
`(200, 1000, 271)`. Nothing simulates them. The surrogate cannot help: it was
trained to emit the corpus readouts at fixed readout times, not 1095-day
trajectories. Once §§3.1–3.3 pass, claim (A) needs the C++ model run over emitted
patients under the untreated long-term scenario, with the clinical endpoint code
applied to the trajectories.

That is a new rung — call it `predict` — sitting after `emit`, using the same
`reduce/submit.py` path the pool takes (which already reads a
`sample_index,<param>...` layout, and `emit`'s slices can be written in it).

First run a small untreated smoke test to verify three-year integration stability,
event definitions, death-threshold behaviour, censoring, aggregation and output
provenance. Only then choose draws × patients so Monte Carlo error is small
against the endpoint uncertainty that would change the scientific reading. The
full 200 × 1000 ensemble is not the default simply because it exists.

### 3.5 The corpus counts — settled 2026-08-19

`campaign/README.md` said 122 rows / 48 targets / 28 cohorts; the boundary note
said 138 / 54 / 22 studies; `campaign.yaml` said 138. Read out of the archive
(`corpus/meta.json`, `problem/rows.csv`), the corpus the 2026-08-18 fit ran on is:

    48 targets · 122 rows · 28 fitted cohorts · 21 studies · 23 blocks

The registry declares **29** cohorts; `kiryu2021_foxp3` names one target and that
target is excluded (a fraction reported with no dispersion measure), so it
contributes no row. "29 declared, 28 contributing" is the honest phrasing.

The 138/54/22 figures are stale and are still printed in the methods paper's
notes; `paper/checklist.md` §1 lists every place to fix. These counts are
corpus-side and survive a refit.

---

## 4. Shape of the manuscript

npj SBA has no hard length limit but expects a research-article shape. Proposed:

1. **Introduction.** PDAC, the immunotherapy failure record, why a virtual
   population and not a single fitted patient. The gap: QSP virtual populations
   are usually accepted/rejected against ranges, not fitted to published summary
   statistics with an honest covariance. One paragraph on the companion methods
   paper and what it carries.
2. **Results**
   - 2.1 The evidence base. What 21 contributing studies can constrain, what they
     cannot, and how the multi-persona LLM construction supplies a joint prior.
   - 2.2 Calibration adequacy. Posterior predictive performance over all fitted
     rows, before interpreting any posterior movement.
   - 2.3 What the population data changed. Centres and widths, mapped back from
     the sampled directions to biological parameters. The width shortfall is one
     result here, with competing explanations tested. Correlation-dependent
     outputs are a fixed-input sensitivity, not a posterior movement result.
   - 2.4 **Locked long-horizon clinical extrapolation.** The contract, comparator
     and result, contingent on §3 passing.
   - 2.5 A substantive use of the ensemble. Responder or mechanistic
     stratification along the biological axes; this is the biological payoff if
     §2.4 cannot support the headline.
3. **Discussion.** What this population is and is not; selection and the
   enrolment gate; what would falsify it; what a group in another indication
   would have to redo.
4. **Methods.** Model and arms; the corpus protocol; the LLM-assisted
   prior-construction protocol; the fit, by reference to the methods paper; the
   emitted ensemble; the prediction rung.

### Figures

| # | figure | data source | exists? |
|---|---|---|---|
| 1 | Model and pipeline schematic: compartments, species, five arms, dosing | `qspio-pdac` | no — draw |
| 2 | The corpus: targets x cohorts, by quantity kind and assay modality; study contribution | `corpus/`, `problem/rows.csv` | built |
| 3 | Posterior predictive over every fitted row, by arm | `fit/`, `problem/rows.csv` | data yes, figure no |
| 4 | The inferred population: prior vs posterior centres and widths, with sensitivity of selected joint outputs to alternative fixed correlations | `fit/posterior.nc`, `prior/` | data yes, figure no |
| 5 | **Locked untreated clinical extrapolation: predicted vs observed** | **does not exist** | **§3** |
| 6 | Ensemble use — responder or mechanistic stratification along the nine axes | `emit/populations.npz` plus simulations | data partial |

### Tables

- T1 the corpus, one row per target (main text if it fits, else supplement with a
  summary in main text)
- T2 the role ladder and loading vocabulary, with counts (supplement unless it
  proves essential to the main argument)
- T3 the prospective comparison contract and lock (supplement, summarized in
  the clinical-extrapolation result)

### Supplement

Per the boundary note, the elicitation ladder lives in **our** supplement and the
numerical/algorithmic detail lives in the methods supplement — neither carries
the other's material. Ours: full corpus table with extraction records, the five
persona transcripts, exact model provenance and the disagreement register
(`parameters/elicitation/*/review.md`), the historical exclusion register and
prediction-target definitions (recoverable from git history), and the
per-parameter prior/posterior table.

---

## 5. Sequencing

**A refit is imminent (noted 2026-08-19), which reorders this.** Fit-side numbers
are about to move; corpus- and elicitation-side numbers are not. So the ordering
below front-loads what the refit cannot invalidate, and spends the waiting time
on the machinery that makes the refit cheap.

**Done:**

1. Corpus counts settled from the archive (§3.5).
2. Small artifacts mirrored to `artifacts/rockfish-mirror-2026-08/` (49 M,
   read-only, gitignored). `posterior.nc` loads locally and carries
   `posterior_predictive` and `observed_data`, so Fig 3 needs no cluster.
   **Do not rebuild any rung locally** — the prior is not bit-reproducible across
   machines (BLAS), so laptop and Rockfish artifacts must never be mixed.
3. Generated-numbers discipline built (`paper/checklist.md` §0). Every figure is
   a script over `--artifacts DIR`; every quoted scalar comes from
   `numbers.json`.

**Now, while the refit runs:**

4. Write and freeze the comparison contract (§3.1), then audit comparator
   feasibility (§3.2). This is the go/no-go gate for the clinical headline.
5. Correct stale counts, finish the corpus table and fit-independent supplement,
   and draft the corpus and LLM-assisted prior-construction Methods. Draft only
   modular Introduction background until the headline gate is resolved.
6. If the comparator gate passes, run a small untreated long-term smoke test.
   Do not submit the full prediction campaign yet.

**On the refit landing:**

7. Re-pull the mirror; run the Fig 3/4 scripts against it.
8. Re-measure the width shortfall and settle its split with the methods paper.
   Deliberately *not* done on the 2026-08-18 fit — re-measuring a number about to
   be superseded buys nothing. Check the held-out lock still holds in the new
   campaign; a refit is exactly when a lock quietly stops applying.

**After the two gates pass:**

9. Extract the frozen comparator records without changing eligibility or endpoint
   rules after seeing their values.
10. Do the Monte Carlo error calculation, build the fingerprinted `predict` rung,
    and run the justified untreated sample.
11. Figure 5 and §2.4; then the ensemble-use analysis and Figure 6.
12. Draft the final claim structure, with the methods preprint DOI in hand.

Ordering constraint from the boundary note: methods preprint to bioRxiv first;
this paper cites it. Disclose the companion in both cover letters.

## 6. Open decisions

- **The comparator gate.** Does a cohort match the target population, time zero,
  untreated interval and endpoint closely enough to support claim (A)? The
  default is untreated absolute outcomes only; post-day-21 treated landmarks are
  not a valid shortcut around unmodelled surgery.
- **The width shortfall split** with the methods paper. Confirm before either
  draft goes further, or it gets untangled at revision.
- **Authorship and the model's provenance.** The mechanism is `popellab/qspio-pdac`
  and predates this analysis; the paper needs a clear statement of what is new
  here versus inherited.
- **The ensemble-use question.** It is part of this paper because it supplies
  the biological payoff, especially if the clinical headline fails. Choose one
  substantive question rather than adding a thin catalogue of associations.
- **Sensitivity of the LLM-assisted construction.** State plainly that these are
  five personas of `gpt-5.5`, not five independent experts. Decide which prompt,
  model/version, aggregation and alternative-prior sensitivities are required
  for the conclusions that use it.
