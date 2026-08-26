# The PDAC application paper: outline and checklist

Working document. `paper/plan.md` is the argument — what the paper claims and
why; this is the list of things that have to be true before it can. Update this
file in the same commit as the work it records; nothing is checked off a
terminal session.

Status 2026-08-21. §0 is built. **The fit is being re-run**, so every fit-side number below is
provisional and the discipline in §0 is what protects the draft from it.

---

## 0. The rule that makes a refit cheap — **built**

**No number is typed into the manuscript by hand.** Every figure is a script in
`paper/figures/` reading an artifact directory named on the command line, and
every scalar the prose quotes comes from a generated `paper/numbers.json` that
LaTeX reads through `\pnum{}`. Re-pointing the paper at a new campaign is a
path change and a rebuild, not a read-through.

- [x] `paper/artifacts.py` — one way to open a campaign's `out:` directory, used
      by everything here. Refuses a path with no stage `meta.json`; a stage that
      is merely absent is not an error, so a half-built campaign still produces
      the corpus figures.
- [x] `paper/make_numbers.py` → `numbers.json` + `numbers.tex`. 81 keys.
- [x] `\pnum{key}` **stops the LaTeX run** on a key that was never generated —
      no `??`, and no silently surviving value from the last campaign. Tested
      both directions.
- [x] `paper/figures/style.py` — shared rcParams, and the provenance stamp:
      artifact directory plus the fingerprints of the stages the figure read,
      set under every figure.
- [x] `make numbers`, `make figures`, `make paper`, `make clean-paper`, all
      taking `ARTIFACTS=`. Default is the read-only mirror, deliberately not
      `campaign.yaml`'s `out:`.
- [x] `paper/requirements.txt` — matplotlib and the NetCDF backend, kept out of
      the root file, which is deliberate about excluding them.
- [x] Fig 2 (the corpus) built through the whole path, as proof it works.

**After a refit: `make paper ARTIFACTS=...`, then read the diff of
`numbers.json`. That diff is the list of sentences to re-read.**

Two things this caught on its first run, which is the argument for having it:

- `az.summary` display-rounds to two significant figures in arviz 1.3 — and
  `round_to=None` does not turn it off — so `.max()` of its `r_hat` column gave
  **1.00** where `az.rhat` gives **1.0252**, the value the campaign's own log
  records. Now computed with `az.rhat`/`az.ess`.
- Three stages write something other than a content hash as their own
  fingerprint (§1).

---

## 1. Settled

- [x] **Corpus counts, from `corpus/meta.json` and `problem/rows.csv` of the
      2026-08-18 archive.** These are corpus-side and survive a refit:

      48 targets · 122 rows · 28 fitted cohorts · 21 studies · 23 blocks

      | | |
      |---|---|
      | statistics | quantile 88, mean 15, sd 9, se 6, iqr 2, min 1, max 1 |
      | scales | logit 59, asinh 46, log 17 |
      | rows by arm | baseline 70, gvax+nivo 26, gvax 21, urelumab 3, progression 2 |
      | cohort size | min 6, median 31, max 368 |
      | concentration | Li 2022 supplies 44 of 122 rows; the largest block carries 53 |
      | single-row studies | 2 of 21 |

- [x] **The 29-vs-28 cohort discrepancy is not an error.** The registry declares
      29; `kiryu2021_foxp3` names one target and that target is excluded
      (`corpus/excluded/treg_fraction_baseline_PDAC_deriv001.yaml` — a fraction
      reported without any dispersion measure), so it contributes no fitted row.
      Say "29 declared, 28 contributing" and cite the exclusion register.

- [x] **Small artifacts mirrored locally** at
      `artifacts/rockfish-mirror-2026-08/` (49 M, mode 444, gitignored). Loads
      end to end: `posterior.nc` carries `mu`, `mu_pop`, `omega`, `omega_pop`,
      `tau`, `mu_c`, `u_c`, `a`, `b`, `log_R` over 4 × 1000, plus
      `posterior_predictive` and `observed_data` — so the posterior-predictive
      figure is computable without touching the cluster. See its `PROVENANCE.md`.

- [ ] **Correct the stale counts everywhere they appear.** All three of these
      predate the current corpus:
      - `campaign/README.md` — "122 numbers about 28 PDAC cohorts" (cohorts: 29
        declared / 28 contributing) and "48 extraction records" vs 48 targets
      - `../vpop-paper/notes/paper-boundary.md` — "138 rows over 54 targets from
        22 studies", in the methods paper's own §tier-4 list
      - `../vpop-paper/notes/pdac-numbers-removed.md` — "22 studies, 138 rows, 54
        targets; one study supplies 59 of the 138"
      - `campaign/campaign.yaml` — `n_cloud` comment, "measured on this corpus at
        138 rows"
      Both papers print these in their first table, so fix before either drafts.

- [x] **Three stages wrote a fingerprint that was not a content hash.** From the
      2026-08 archive:

      | stage | recorded fingerprint |
      |---|---|
      | `gate` | `{"gate": {"auc":` — a JSON string sliced at 16 characters |
      | `fit` | `1000x4` — samples × chains |
      | `emit` | `200x1000` — draws × patients |

      Fixed before the reduced-model refit: `gate.npz`, `posterior.nc`, and
      `populations.npz` are now content-hashed. The read-only 2026-08 archive
      correctly retains its historical shape-based values, so `make_numbers.py`
      continues to warn when pointed at that archive; a new campaign will carry
      the content hashes.

---

## 2. Headline feasibility gate — do this next

Do not start a large long-term simulation until both parts of this gate pass.

- [ ] **Write the prospective comparison contract before reading comparator
      outcomes.** Fix the target population, stage/resectability, time zero,
      model-day mapping, primary endpoint, scoring rule, uncertainty calculation,
      comparator eligibility, treatment-history rules, calibration information
      already seen, and secondary/sensitivity analyses.
- [ ] **State the calibration claim accurately in that contract.** The fit used
      baseline histology, day-21 pharmacodynamic measurements, and two rows from
      untreated 90-day tumour-doubling time. Long-horizon endpoints were not
      conditioned on, but natural-history growth was not wholly unseen.
- [ ] **Audit untreated comparator feasibility before extracting outcome values.**
      For every candidate record population/stage, time origin, untreated
      interval, endpoint definition, censoring, extractable uncertainty and
      likely selection differences.
- [ ] **Record a go/no-go decision for the clinical headline.** Proceed only if
      at least one comparator matches closely enough that the comparison has a
      stable interpretation. If none does, claim (A) stops here.
- [ ] **Restrict endpoint promises.** Untreated DFS is not meaningful for extant,
      unresected disease. Do not promise untreated RECIST unless the audit finds
      a genuinely comparable source. Start with OS, tumour growth or time to
      progression as candidates, not commitments.
- [x] **Default treated-arm scope decided.** Treated long-term scenarios omit
      resection and adjuvant FOLFIRINOX, so absolute treated OS/DFS/RECIST will
      not be compared with trial outcomes. Day-90 and day-365 tumour landmarks
      are already post-surgery and are not a workaround. Treated outputs may be
      reported only as hypothetical relative pharmacodynamic contrasts unless
      surgery and chemotherapy become a separate model-development objective.

---

## 3. Buildable now — does not wait on the refit

The corpus and prior-construction material is fit-independent. Work on it in
parallel with the headline feasibility gate.

- [x] **Fig 2 — the corpus.** `paper/figures/fig_corpus.py`: rows by arm, rows
      by study, and what kind of statement each row is (88 of 122 are quantiles;
      17 constrain a spread). That last panel sets up the width result.
- [ ] **Supplement figure — the LLM-assisted prior construction.** Role-ladder
      counts over 271 parameters; the 9-axis loading heatmap over 107 loaded
      parameters; the implied prior correlation. Promote a concise panel to the
      main text only if it is necessary to interpret a principal result. Source:
      `parameters/elicitation/`, `prior/prior.npz`,
      `prior/omega_provenance.csv`.
- [ ] **Table 1 — the corpus**, one row per target with source, extraction and
      scale. Generate from the YAMLs; do not maintain by hand.
- [ ] **Supplement table — the role ladder and loading vocabulary**, with counts.
- [ ] **Supplement: the exclusion register.** 12 records in `corpus/excluded/`,
      plus the 2 in `to-review/` resolved one way or the other.
- [ ] **Supplement: the persona disagreement register**, from
      `parameters/elicitation/*/review.md`, with exact model/version, prompts,
      aggregation rule and a statement that five personas are not five
      independent experts.
- [ ] **Methods §: the corpus protocol** — how a published number becomes a row.
- [ ] **Methods §: LLM-assisted prior construction** — role ladder, axes,
      aggregation, provenance and sensitivity analysis; do not call it an expert
      panel.
- [ ] **Introduction background modules only.** PDAC context, why a population,
      and the QSP evidence gap can be drafted now. Do not lock the final problem
      statement or claimed contribution until §2 resolves.
- [ ] **Choose one substantive ensemble-use question.** Responder or mechanistic
      stratification is part of this paper and supplies the biological payoff if
      the clinical headline fails; avoid a thin catalogue of correlations.

---

## 4. Waits on the refit

Write scripts against the mirror if useful; quote only the new campaign.

- [ ] **Fig 3 — posterior predictive over all 122 fitted rows**, by arm. The
      `posterior_predictive` and `observed_data` groups are already in
      `posterior.nc`, so the script is nearly free.
- [ ] **Fig 4 — the inferred population.** Prior vs posterior centres and widths,
      ranked by movement and mapped back from sampled directions. Put sensitivity
      of selected joint outputs to alternative fixed correlations in a separate
      panel; do not label it posterior learning of correlation.
- [ ] **Results §2.2 calibration adequacy** before interpreting posterior
      movement.
- [ ] **Results §2.3 what the population data changed:** centres and widths.
      Report correlation-dependent outputs as fixed-input sensitivity. Treat model discrepancy, selection,
      covariance assumptions and basis restriction as alternatives to "the
      prior was too wide."
- [ ] **Re-measure the width shortfall and settle its split with the methods
      paper.** Do not quote the superseded 2026-08-18 value.
- [ ] Re-pull the mirror from the new archive; update `PROVENANCE.md`.
- [ ] **Check the held-out lock still holds:** verify `--drop-observables` remains
      applied to `gvax_nivo_urelumab` in the new campaign.

---

## 5. Clinical extrapolation — only after §2 passes

- [ ] **Extract the comparator records under the frozen contract** into a
      separate directory with its own lock. Do not change eligibility, time zero,
      endpoint or scoring rules after seeing their values without declaring the
      analysis exploratory.
- [ ] **Run a small untreated long-term smoke test first.** Verify three-year
      integration stability, event definitions, death-threshold behaviour,
      censoring, aggregation and provenance. This is an engineering check, not a
      reported result.
- [ ] **Do the Monte Carlo error calculation.** Choose posterior draws × patients
      so numerical sampling error is small against the endpoint uncertainty that
      would change the scientific reading. Do not default to all 200 × 1000
      patients simply because they exist.
- [ ] **Build a fingerprinted `predict` rung after `emit`.** Write population
      slices in the `sample_index,<param>...` layout `reduce/submit.py` already
      reads, run the C++ model over the justified untreated long-term scenario,
      apply the clinical endpoint code and aggregate to population outcomes.
- [ ] **Fig 5 — locked untreated clinical extrapolation**, predicted vs observed,
      and Results §2.4. Use "validation" only if the comparison contract and
      comparator justify it.
- [ ] **Fig 6 — substantive ensemble use**, and Results §2.5.
- [ ] **Restate the lock and comparison contract in the paper:** what was frozen,
      on what date (2026-06-19 for the existing endpoint lock), what the refit
      honoured, and what was prospectively specified in the new contract.

---

## 6. Submission mechanics

- [ ] Methods preprint to bioRxiv **first**; this paper cites it by DOI.
- [ ] Disclose the companion paper in both cover letters.
- [ ] Neither supplement carries the other's material — elicitation ladder here,
      numerical detail there.
- [ ] Data and code availability: this repo, `qspio-pdac`, `vpop`, and where the
      artifacts live.
