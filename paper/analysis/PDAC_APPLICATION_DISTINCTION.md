# PDAC application contribution and baseline mechanism review

Reviewed 17 November 2026 against the current local manuscripts. This review
identifies the shared analyses, the application-specific contributions, and
the first checks of Chase's baseline diagnosis-fraction question. The fraction
examined here is progenitor-exhausted CD8 divided by total CD8 at diagnosis.

The first diagnostic supports a low-CD8 baseline and relative-growth
interpretation of the association. It does not support describing the high
progenitor-fraction patients as having a larger absolute progenitor reservoir.

## Comparison with the methods manuscript

Sources are `../bayes-vpop-paper/manuscript/main.tex`, its `supporting.tex`, and
this repository's `paper/main.tex` and `paper/supplement.tex`.

| Topic | Methods manuscript | PDAC application implication |
| --- | --- | --- |
| Calibration evidence and fit | Describes the PDAC calibration summaries and reports predictive coverage of fitted data | Shared support for the analysis, rather than the principal contribution |
| Patient variation and population uncertainty | Uses patient quantiles and their posterior intervals, including a baseline collagen illustration | Preserve the distinction in definitions, with biological interpretation receiving the emphasis |
| Sampling and output diagnostics | Reports independent-run agreement, mixing limitations, and output stability | Keep enough information to interpret the application and direct detailed inference evaluation to the methods study |
| Added nivolumab CD8/Treg contrast | Supporting methods use the paired log2 contrast as an output diagnostic | The existence of this contrast alone is shared. The mechanistic interpretation and treatment-component analysis supply the application contribution |
| PDAC mechanism extensions | Refers model structure and biological interpretation to the companion manuscript | The CAF/collagen, cDC, exhaustion, and vaccine mechanisms are distinct application content |
| Baseline phenotype associations | Does not present the seven-phenotype association and adjustment analysis | A distinct application question that needs composition and growth explanations |
| Longitudinal Cy and GVAX decomposition | Does not present the stratified trajectories or Cy-only comparison | A distinct application analysis that separates early Treg effects from later CD8 remodeling |
| Independent Sivakumar comparison | Does not present the independent macrophage and cross-cell covariance assessment | A distinct test of transfer and a source of biological refinement priorities |

The application should lead with its mechanism extensions, treatment-induced
immune remodeling, baseline phenotype interpretation, and independent-cohort
assessment. Calibration fit and numerical diagnostics establish the basis for
those findings.

## First population-wide diagnostic

Reproduce with:

```sh
.venv/bin/python paper/analysis/baseline_pex_mechanism.py
```

The analysis reuses 26,168 complete patient assignments in 100 posterior
populations. Correlations are calculated within each population. Values below
are the median and 5th–95th percentile range of those correlations across the
populations. The adjustment is partial rank correlation, rather than a causal
effect estimate or the seven-variable regression coefficient in the manuscript.

| Check | Median correlation | 90% range across populations |
| --- | ---: | ---: |
| Baseline progenitor-exhausted CD8 fraction versus log2 CD8/Treg contrast | +0.484 | +0.229 to +0.643 |
| Same association adjusted for baseline total CD8 fraction | +0.119 | −0.031 to +0.270 |
| Same association adjusted for baseline total CD8 and Treg fractions | +0.118 | −0.032 to +0.265 |
| Baseline progenitor-exhausted CD8 fraction versus baseline total CD8 fraction | −0.836 | −0.931 to −0.450 |
| Baseline progenitor-exhausted CD8 fraction versus log2 CD8-fraction contrast | +0.599 | +0.274 to +0.734 |
| Baseline progenitor-exhausted CD8 fraction versus the absolute CD8-fraction difference | −0.414 | −0.685 to −0.067 |
| Baseline progenitor count divided by all nucleated cells versus log2 CD8/Treg contrast | −0.395 | −0.607 to −0.101 |

Removing repeated parameter vectors gives essentially the same pattern. The
adjusted median correlation is +0.120 after baseline CD8 adjustment, and the
absolute CD8-fraction difference has median correlation −0.415.

Thus, high progenitor fraction identifies a smaller baseline CD8 compartment.
These patients show greater relative change but a smaller increase in CD8
fraction on the absolute scale. The fraction among all nucleated cells also
changes the direction of the association. These complementary readouts should
be shown together when interpreting the baseline phenotype.

## Cell counts and available niche space

The existing 60-patient trajectory subset from posterior population 60 permits
an examination of absolute cell counts. It was selected previously for the
longitudinal figures, before this diagnostic. No new patients were selected.
The reconstructed baseline progenitor fractions agree with the released
endpoints to a maximum relative difference of 0.00394%.

Within this subset, baseline progenitor-exhausted fraction is associated with:

| Quantity | Spearman correlation |
| --- | ---: |
| Baseline absolute progenitor count | −0.592 |
| Baseline absolute total CD8 count | −0.875 |
| Baseline absolute functional CD8 count | −0.879 |
| Available progenitor-niche fraction | +0.923 |
| Functional-CD8 renewal saturation gate | +0.943 |
| Absolute day-21 total-CD8 increment under GVAX plus Cy versus untreated | −0.808 |

The available progenitor-niche fraction is
`1 − P/(rho_pex_max × tumor_volume + 1 cell)`. The functional-CD8 renewal
gate is `1/(1 + E/(rho_CD8_max × tumor_volume + 1 cell))`. The latter describes
saturating renewal, not a hard CD8 carrying capacity. The two gates act on
different processes: the first limits exhaustion inflow into the progenitor
reservoir, and the second scales local functional-CD8 proliferation.

More available niche space accompanies a larger relative treatment contrast
in this subset (rho +0.647), as does a larger renewal gate (rho +0.684).
The actual progenitor count instead has a negative association with relative
remodeling (rho −0.494). This identifies a growth and composition hypothesis
for a direct counterfactual test. These 60-patient results describe one
posterior population, separately from the population-wide summaries above.

## Proposed manuscript interpretation

The following is draft wording for review, not an applied manuscript edit:

> The association between baseline progenitor-exhausted CD8 fraction and
> relative CD8/Treg remodeling weakened after accounting for baseline CD8
> abundance. Higher progenitor-exhausted fractions marked CD8-poor baseline
> states and were associated with smaller absolute increases in CD8 fraction,
> despite larger fold changes. In the representative trajectory population,
> these states also had lower progenitor-niche occupancy and less saturated
> local CD8 renewal. Together, these findings motivate testing how baseline
> abundance and density-dependent renewal shape relative immune remodeling.

The current manuscript's seven-phenotype regression does not adjust directly
for total baseline CD8 abundance. Its adjusted coefficient therefore answers
a different question and should not be used to claim that baseline abundance
has been accounted for.

## Initial mechanistic experiment proposal

Update 19 November 2026: the fixed-baseline pilot is complete. See
`PEX_COUNTERFACTUAL_REVIEW.md` for its results. The implemented niche
intervention halves or doubles unused space rather than total density
capacity, which preserves a nonnegative initial inflow gate.

Run paired post-diagnosis perturbations of `rho_CD8_max` and `rho_pex_max`,
initially in the existing 60-patient subset. Use half and twice each patient's
original value, with one parameter changed at a time. Preserve the same
diagnosis state and apply each perturbation to all compared arms. Perturbations
before diagnosis would also change baseline composition and eligibility,
answering a different question.

Track absolute functional, progenitor, terminal, and total CD8 counts, Treg
counts, their fractions, niche occupancy, and both absolute and log2 treatment
contrasts. The existing Cy-only comparison can distinguish the GVAX increment
from the combined regimen. Perturbing `k_CD8_T_vac_pro` provides a useful
follow-up test of the vaccine-dependent local-renewal route.

A posterior-wide confirmation should follow a successful pilot. If the effect
is driven by renewal saturation and scale choice, center the biological result
on this model mechanism. If the progenitor niche contributes independently,
quantify that contribution. A stromal perturbation study would then provide a
second mechanism result focused on the largest PDAC-specific model extension.

## Review outputs

- `baseline_pex_mechanism_population_checks.csv` contains the per-population estimates.
- `baseline_pex_mechanism_subset.csv` contains paired cell-count and gate diagnostics.
- `baseline_pex_mechanism_summary.json` records summaries and input hashes.
- `baseline_pex_mechanism_diagnostics.png` visualizes the principal checks.
