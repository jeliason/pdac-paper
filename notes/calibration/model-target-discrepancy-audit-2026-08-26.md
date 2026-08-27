# Model, target, prior, and discrepancy audit after the repaired short fit

Date: 2026-08-26
Status: diagnostic decision record; audited target repairs implemented and the
full convergence refit pending

## Scope and provenance

This audit interprets the repaired exploratory source-audit fit in
`artifacts/campaign_exploratory_source_audit_2026-08`. The fit used two chains
with 300 post-warmup draws per chain. It had no divergences, maximum R-hat
1.018, minimum ESS 76, and 81/89 posterior-predictive rows inside their central
90% intervals. Hiraoka and Shen include high-Pareto-k rows, so their exact
leave-one-out values remain uncertain; the target tensions described below also
appeared in the previous longer fit and are not treated as isolated short-chain
noise.

The diagnostic bundle is in
`artifacts/campaign_exploratory_source_audit_2026-08/diagnostics/`.

This note supersedes only the MDSC *equality-target disposition* in
[`flagged-row-source-audit-2026-08-26.md`](flagged-row-source-audit-2026-08-26.md).
That audit correctly records Zhang's reported quantity and the weaknesses of
the Liudahl proxy. The present fit now shows that a direct numeric measurement
can still be an invalid equality target for a broader model state. The source
extraction itself is not retracted.

## Executive decision

The fit does not support the conclusion that the PDAC model is generally
wrong. It identifies four more specific problems:

1. The rebuilt MDSC prior is substantially more MDSC-rich than the old prior,
   but prior centering alone cannot explain the remaining Zhang mismatch.
2. The aggregate model species and several experimental marker-defined
   populations are not identical objects. MDSC is the clearest case.
3. Hiraoka and Elyada are directional or population-mismatched evidence; both
   have now been removed from equality calibration and retained for validation.
4. The context discrepancy model is locally indistinguishable from biological
   movement in all ten of its estimable directions. It is absorbing some assay
   and cohort signal, but its allocation against biology is necessarily
   prior-driven.

The immediate remedy is to repair the observation models and add better
state-resolving targets before widening biological priors or changing the QSP
dynamics.

## Posterior decomposition of the four disputed targets

The following values are approximate posterior medians. “Biology” removes the
target-level location discrepancy on the internal log or logit channel; “with
discrepancy” is the fitted posterior-predictive location before comparing it to
the observation.

| Target | Biology | With discrepancy | Observed |
|---|---:|---:|---:|
| Zhang MDSC density | about 7.0 million cells/g | about 4.7 million cells/g | 0.186 million cells/g |
| Hiraoka Treg/CD4 | about 18.6% | about 23.1% | 34.6% |
| Shen PD-1+/CD8 | about 21.8% | about 26.1% | 30.6% |
| Elyada apCAF/CAF | about 15.3% | about 12.6% | 20.9% transcript-positive |

The corresponding posterior-median target corrections are:

| Target | Median gamma | Natural interpretation |
|---|---:|---:|
| MDSC | -0.411 | approximately 0.66-fold positive readout |
| Hiraoka | +0.276 | 1.32-fold fraction odds |
| Shen | +0.236 | 1.27-fold fraction odds |
| apCAF | -0.228 | 0.80-fold fraction odds |

The apCAF correction has the wrong sign for the declared measurement physics:
transcript positivity should place the reported measurement above, not below,
a functional surface-protein-defined model state.

## MDSC: prior problem plus state/target mismatch

### What the prior did

The rebuilt prior centers `k_MDSC_rec` at log 11.499 and `k_MDSC_death` at log
-3.708. The old CSV centers were log 10.463 and log -2.659. Consequently, the
rebuilt prior recruitment/death ratio is about eightfold higher than the old
ratio.

The posterior moves the recruitment/death ratio downward by about 5.7-fold
relative to the rebuilt prior:

- posterior median log `k_MDSC_rec`: 10.362;
- posterior median log `k_MDSC_death`: -3.099;
- posterior ratio remains about 1.4-fold above the old CSV-center ratio.

Thus the rebuilt prior is poorly centered for the Zhang target and causes real
pressure, but it is not an immovable constraint: the fit mostly returns toward
the old MDSC regime. Even after that biological movement and a further 0.66-fold
measurement correction, the posterior prediction remains about 25-fold above
Zhang. A modest prior widening cannot close that gap.

### What the sources measure

Zhang reports recovered, phenotype-specific neutrophil-like MDSCs:
`CD45+ HLA-DR- CD11b+ CD33+ CD14- CD15+`, expressed per wet tissue mass. The
model has one aggregate suppressive-myeloid state, `V_T.MDSC`. It does not
separate PMN-MDSC, M-MDSC, nonsuppressive granulocytes, or recovery loss.

Other human PDAC studies support a much larger tumor-myeloid compartment but
use different gates and denominators. Porembka et al. reported that
`CD15+CD11b+` cells comprised `66.6% +/- 3.2%` of the CD45+ infiltrate in human
pancreatic tumors. Khaled et al. found increased functional granulocytic MDSCs
in fresh pancreatic-cancer tissue but reported a sequentially gated fraction,
not a whole-tissue absolute density. These sources support high suppressive
myeloid abundance without being numerically commensurate with Zhang.

Primary sources:

- Zhang et al. 2017, DOI `10.1080/2162402X.2016.1258504`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC5353902/>.
- Khaled et al. 2014, DOI `10.1155/2014/879897`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC3987936/>.
- Porembka et al. 2012, DOI `10.1158/0008-5472.CAN-11-3837`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC3697836/>.

### MDSC disposition

- Do not keep Zhang as an equality on aggregate `V_T.MDSC`.
- Recenter or relax the rebuilt MDSC recruitment/death prior, but do not widen
  it specifically until it can hit Zhang: that would force an aggregate model
  state to imitate a recovered subtype.
- Use Zhang as recovery-limited, subtype-specific directional evidence in a
  one-sided or interval observation model.
- Use broader human tumor-myeloid measurements to provide the other side of a
  biologically plausible bracket.
- If paper conclusions depend on differential PMN-MDSC versus M-MDSC behavior,
  split the model state. If MDSC supplies only aggregate immunosuppressive
  pressure, the bracketed observation model is sufficient for the paper.

## Hiraoka: replace the equality target

Hiraoka reports a direct mean of `34.6% +/- 10.9%` FOXP3+ cells among CD4+ cells,
but it is not a clean target for the diagnosed resectable population:

- 66/198 patients were pM1;
- half were stage IV and 81% were pT3 or pT4;
- Treg prevalence rises with progression in the same paper;
- FOXP3 and CD4 were measured on adjacent sections;
- the experimental CD4 denominator includes Th0/bystander cells absent from the
  model denominator.

The advanced-disease population pushes the observed fraction upward while the
unmodeled CD4 denominator pushes it downward. Their net effect is unknown, so
Hiraoka is neither a defensible equality nor a clean one-sided bound for the
model population. The positive discrepancy correction is plausibly absorbing
some combination of cohort progression and IHC/denominator differences.

Two better human PDAC sources are available:

1. Pearce et al. characterized localized, treatment-naive PDAC using fresh
   tissue CyTOF. The CyTOF subset was 10 patients from 45 recruited patients and
   reported an activated Treg profile in about 17% of CD4 cells. That value is
   close to the model's approximately 18.6% biological prediction.
2. Heiduk et al. used fresh-tissue multicolor flow cytometry and provides
   patient-level Treg and conventional-CD4 measurements, including a direct
   Tconv:Treg ratio, in approximately 80 tumors. The cohort includes
   neoadjuvant treatment, but treatment-stratified results permit construction
   of an untreated target.

Primary sources:

- Hiraoka et al. 2006, DOI `10.1158/1078-0432.CCR-06-0369`,
  <https://pubmed.ncbi.nlm.nih.gov/17000676/>.
- Pearce et al. 2023, DOI `10.1158/2326-6066.CIR-22-0121`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC10068448/>.
- Heiduk et al. 2023, DOI `10.1158/1078-0432.CCR-23-0258`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC10345964/>.

### Hiraoka disposition

- Remove Hiraoka from equality calibration and retain it as advanced-disease
  validation/context.
- Derive an untreated fresh-tissue Treg:Tconv target from Heiduk if its
  supplementary subgroup data are sufficient.
- Use Pearce as an independent modern corroborating target or held-out check.
- Retain the existing Liudahl absolute Treg-density and Golesworthy CD8:Treg
  information, which already fit without comparable tension.

## Shen: total exhaustion is already correct; state resolution is missing

The executable model already includes both terminally exhausted and progenitor
exhausted CD8 cells in the Shen observable:

```python
CD8_exh_total_T = V_T_CD8_exh + V_T_CD8_pex
CD8_total_T = V_T_CD8 + V_T_CD8_exh + V_T_CD8_pex
```

The prose in
`corpus/baseline_no_treatment/cd8_exhausted_fraction_PDAC_deriv002.yaml`
is stale because it describes only `V_T.CD8_exh`. The code, species list, and
generated aggregate are correct and the prose should be repaired.

The Shen mean is acceptably reproduced. The principal failure is the reported
across-patient SD: its posterior-predictive z-score is about +2.51 and its
Pareto k is about 1.14. The discrepancy model is location-only on the internal
channel, so it cannot independently supply the missing population width.

Fresh human PDAC data can separately constrain the modeled states. Freed-Pastor
et al. evaluated nine tumors with sufficient CD8 TILs and reports patient-level
human PDAC flow-cytometry points for:

- `PD-1+ TCF1-high` progenitor-like CD8 TILs;
- `TIM-3+ TCF1-low` terminally exhausted CD8 TILs;
- `PD-1+ TCF1-low` cells and multiple inhibitory-receptor combinations.

These can map to:

```text
V_T.CD8_pex / CD8_total_T
V_T.CD8_exh / CD8_total_T
V_T.CD8_pex / (V_T.CD8_pex + V_T.CD8_exh)
```

The exact denominator must follow each experimental gate. The conditional Tpex
share is valuable because it constrains state balance without duplicating
Shen's total PD-1+ fraction.

Pearce additionally reports about 71% PD-1+ and 40% PD-1+TIGIT+ among CD8 TILs
in fresh tissue. Their difference from Shen's 30.6% FFPE double-IF estimate is
evidence of assay/context dependence, not a reason to make PD-1 synonymous with
terminal exhaustion.

A newly public five-patient PDAC single-cell/spatial dataset, GSE335452, has an
explicit CD8 Tex annotation. It is suitable for reannotation into TCF7-high
progenitor-like and terminal exhaustion signatures and for held-out checking,
but its sample size and transcript dropout make it a weak population-width
calibration target.

Primary sources:

- Shen et al. 2017, DOI `10.1038/s41598-017-08479-9`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC5552822/>.
- Freed-Pastor et al. 2021, DOI `10.1016/j.ccell.2021.07.007`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC8511341/>.
- Pearce et al. 2023, DOI `10.1158/2326-6066.CIR-22-0121`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC10068448/>.
- GSE335452,
  <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335452>.

### Shen disposition

- Keep Shen as a total PD-1-positive exhausted-state proxy, with both Tpex and
  terminal exhausted cells in the numerator.
- Correct the stale mapping documentation.
- Add separate human PDAC Tpex and terminal-exhaustion targets from
  Freed-Pastor, preferably using the patient points rather than a pooled value.
- Treat Pearce's stronger fresh-flow PD-1/TIGIT measurements as separate
  marker-defined observables or assay-bracketing evidence.
- Diagnose Shen's width only after adding state-resolving targets; do not add a
  private scale discrepancy simply to remove the failed SD row.

## apCAF: the prior is not trapping the fit

`f_apCAF_of_total` has a `Beta(2, 18)` prior:

- prior mean: 10.0%;
- prior median: 8.7%;
- prior central 90% interval: 1.9% to 22.6%.

Its posterior natural-scale median is 23.7%, with a central 90% interval of
9.7% to 46.1%. The posterior moves about +1.76 prior SD and extends well above
the prior 95th percentile. The prior is informative but is not preventing an
upward fit.

The formerly live Elyada target was the real problem. Its 20.9% is pooled
`HLA-DRA+CD74+` transcript coexpression in CAFs from six human PDAC resections,
not the across-patient abundance of functional MHC-II surface-positive apCAFs.
The target file calls it an upper bound, notes that the cells did not
form a separate human cluster, and records that one donor was selectively
fibroblast-enriched. The repaired corpus no longer evaluates it as an equality.

Supplementary Table S11 quantifies how severe that pooling imbalance is. The
six tumor donors contributed 38, 89, 126, 634, 26, and 40 CAFs. The 634 cells
from hT137 include 611 from its selectively enriched fraction and comprise 66.5%
of the 953 tumor-derived CAFs. The cell-count weights have Kish effective donor
count 2.11. A further nine CAFs came from two adjacent-normal samples, producing
the 962-cell denominator used in the paper. Table S11 reports iCAF/myCAF counts
but not HLA-DRA/CD74 positivity by donor. The controlled-access human expression
data therefore remain necessary to reconstruct patient-level apCAF fractions;
the supplement cannot supply a donor mean, median, or width.

There is also an unexplained ten-cell inconsistency inside the supplement:
Table S12 reports 972 total fibroblasts, 963 of them tumor-derived, whereas
Table S11 sums to 962 total and 953 tumor-derived and the main text independently
states 962. This does not materially change the pooling calculation, but it is
another reason not to infer precision from the nominal cell count.

The biological posterior prediction, about 15.3%, already satisfies the
declared 20.9% upper bound. Equality fitting unnecessarily pushes the apCAF
allocation parameter upward. The discrepancy then moves the measurement in the
wrong direction, from roughly 15.3% to 12.6%, suggesting context-effect
spillover rather than a learned transcript-to-protein conversion.

Protein-level evidence supports low-frequency apCAFs but does not yet provide a
clean numeric untreated-PDAC lower target. PanIN imaging mass cytometry reports
only 0.08%--1.39% dual CD74+HLA-DR+ CAFs, but premalignant PanIN is not the
diagnosed PDAC population. A recent human PDAC study reports much larger CD74
fractions after fibroblast culture, which is not an in-vivo composition target.
Neither should be substituted as a new equality.

Primary sources:

- Elyada et al. 2019, DOI `10.1158/2159-8290.CD-19-0094`,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC6727976/>.
- PanIN spatial/protein analysis,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC11409191/>.
- Ex-vivo human PDAC CAF analysis,
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC12170909/>.

### apCAF disposition

- Keep the existing biological prior initially.
- Keep Elyada as posterior-predictive validation only: report whether the fitted
  functional apCAF fraction lies below the pooled 20.9% transcript-positive
  fraction, without assigning it an equality likelihood or an invented width.
- Do not treat six equally weighted patients or 962 independent cells as the
  uncertainty behind that bound. The observed pooling weights have effective
  donor count 2.11, and donor-specific marker positivity is unavailable.
- Do not invent a protein-level lower bound from qualitative Ogawa language.
- Use PanIN and cultured-CAF measurements as contextual validation only.
- Refit before deciding whether the apCAF allocation prior needs recentering or
  a wider lower tail.

## Are the discrepancy terms absorbing nonbiological signal?

Yes, but the present fit cannot cleanly distinguish appropriate assay
correction from inappropriate absorption of cohort, mapping, or structural
model error.

The intended context correction has 14 coefficients but observed calibration
effect rank 10. More importantly, the basis audit reports overlap cosine 1.0
for all ten estimable discrepancy directions. Locally, every estimable
discrepancy movement lies inside the biological sensitivity span. Therefore:

- the likelihood cannot uniquely allocate these row shifts between biology and
  discrepancy;
- individual `alpha_gamma` coefficients are not separately interpretable;
- a zero correction for a reference-coded target is imposed by coding and is
  not evidence that its assay is unbiased;
- posterior pairwise correlations with named parameters can be modest even
  though reduced combinations are exactly confounded.

The target-level corrections nevertheless give useful diagnostic evidence:

- MDSC's negative correction has plausible recovery-loss direction but is far
  too small to reconcile the aggregate state with Zhang.
- Hiraoka's positive correction plausibly carries cohort progression and/or
  assay/denominator mismatch rather than a transportable IHC bias.
- Shen's positive correction modestly improves the mean but cannot repair its
  population width.
- apCAF's negative correction contradicts the declared transcript-above-protein
  ordering. MDSC and apCAF share `dissociated_cells` and `fresh` context fields,
  so the severe MDSC residual can pull shared effects negative and spill into
  apCAF. This is a concrete hypothesis to test, not a causally identified
  effect.

The global biological-width shift `s` has posterior median about -0.03 with a
central 90% interval of approximately -0.17 to +0.10. There is no evidence of a
large corpus-wide width inflation. The model contains no assay-specific scale
correction, so the Shen SD mismatch has not disappeared into a private
measurement-width term.

## Required assessment matrix

Observation-model repair precedes this matrix. Running it against known-invalid
equalities would only measure how priors distribute their errors.

### Fits

1. Repaired targets with `gamma = 0`.
2. Repaired targets with current `tau_gamma = 0.29`.
3. Repaired targets with `tau_gamma = 0.145`.
4. Repaired targets with `tau_gamma = 0.58`.
5. Leave-one-source-out fits for the MDSC bracket, the Hiraoka replacement, and
   Shen/Freed-Pastor CD8-state targets; assess Elyada outside the likelihood as
   posterior-predictive validation.

### Quantities to compare

- posterior predictive checks and Pareto k by row;
- Wasserstein movement of biological population centers and widths;
- target-level gamma posterior, sign, and natural-scale magnitude;
- posterior dependence between target gamma, the target's biological predictor,
  and relevant biological parameter combinations;
- held-out prediction by source and assay modality;
- whether context effects learned from other targets predict the direction of a
  withheld target's measurement bias;
- stability of paper-facing treatment predictions across discrepancy scales and
  leave-one-source-out fits.

### Structural recovery test

Simulate datasets with known biological centers, known context corrections, and
the current target/context incidence pattern. Refit the complete hierarchy and
measure recovery of biology, target gamma, and treatment predictions. This is
the only direct way to quantify how much of the apparent assay correction the
current design can recover rather than exchange with biology.

## Implementation order

1. Keep Elyada apCAF outside the likelihood as validation-only; do not add
   one-sided likelihood machinery to VPop solely for this target.
2. Replace Zhang aggregate-MDSC equality with a subtype/recovery-aware bracket.
3. Keep Hiraoka outside baseline equality calibration and use the localized
   Pearce target; retain Hiraoka as validation/context.
4. Correct the Shen target documentation and encode Freed-Pastor Tpex and
   terminal-exhaustion observables.
5. Rebuild and run the full 4 x (1000 warmup + 1000 retained) convergence fit,
   followed by the discrepancy sensitivity/ablation matrix if needed.
6. Revisit MDSC and apCAF priors only after the repaired observation models have
   been fitted.

## Paper-facing conclusion

The current evidence does not warrant redesigning the full PDAC model before
the paper. It does warrant repairing the MDSC, Hiraoka, Shen-state, and apCAF
observation layer. MDSC subtype resolution becomes a model-development task
only if paper conclusions depend on subtype-specific mechanisms. Otherwise,
the scientifically defensible paper model is the existing aggregate biology
calibrated against directional/bracketed evidence, with the discrepancy-scale
and source-ablation sensitivity results reported explicitly.
