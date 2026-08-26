# Calibration-target audit for the exploratory diagnosed fit

Date: 2026-08-24
Jansen disposition reconciled: 2026-08-26
Fit: `artifacts/campaign_exploratory_diagnosed_2026-08`
Scope: high-tension held-in targets only; no QSP simulations or refit were run.

## Bottom line

Do not spend the next run on longer warmup yet. Several of the largest posterior-
predictive discrepancies are caused, or plausibly amplified, by how the literature
targets were constructed. The target set should be repaired first, the fixed
calibration problem rebuilt, and only then should sampler duration and basis size be
revisited.

The most important changes are:

1. Remove the Liu CD8 dispersion row from calibration. The paper labels `6.25` as
   an SE, while the corpus calls it an SD; neither interpretation is compatible
   with the same table's `n = 92`, mean `16.07`, and range `0--95`.
2. Stop fitting phenotype strata as independent realizations of one unstratified
   model population. The source papers do not report pooled Herremans or Sierzega
   distributions, so do not synthesize them: preserve those YAMLs under `excluded/`.
   Jansen is different: its two disjoint DOG1 strata have nearly identical means,
   so retain both directly reported means and their source SEMs as evidence about
   one common population. The SEMs are fitted as `stat: se`, not converted into
   patient SDs. DOG1 remains source-level stratification rather than modeled biology.
3. Exclude Golesworthy absolute CD8 because its within-10-micrometre spatial
   numerator is not total tumour CD8 over `V_T`; retain its per-core CD8:FOXP3
   ratio. Do not add a singleton discrepancy factor solely to rescue the absolute
   target.
4. Fit the directly reported stromal median, not the reported sample extrema.
5. Fit Xu's directly reported tumour collagen area fraction to `phi_collagen`;
   remove the normal-pancreas fold-change bridge.
6. Retain the Li post-treatment M1:M2 quantiles calculated from the digitized
   individual-level observations; do not interpret the isolated Q3 miss as a
   missing mechanism.
7. Exclude Liudahl total-TIL density and the Li lymphoid-aggregate Treg mean,
   re-encode Liudahl's directly reported Th0 quartiles without summing marginal
   subtype quantiles, and replace the Liudahl neutrophil/eosinophil MDSC proxy
   with Zhang's phenotype-defined absolute human PDAC nMDSC measurement.

These changes address the target model. They do not assert that the biological QSP
model is correct.

## Decision table

| Target family | Audit finding | Recommended action before the next fit |
| --- | --- | --- |
| Liu 2015 intratumoral CD8 | Definite corpus/source mismatch, plus an internally inconsistent published summary | Move the documented target under `excluded/` pending clarification of the dispersion and microscope field area |
| Jansen 2021 CD8, DOG1-negative/positive | Disjoint patient strata from one study have nearly identical means; Table 4 omits a dispersion legend, but its complete numerical pattern identifies each `+/-` as an SEM | Retain both directly reported means (`227.7`, `n = 368`; `220.1`, `n = 76`) and fit `15.0` and `33.0` as `stat: se`. Do not convert either SEM to an inferred patient SD and do not synthesize a pooled target |
| Golesworthy 2022 absolute CD8 | Direct mean and SD, but “intratumoral” includes only cells within 10 micrometres of tumour-cluster edges and normalizes them by tumour-cluster area | Exclude the absolute target because the model has no corresponding spatial numerator; retain the directly reported per-core CD8:FOXP3 ratio |
| Absolute tumour CD8 as a family | Jansen and Golesworthy have nearly identical CVs but differ by an approximately 5.6-fold scale under different spatial counting rules | Fit both directly reported Jansen stratum means and SEMs; exclude Golesworthy and Liu absolute CD8. The SEM rows constrain estimator spread and are not patient-width SD rows |
| Herremans 2023 tumour IL-10 | Two machine-learned inflammatory phenotypes from the same 59 patients are separate likelihood blocks; pooling would not repair the fragile conversion from total homogenate pg/mg protein to free interstitial nM | Exclude both phenotype-specific targets; retain them under `excluded/` as source evidence |
| Sierzega 2016 circulating CD8 | NLR strata are mutually exclusive components of one cohort and NLR selection is biologically related to lymphocyte count; the paper does not report overall absolute-CD8 quartiles | Replace both conditional targets with one explicitly synthesized n=54 mixture target reconstructed from the reported subgroup quartiles and sample sizes |
| Bengtsson 2026 stromal fraction | Only median and range are reported; current min/max likelihood rows are unstable extreme order statistics and dominate influence | Keep the directly reported median `66.1%`; treat `27.8--99.9%` as a range check, not two fitted rows |
| Xu 2017 collagen | The paper directly defines collagen pixel density as `A_collagen/A_total` and reports tumour `20.85 +/- 4.50` percentage points | Fit `phi_collagen` directly to mean `0.2085`, SD `0.0450`; remove the biochemical normal-pancreas reference |
| Li 2022 GVAX+nivolumab M1:M2 | Ten digitized individual-level observations are visibly heterogeneous; selected ROIs surround treatment-induced lymphoid aggregates | Retain Q1, median, and Q3 as empirical summaries. Treat the Q3 PPC miss as tentative evidence, not a reason to exclude the target |
| Liudahl 2021 total TIL | Sum of separately reported marginal subtype quantiles; no unique modeled species is identified by the aggregate | Exclude from calibration and retain as a documented derived check |
| Liudahl 2021 conventional helper density | Old target summed marginal Th0/Th1/Th2/Th17 quantiles, which are not quantiles of the patient-level sum | Fit the directly printed Th0 Q1/median/Q3 (`34/77/134 cells/mm2`) with an explicit `0.875` aggregate-helper-to-Th0 observation fraction |
| Liudahl 2021 neutrophil/eosinophil density | Phenotype is not MDSC-specific and is only an approximate upper bound, but the old likelihood fitted it as an equality | Exclude the proxy; replace it with Zhang 2017 absolute CD45+ HLA-DR- CD11b+ CD33+ CD14- CD15+ nMDSCs per gram of human PDAC tissue |
| Li 2022 lymphoid-aggregate Treg mean | Spatially selected tertiary-lymphoid niche is not represented by the bulk tumour compartment; the same species remains constrained by non-LA and baseline Treg targets | Exclude the LA-specific mean; retain the non-LA Treg target |

## Source and likelihood findings

### 1. Liu is not a simple SD-to-SE correction

Table 2 explicitly labels its columns `Mean`, `SE`, `Median`, and `Range`, and its
footnote defines SE as standard error. The corpus instead declares `6.25` to be an
SD and builds a lognormal population from it. The source is
[Liu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11029368/).

Blindly changing the field to `se` would still be wrong. For a nonnegative sample
of 92 patients with mean 16.07 and observed range 0--95:

- the largest possible sample SD is approximately 35.81, so the largest possible
  conventional SE is approximately 3.73; and
- merely including one observation at 95 requires an SD of at least approximately
  8.32 when the remaining observations are arranged to minimize variance.

Thus `6.25` cannot be either the patient-level SD or the conventional SE of the
same summary. It may reflect a reporting error or a different level of variation,
such as field-level rather than patient-level variability. The current PPC failure
of all three Liu rows therefore cannot be interpreted as evidence that the QSP CD8
biology is wrong.

The HPF-to-area conversion adds a second unreported assumption: the study specifies
400x fields but not the microscope field number. The current `0.2375 mm2/HPF` is a
reasonable convention, not a value measured in the study.

### 2. The absolute CD8 studies do not share one experimental denominator

The current observable is one whole-tumour `CD8_total / V_T` projection for all
four target files, but the sources sampled different objects:

- Golesworthy normalized immune cells to the total area of tumour clusters in TMA
  cores and reported `40.5 +/- 50.9 cells/mm2` for HR/MMR-intact cases
  ([primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9082359/)).
- Liu manually counted selected intratumoral 400x HPFs and reported results per HPF.
- Jansen used digital analysis of 0.6-mm TMA cores and reported DOG1-stratified
  means near 220--228 cells/mm2
  ([primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8344676/)).

These are not technical replicates of one measurement. The campaign does already
fit multiplicative intercept and slope corrections by quantity kind and assay, so
the comparison is not naively assay-exchangeable. In the exploratory posterior the
correction is being used strongly for Liu and materially for Jansen. It is not,
however, study- or denominator-specific, so it cannot be assumed to eliminate the
difference between whole tissue area and selected tumour-cluster area.

The companion methods paper clarifies that Jansen's CD8 analysis divided all CD8+
cells in each 0.6-mm TMA tissue spot by the measured area of that complete spot. By
contrast, Golesworthy called cells intratumoral only when they were within 10
micrometres of a PanCK-defined tumour-cluster edge, then normalized those selected
cells by tumour-cluster area. Golesworthy also used multiplex chromogenic IHC, not
the multiplex immunofluorescence stated in the old target metadata.

The numerical disagreement is almost a pure scale transformation. The two Jansen
strata give an audit-only weighted centre of `226.4 cells/mm2`; their `+/-` values
are SEMs and each corresponds to an implied SD of approximately `287.7 cells/mm2`.
Relative to Golesworthy's directly reported `40.5 +/- 50.9`, the mean differs by
`5.59x`, the SD by `5.65x`, and the CVs are nearly identical (`1.271` versus
`1.257`). This pattern points to measurement definition rather than a missing PDAC
mechanism.

The existing discrepancy layer can absorb part of a multiplicative scale difference,
but it is indexed by quantity kind and assay rather than by this spatial numerator.
A Golesworthy-specific denominator term would be supported by only this target and
would learn its correction almost entirely from the conflict it is meant to explain.
The lean choice is therefore to exclude Golesworthy absolute CD8 while retaining its
directly reported per-core CD8:FOXP3 ratio. Both non-overlapping Jansen stromal
strata remain whole-tissue anchors for the common unconditioned population, with
their means and SEMs represented as distinct reported statistics.

Jansen Table 4 does not print a dispersion legend, but the complete table identifies
the `+/-` values as SEMs: within each DOG1 partition, `width * sqrt(n)` is essentially
constant. In the stromal PDAC rows, `15*sqrt(368) = 287.7` and
`33*sqrt(76) = 287.7`; the four tumour-cell DOG1 rows independently show the same
pattern. Fit `15.0` and `33.0` directly as `stat: se`: the population model predicts
the expected sample SD divided by `sqrt(n)` for each stratum. Do not promote their
derived patient SDs to fitted `stat: sd` rows, and do not fit the algebraic weighted
mean `226.4 cells/mm2`, because none of those derived statistics is reported by the
source. The two directly reported means and the two source SEMs are eligible.

### 3. Phenotype strata require case-by-case treatment

The campaign has `tau_eta = 0`, so its study-effect layer is off. Herremans,
Sierzega, and Jansen subgroup cohorts therefore enter as separate population blocks,
while the model has no inflammatory-subtype, NLR, or DOG1 conditioning variable.
That alone is not a reason to discard a stratum. Jansen's groups are disjoint patient
samples with concordant centres, so both means add evidence about the same
unconditioned centre. Herremans and Sierzega differ because their selection variables
define biologically different distributions and the sources do not report an overall
distribution.

For Herremans, the two groups were themselves learned by clustering 41 inflammatory
proteins from the same 59 untreated tumours. They are components of the reported
cohort, not two independent estimates of an undifferentiated PDAC population
([primary study](https://pubmed.ncbi.nlm.nih.gov/37391359/)). The Zotero attachment
contains the subgroup boxplots but no overall IL-10 distribution; the supplementary
file is not attached. A reconstructed pooled distribution would therefore consist
of inferred statistics and, unlike Sierzega, would still have a poor measurement-to-
model mapping. Retain both subgroup boxplots as documented source evidence under
`excluded/`. Approximate pooling would repair the phenotype conditioning but not the
more consequential mismatch between total homogenate IL-10 per mg protein and the
model's free interstitial IL-10 state.

The archived IL-10 metadata also contain stale statements: they describe a fixed
`10 mg/mL` protein conversion and say the groups are combined, whereas their code
fixes the midpoint of `50--100 mg/mL` (`75 mg/mL`) and derives each subgroup
separately. That documentation should be corrected if the target is ever rebuilt.
More importantly,
the paper measures total homogenate IL-10 per mg extracted protein while the model
state is free interstitial IL-10. The inferred total:free ratio is a legitimate
observation-model idea, but it should not be described as identified until a
post-repair fit demonstrates that it is not trading almost freely against QSP IL-10.

For Sierzega, the strata partition 54 preoperative patients into NLR <5 (`n = 39`)
and NLR >=5 (`n = 15`). The study's purpose is precisely to show immune-population
rearrangement across NLR strata ([primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5306070/)).
Because lymphocyte count contributes to NLR, the lower circulating-CD8 distribution
in the NLR-high group is expected selection structure. Table 3 reports only the two
stratum-specific medians and IQRs: `421 (299--717)` and `244 (158--319) cells/uL`.
It does not report a full-cohort absolute-CD8 distribution. We nevertheless retain
the cohort through an explicitly synthesized mixture target: each stratum is
represented by a two-piece lognormal that exactly matches its reported Q1, median,
and Q3, and the two CDFs are mixed with weights `39/54` and `15/54`. Deterministic
inversion gives pooled Q1/median/Q3 values of `247.74/357.06/582.21 cells/uL`.
These are assumption-dependent reconstructed statistics, not values printed in the
paper. They replace rather than supplement the two subgroup likelihood blocks. The
current high-NLR PPC tension should not motivate a new circulating-CD8 mechanism.

The local Zotero library also contains two possible circulating-CD8 alternatives,
but neither is a drop-in replacement. Xu et al. 2014 directly report an overall
preoperative `CD3+CD8+` percentage of `22.93 +/- 8.52%` in 160 resectable PDAC
patients, not an absolute count. Tulyte et al. 2023 report baseline absolute
`CD3+CD8+` means and SDs of `425.29 +/- 174.88 cells/uL` (`n = 26`) and
`446.36 +/- 328.40 cells/uL` (`n = 21`), but in advanced PDAC groups subsequently
assigned different chemotherapy regimens. The former requires a different model
observable and the latter is the wrong disease setting; neither justifies silently
replacing Sierzega.

### 4. The stromal tails are synthetic targets

Bengtsson reports a median TSP of 66.1% and a sample range of 27.8--99.9% in 142
resected tumours. The paper does not report an IQR or SD
([primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12861185/)). The current
campaign ignores the YAML's legacy `distribution_code` and inferred beta interval;
the three live rows are the directly reported median, minimum, and maximum.

The problem is therefore not that inferred beta statistics reached the fit. It is
that sample extrema are unstable likelihood targets whose expected values depend
strongly on cohort size and tail form. This explains why the minimum has high PPC
tension and why the maximum is the most unstable PSIS-LOO row. Retain the median;
keep the reported range as source metadata rather than likelihood rows.

The median itself still carries TMA sampling and CA19-9 segmentation assumptions,
so it remains a useful but assay-specific target rather than a literal whole-tumour
volume measurement.

### 5. The collagen target should use the reported tumour fraction directly

Xu defines collagen pixel density as `A_collagen/A_total` on binary multiphoton
images and reports normal `2.09 +/- 0.26` and ductal adenocarcinoma
`20.85 +/- 4.50` in eight specimens. Those values are necessarily percentage
points because the defined ratio is bounded by one. The study was designed to
classify pancreatic neck margins, so spatial representativeness remains a limitation
([primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5496940/)).

The model already emits the tumour collagen fraction `phi_collagen`. The direct
observation model is therefore tumour mean `0.2085` and SD `0.0450`, with 2D
collagen-positive area treated as an estimate of 3D scaffold-equivalent volume
fraction. This removes the previous biochemical normal-pancreas reference, dry-
weight conversion, tissue-density constant, and tumour-to-normal ratio. No paired
covariance is needed because the normal arm is no longer part of the fitted target.

### 6. The Li M1:M2 upper tail is not evidence for a missing mechanism

The ten digitized non-LA values are approximately
`[0.1, 0.1, 0.2, 0.2, 0.3, 0.3, 0.3, 2.0, 2.1, 4.0]`. A single lognormal cannot
represent that empirical shape. Values near 0.1--0.2 are also close to the reading
resolution of a plot with a 0--8 axis.

The source selected at least three post-treatment ROIs per tumour, each containing
a treatment-induced lymphoid aggregate, and then divided those ROIs into LA and
surrounding non-LA regions. Non-LA is therefore not an unbiased random sample of the
whole tumour, even though it is the closer of the two regions to the model's bulk
compartment. The analytic cohort was also selected from survival tails. These
details are described in [Li et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9669212/).

The posterior covers Q1 and the median; only Q3 is outside the 90% PPC interval.
That pattern is consistent with the fragile two-to-four-ratio subgroup, not strong
evidence for an omitted macrophage-polarization mechanism. The quantiles are valid
empirical summaries of digitized individual-level observations; they are not the
kind of synthetic statistics reconstructed from incomplete group summaries that
this audit rejects. Their provenance labels should be corrected separately.

### 7. The two Liudahl proxy targets can be replaced without inventing data

Liudahl Supplementary Table S5 prints Th0, Th1, Th2, and Th17 medians and IQRs
separately. The old helper target added the four medians and the four quartile
endpoints. Those sums are not the median or quartiles of the patient-level sum
unless the unreported joint ranks align. The repaired target instead fits the
direct Th0 row, `77 (34--134) cells/mm2`, and maps the model's aggregate
conventional-helper pool to the marker-defined Th0 subset with the declared median
fraction `77 / (77 + 3 + 7 + 1) = 0.875`. This preserves direct reported statistics
while making the phenotype bridge visible in the observation model.

The old MDSC target was more consequential: Liudahl reports a combined
neutrophil/eosinophil mIHC phenotype, not MDSCs. That quantity is at most a useful
upper-bound proxy for PMN-MDSCs, so fitting all three printed quantiles as equalities
was not defensible. Zhang et al. directly counted `CD45+ HLA-DR- CD11b+ CD33+
CD14- CD15+` nMDSCs in fresh human PDAC digests and reported `18.62 x 10^4/g`
with SEM `3.27 x 10^4/g` in ten tumors
([primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5353902/)). The model's
single MDSC state is mapped to this granulocytic population because Zhang found
nMDSCs, but not mMDSCs, significantly expanded in PDAC tissue. Khaled et al.
independently found the same granulocytic predominance with a closely matching
HLA-DR-negative phenotype in seven untreated pancreatic-cancer tissues
([primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3987936/)).

The Zhang measurement is still not perfect: digestion recovery can lower cells/g,
the cohort is small, and the model cannot represent a separate monocytic minority.
It is nevertheless a direct phenotype-specific absolute tissue measurement, not a
surrogate equality. The old Liudahl file remains under `excluded/` as a concrete
use case for future one-sided/censored likelihood support in VPop.

## Proposed lean calibration set after repair

For the affected quantities, the next fit should use:

- tumour CD8 absolute density: both directly reported Jansen DOG1-stratum means and
  their SEMs as whole-tissue anchors; encode the latter as `stat: se`, not inferred
  patient-width `stat: sd` rows;
- tumour CD8 relative composition: retain the Golesworthy CD8:Treg ratio;
- circulating CD8: one n=54 Sierzega target synthesized deterministically from the
  two exhaustive NLR-stratum summaries; keep the original subgroup targets under
  `excluded/` as provenance and do not fit them separately;
- tumour IL-10: no fitted target from Herremans; keep both learned phenotypes under
  `excluded/`, including the total-homogenate to free-interstitial mapping caveat;
- stromal fraction: Bengtsson median only;
- collagen: direct Xu tumour fraction, mean `0.2085`, SD `0.0450`;
- post-GVAX+nivolumab M1:M2: retain the three empirical quantiles.
- conventional helper density: fit Liudahl's direct Th0 quartiles with the declared
  aggregate-helper observation fraction; do not sum marginal subtype quantiles;
- tumour MDSC density: fit Zhang's directly reported nMDSC mean and SEM per gram;
  retain Liudahl neutrophil/eosinophil density only as excluded upper-bound evidence;
- total TIL and lymphoid-aggregate Treg: exclude; neither is the only constraint on
  a modeled species, and the latter's spatial niche is outside the bulk observable.

Golesworthy absolute CD8, Liu absolute CD8, stromal extrema, the original Sierzega
strata, and the Herremans strata should remain in the repository under `excluded/`
as documented source evidence rather than disappear. One pooled Sierzega target is
live. Both Jansen means and both `stat: se` rows remain live; the SEMs are not
converted to patient-width SDs.

## Next computational step

Implement the target-only edits, rebuild the corpus/problem/basis artifacts, and run
one short diagnostic fit with the current sampler. No new QSP simulations should be
required if the observable set and scenario/time grid are unchanged. After that fit:

1. check whether the large center movements, especially `f_stroma_max`, persist;
2. rerun PPCs on the repaired calibration set;
3. only then decide whether the center/width basis needs expansion; and
4. increase warmup/draws for the production fit after the target model is stable.
