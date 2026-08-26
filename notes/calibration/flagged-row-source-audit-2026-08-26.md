# Flagged-row source audit: Liudahl helper/MDSC and one-sided evidence

Date: 2026-08-26

## Dispositions

- `total_til_density_PDAC_deriv001.yaml` remains under `excluded/`. It sums
  marginal immune-subtype quantiles and constrains no unique model species.
- `treg_fraction_gvax_nivo_d21_PDAC_deriv001.yaml` remains under `excluded/`.
  Its lymphoid-aggregate region is a selected immune niche absent from the bulk
  tumor observable; non-LA and baseline Treg targets still constrain Treg.
- `th0_density_baseline_PDAC_deriv001.yaml` is live. It fits Liudahl's direct
  Th0 Q1/median/Q3 (`34/77/134 cells/mm2`) rather than the invalid sum of
  separately reported Th0/Th1/Th2/Th17 marginal quantiles. The observable maps
  aggregate conventional helper cells to Th0 with a declared fixed fraction
  `77/(77+3+7+1) = 0.875`.
- `mdsc_density_baseline_zhang2017.yaml` is live. It fits Zhang's direct human
  PDAC nMDSC mean and SEM (`18.62e4 +/- 3.27e4 cells/g`, `n=10`) for the
  `CD45+ HLA-DR- CD11b+ CD33+ CD14- CD15+` phenotype. The old Liudahl combined
  neutrophil/eosinophil proxy remains excluded.

## MDSC source choice

Zhang et al. 2017 is the strongest available numeric match for this model because
it reports an absolute phenotype-specific count per wet tissue mass. Its Figure 2F
calculation is `(gated frequency x recovered tissue-infiltrating immune cells) /
tissue mass`. The observable therefore compares `V_T.MDSC / V_T` with cells/g
through an explicit `1.0 g/mL` wet-tissue-density conversion.

Khaled et al. 2014 is useful independent support but a weaker numeric target. Its
untreated surgical tissue cohort is only `n=7`, and the reported `11.1%` median
(`0.5--72.3%` range) is a sequentially gated flow-cytometry percentage rather than
an absolute whole-tissue fraction. It supports granulocytic predominance but is not
included as a second equality row.

Primary sources:

- Zhang et al., *OncoImmunology* 2017, DOI
  `10.1080/2162402X.2016.1258504`.
- Khaled et al., *Journal of Immunology Research* 2014, DOI
  `10.1155/2014/879897`.
- Liudahl et al., *Cancer Discovery* 2021, DOI
  `10.1158/2159-8290.CD-20-0841`.

## VPop one-sided/censored likelihood assessment

This is a generally useful VPop feature, not an MDSC-specific patch. Current
`StatKind` and row evaluators support equality observations for quantiles, means,
SDs, SEs, IQRs, minima, and maxima. A bound should not be represented as another
Gaussian equality or as a hinge penalty.

A principled implementation needs explicit lower/upper-censored row semantics.
For an isolated Gaussian row with model expectation `tau`, threshold `b`, and
standard deviation `sigma`, an upper-bound observation contributes
`log Phi((b - tau)/sigma)` and a lower bound contributes
`log Phi((tau - b)/sigma)`. The transform must be the quantity-kind transform
already used by the row. Correlated bound and equality rows require either the
appropriate conditional multivariate-normal probability or an explicitly declared
composite-likelihood approximation; silently dropping the covariance is not safe.

Immediate empirical use cases already present in this repository include:

- Liudahl neutrophil/eosinophil density as an upper bound on phenotype-specific
  PMN-MDSCs;
- below-detection mIHC or cytokine measurements;
- stromal measurements whose targeted core selection makes them directional;
- transcript-defined apCAF abundance as an upper bound on functional protein-level
  apCAF abundance.

The feature is worth implementing in VPop, but it is not required for the PDAC
paper refit because Zhang provides a direct MDSC equality target. Implementing it
now would expand the likelihood/schema surface and require dedicated gradient,
limit, covariance, and posterior-recovery tests, so it should be a separate VPop
change rather than folded into this target repair.
