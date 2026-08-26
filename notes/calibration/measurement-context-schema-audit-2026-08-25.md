# Measurement-context schema audit

Date: 2026-08-25

## Decision and scope

Add structured measurement context to the **39 active empirical calibration
targets only**.  Do not migrate excluded targets.  The 22 active mechanistic
constraints are also exempt: Maple deliberately gives a mechanistic target no
experimental readout, so there is no measurement context to declare.

The full corpus inventory found:

| Record class | Count | Migration action |
|---|---:|---|
| Active empirical `CalibrationTarget`, modern readout | 39 | Migrate |
| Active mechanistic `CalibrationTarget` | 22 | Exempt |
| Excluded empirical target, modern readout | 18 | Leave unchanged |
| Excluded empirical target, legacy/no readout | 21 | Leave unchanged |
| `SubmodelTarget` | 182 | Different Maple schema; out of scope |
| Prediction/other observable without `calibration_target_id` | 37 | Not calibration evidence; out of scope |

All 39 migration targets already have `observable.readout` and `cohort_id`.
They comprise 20 cohorts from 17 studies.  Therefore this is principally a
17-protocol review followed by consistent propagation to targets sharing a
protocol, not 39 unrelated literature reviews.

The reproducible inventory is `scripts/audit_measurement_context.py`.

## What is already represented

Maple's `Readout` currently records:

- `quantity_kind`;
- `assay_modality`;
- model numerator and denominator species;
- a free-text `experimental_denominator`;
- a timepoint or scenario reference for relative quantities.

The 39 active targets use:

| Quantity kind | Count |
|---|---:|
| fraction | 22 |
| density | 10 |
| ratio | 3 |
| concentration | 3 |
| time | 1 |

| Assay modality | Count |
|---|---:|
| mIHC | 26 |
| mIF | 3 |
| multiplex immunoassay | 3 |
| flow cytometry | 2 |
| IHC | 1 |
| scRNA-seq | 1 |
| multiphoton microscopy | 1 |
| digital histopathology | 1 |
| clinical imaging | 1 |

Assay and quantity kind are insufficient.  In particular, the 26 mIHC targets
include biopsy and resection specimens, whole-tumour regions, TMA cores,
non-lymphoid ROIs, and lymphoid aggregates with several different denominators.

## Reconciled version-1 schema

This section is reconciled to the intended reference-coded random-effects
construction in the vpop manuscript.  Add a required, flat
`measurement_context` to every literature `Readout`.  Keep it absent and
forbidden for a mechanistic target, just as `readout` itself is absent.
`quantity_kind` and `assay_modality` remain first-class readout fields because
they already determine other observation-model behavior.

```yaml
observable:
  readout:
    quantity_kind: fraction
    assay_modality: mihc
    numerator_species: [CD8_total_T]
    denominator_species: [nucleated_total_T]
    experimental_denominator: All nucleated cells in non-LA tumor ROI (mIHC)
    reference: null

    measurement_context:
      acquisition_method: resection
      specimen_compartment: primary_tumor
      specimen_material: tissue_section
      preservation: ffpe
      sampling_unit: region_of_interest
      sampling_region: non_lymphoid_tumor
      detection_basis: marker_defined_cells
      analyte_pool: cellular
      normalization_mode: cell_fraction_of_all_nucleated_cells
```

Every model-forming field is a closed enum.  In particular,
`normalization_mode` is one enum describing the complete denominator
convention.  There is no free-form `normalization.reference` and no separate
`normalization_basis` effect.  Splitting those two pieces would both permit
invalid combinations and count one measurement convention twice in the prior
covariance.  The source's exact wording remains in
`experimental_denominator` as provenance and never creates a model
coefficient.

### Field roles and fixed references

| Field | Use in location, $\gamma$ | Use in scale, $\log\kappa$ | Fixed reference | Reason for reference |
|---|:---:|:---:|---|---|
| `quantity_kind` | yes | yes | `density` | Absolute density is the canonical non-parent-normalized tissue readout. |
| `assay_modality` | yes | yes | `mihc` | Marker-resolved multiplex histology is the primary tissue-cell measurement platform for this application. |
| `acquisition_method` | yes | yes | `resection` | A surgical resection is the canonical intact-tumour acquisition. |
| `specimen_material` | yes | yes | `tissue_section` | An intact histologic section is the canonical measured material. |
| `preservation` | yes | yes | `ffpe` | FFPE is the canonical preparation for the reference histology readout. |
| `sampling_unit` | yes | yes | `whole_section` | A whole section avoids an additional selected-unit departure. |
| `sampling_region` | yes | yes | `whole_tumor` | The complete tumour region is the canonical spatial extent. |
| `detection_basis` | yes | yes | `marker_defined_cells` | Marker-defined cell calls are the canonical detection rule for the reference histology readout. |
| `normalization_mode` | yes | yes | `cell_count_per_tissue_area` | Cell count per measured tissue area completes the absolute-density reference. |
| `specimen_compartment` | compatibility only | compatibility only | none | It gates scientifically allowed sharing rather than adding an effect. |
| `analyte_pool` | compatibility only | compatibility only | none | It gates scientifically allowed sharing rather than adding an effect. |

The nine references jointly describe an absolute cell-density measurement by
mIHC in a whole FFPE section from a resected primary tumour, using
marker-defined cells per tissue area.  They are references for field effects,
not a privileged target.  No target has to occupy the complete all-reference
combination, and every target—including one at all reference levels—retains its
independent target-specific discrepancy.

### No target or row partition

Both $d_\gamma$ and $d_\kappa$ are indexed by **every active empirical target**.
Do not declare some targets location-eligible and others scale-eligible, and do
not route reported statistics into separate location and scale likelihoods.
The discrepancy map acts on each patient's readout first; the model then
computes the statistic the source reported from that corrected patient cloud.
The statistic's algebra determines its sensitivity to $\gamma$ and $\kappa$.

There is a useful but deliberately rough interpretation: means, medians and
central quantiles tend to inform $\gamma$ more strongly, whereas SDs, IQRs and
SEMs tend to inform $\kappa$ more strongly.  This is not an exact partition.
The cohort-specific pivot, nonlinear readout links and finite-sample statistic
operators leave some confounding, which the joint model and priors must retain
rather than remove with an eligibility rule.

An SEM is a distinct reported statistic, not an across-patient SD and not a
reason to remove a target's $\kappa$.  When the source meaning and sample size
have been checked, retain it as `stat: se`; vpop predicts the expected sample
SD divided by $\sqrt n$ from the same corrected patient cloud.  Do not convert
it into an inferred `stat: sd`.  If an accepted SEM is left only in provenance,
it supplies no likelihood information at all.

Specimen material and preservation are deliberately included in both
hierarchies: sectioning, homogenization or dissociation can preserve or average
patient heterogeneity differently, while preservation-dependent recovery and
thresholding can compress or expand the observed patient spread rather than
merely shift its center.

### Closed enum vocabulary

The version-1 vocabulary is exactly:

```yaml
quantity_kind:
  [density, fraction, ratio, foldchange, concentration, intensity, time]

assay_modality:
  [mihc, ihc, mif, flow_cytometry, scrnaseq, multiplex_immunoassay,
   elisa, multiphoton_microscopy, digital_histopathology, imaging, clinical]

acquisition_method:
  [resection, needle_biopsy, blood_draw, in_situ_imaging, unknown]

specimen_compartment:
  [primary_tumor, peripheral_blood, unknown]

specimen_material:
  [tissue_section, tissue_homogenate, dissociated_cells, whole_blood,
   in_situ_tumor, unknown]

preservation:
  [ffpe, fresh, frozen, not_applicable, unknown]

sampling_unit:
  [whole_section, tissue_microarray_core, region_of_interest,
   bulk_tissue_sample, whole_blood_sample, imaged_lesion, unknown]

sampling_region:
  [whole_tumor, selected_tumor_region, non_lymphoid_tumor,
   lymphoid_aggregate, tumor_stroma, tumor_cluster, not_applicable, unknown]

detection_basis:
  [marker_defined_cells, transcriptomic_cluster, soluble_analyte,
   label_free_matrix_signal, morphologic_segmentation, anatomic_imaging,
   unknown]

analyte_pool:
  [cellular, soluble_tissue_extract, structural_matrix, tissue_morphology,
   anatomic_lesion, unknown]

normalization_mode:
  [cell_count_per_tissue_area, cell_count_per_whole_blood_volume,
   cell_count_ratio_within_sampling_unit,
   cell_fraction_of_all_nucleated_cells, cell_fraction_of_cd4_t_cells,
   cell_fraction_of_cd8_t_cells, cell_fraction_of_cafs,
   cell_fraction_of_total_dendritic_cells,
   fibroblast_area_fraction_of_classified_fibroblast_area,
   matrix_signal_area_fraction_of_image_field_area,
   stroma_area_fraction_of_total_tissue_area,
   analyte_amount_per_total_protein_mass,
   elapsed_time_between_serial_images, unknown]
```

The existing Maple spellings `foldchange`, `scrnaseq` and `mihc` are retained
to avoid an unrelated compatibility migration.

`unknown` means that the protocol was reviewed and did not report the fact; it
is not a substitute for an unreviewed missing value.  `not_applicable` means
the field genuinely has no referent, such as preservation for an in-situ image
or a tumour sampling region for peripheral blood.  Neither sentinel receives
a shared-effect column, neither can be a reference, and two targets carrying a
sentinel do not share discrepancy through that field.  A missing field is a
schema error.

The normalization describes the **source measurement before any observable
conversion**, not merely the final units presented to vpop.  Thus the Ghassem-
Zadeh IL-6 and CCL2 targets use
`analyte_amount_per_total_protein_mass`, even though their empirical values
have already been converted from pg/mg protein to nM.

`specimen_compartment` and `analyte_pool` jointly define the compatibility
class within which field-level sharing is allowed.  They do not add variance
components themselves and therefore have no reference levels.  Treatment,
timepoint, stage, response group and study identity do not belong in this
class.  When both compatibility fields are known, the class is their ordered
pair.  If either field is a sentinel, the target receives a target-specific
compatibility class so an unknown compartment or pool cannot induce sharing
through any of the modeled fields.

The references are fixed method inputs, not categories selected from the
current corpus.  An alternative scientifically defensible reference is a
sensitivity analysis; it is not silently substituted when the reference level
has low or zero support in a particular corpus.

### Deliberate omissions from version 1

Do not add these to the first Maple migration:

- `study_id`: this belongs to vpop's cohort registry, not a Maple readout;
- treatment, timepoint, stage, or biomarker stratum: these are biological
  context and must not become measurement-discrepancy covariates;
- a subjective `model_alignment` or `mapping_quality` score: mapping gaps are
  already documented in assumptions, observable code, and auxiliary parameters;
- a second evidence-provenance block: source type, extraction method,
  dispersion type, printed statistics, and `spread_source` already carry the
  required likelihood provenance.

These omissions keep the schema factual and keep the initial migration small.

## Active study/protocol profiles

| Study | Active targets | Proposed measurement profiles | Review needed before propagation |
|---|---:|---|---|
| Li 2022 | 15 | needle-biopsy or resection section; non-lymphoid ROI or lymphoid aggregate; marker-defined cells; all-nucleated-cell fraction | Confirm preservation once from Methods; distinguish the TLA target and baseline biopsy from the 12 non-LA resection fractions |
| Liudahl 2021 | 6 | resection section; selected or whole tumour; marker-defined cells; cell density or total-DC fraction | Determine from the protocol whether `Tumor (T)` means `whole_tumor` or `selected_tumor_region` |
| Jansen 2021 | 2 | FFPE TMA core/complete core area | Confirm preservation from the shared protocol; propagate identically to DOG1 strata. The accepted SEMs are fitted directly as `stat: se` rows and are not converted to SDs. |
| Ghassem-Zadeh 2017 | 2 | frozen bulk tumour homogenate; soluble analyte; amount per total protein | No target-specific decision; preserve the original pg/mg protein basis despite conversion to nM |
| Plesca 2022 | 2 | FFPE section/whole tumour cross-section/tissue-area normalization | Confirm `whole_tumor` region label once |
| Costa 2022 | 1 | FFPE section/stromal ROI/marker-defined cells/cell-count ratio | Record that the final M1:M2 ratio is derived from two densities sharing stromal area |
| Xu 2017 | 1 | tissue section/tumour image field/label-free matrix signal/image-field-area fraction | Confirm section preservation and whether the imaged field was selected or systematic |
| Bengtsson 2026 | 1 | FFPE TMA core/selected tumour region/morphologic segmentation/total-tissue-area fraction | Confirm that the analyzed region was selected; otherwise use `whole_tumor` rather than `selected_tumor_region` |
| Shen 2017 | 1 | FFPE section/tumour region/cellular/CD8 denominator | Confirm whole-section versus selected-field sampling |
| Shibuya 2014 | 1 | fresh dissociated tumour cells/cellular/parent-cell denominator | `dissociated_cells` already represents enzymatic processing; no separate digestion flag is needed in v1 |
| Sierzega 2016 | 1 | fresh whole-blood sample/blood draw/marker-defined cells/count per blood volume | Direct mapping |
| Elyada 2019 | 1 | fresh dissociated tumour cells/cellular/CAF denominator | Record the pooled-cell rather than patient-level nature only in existing evidence provenance, not measurement context |
| Hiraoka 2006 | 1 | FFPE section/tumour stroma/cellular/CD4 denominator | Confirm whether the analyzed fields were selected ROIs or whole stromal regions |
| Ogawa 2021 | 1 | FFPE whole section/tumour stroma/marker-defined fibroblast area/classified-fibroblast-area fraction | Verify that `whole_section` describes the physical sampling unit |
| Golesworthy 2022 | 1 | FFPE TMA core/tumour-cluster region/marker-defined cells/cell-count ratio | Record that the final CD8:Treg ratio derives from counts on the same core geometry |
| Delitto 2015 | 1 | fresh bulk tissue homogenate/soluble analyte/amount per total protein | Direct mapping; retain total-protein normalization |
| Ahn 2017 | 1 | in-situ tumour/imaged lesion/anatomic imaging/elapsed serial-imaging time | Uses `preservation: not_applicable`; the anatomical region is the whole imaged tumour |

## Deterministic migration versus review

The following can be populated mechanically, followed by protocol-level review:

- `specimen_compartment` from system and tissue source;
- `specimen_material` from assay, system, and tissue source;
- `sampling_unit` from TMA/ROI/whole-section/homogenate/blood/imaging language;
- `analyte_pool` from assay and measured entity;
- `normalization_mode` for the 35 targets already carrying a free-text
  experimental denominator, plus the original source units for the remaining
  concentration targets.

The genuinely judgment-bearing fields are:

- preservation where FFPE/frozen/fresh is not explicit in the current target;
- whole-section versus selected-field sampling in several histology studies;
- whether `Tumor (T)` and tumour-selected TMA cores are `whole_tumor` or
  `selected_tumor_region`;
- whether Xu's multiphoton fields were selected or systematically sampled.

Those decisions occur at the 17 protocol-profile level.  They should be
reviewed once and propagated to all targets sharing that protocol.

## Downstream ownership

The change spans three repositories but the responsibilities remain separate:

1. **Maple** owns and validates factual `measurement_context` on a literature
   readout and updates its extraction prompt/examples.
2. **pdac-paper** adds the new block to the 39 active empirical YAMLs and adapts
   `campaign/stages/corpus.py` to preserve it.
3. **vpop** adds the structured context to `Target`/`RowSpec` serialization and
   constructs both automatic discrepancy designs over every empirical target.

Study grouping remains separate.  The 20 active cohorts map to 17 studies.  The
PDAC campaign now uses each cohort registry entry's explicit `source_tag` as
study identity and assembles one joint study covariance over all rows, with
`tau_eta: 0.20` as the default and zero reserved for an ablation.  Do not also
insert study identity into the measurement-context kernel.

## Recommended implementation order

1. Review and freeze this vocabulary and the fixed reference levels.
2. Implement the Maple enums, model, validators, extraction prompt, examples,
   and schema tests.
3. Migrate the 39 active targets by 17 reviewed protocol profiles.
4. Extend vpop's corpus schema, reference configuration and round-trip tests.
5. Carry the context through the PDAC corpus adapter and snapshot the resulting
   automatic design before changing any priors or rerunning the sampler.
6. Replace the retired kind-by-assay discrepancy construction with the two
   covariance-preserving reference-coded designs and rerun its tests and
   diagnostics.  Study grouping is already implemented and remains an
   independently controlled model component.
