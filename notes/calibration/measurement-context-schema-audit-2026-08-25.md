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

### Frozen primary field roles

The complete schema records factual measurement context, but the primary
discrepancy model activates only three fields.  This distinction is part of the
model specification, not a choice to revisit after examining fit.

| Field | Primary role | Primary reference | Reason |
|---|---|---|---|
| `assay_modality` | active $\gamma$ effect | `mihc` | Measurement technology can change recovery, calibration and thresholding for an otherwise matched quantity. |
| `specimen_material` | active $\gamma$ effect | `tissue_section` | Sectioning, homogenization, dissociation and in-situ measurement impose different recovery processes. |
| `preservation` | active $\gamma$ effect | `ffpe` | Fresh, frozen and FFPE preparation can systematically alter recovery or detection. |
| `specimen_compartment` | recorded; inactive in primary | none | Factual biological sampling context; it does not partition or interact with primary measurement effects. |
| `analyte_pool` | recorded; inactive in primary | none | Factual description of what was measured; it does not partition or interact with primary measurement effects. |
| `detection_basis` | recorded; inactive in primary | none | Potentially defensible, but largely redundant with assay and may change the operational definition; reserve for predeclared sensitivity analysis. |
| `sampling_unit` | recorded; inactive in primary | none | Primarily a spatial-sampling and uncertainty issue; reserve a mean-shift use for sensitivity analysis. |
| `quantity_kind` | readout definition; inactive | none | Defines the mathematical quantity and link rather than how it was measured. |
| `normalization_mode` | readout definition; inactive | none | Defines the denominator and often the estimand itself; represent it in $h_r$. |
| `acquisition_method` | biological sampling; inactive | none | Biopsy versus resection principally changes which tissue or patients were sampled. |
| `sampling_region` | biological estimand; inactive | none | Whole tumour, stroma, lymphoid aggregates and selected regions are different biological populations. |

The three active references describe an mIHC measurement on an FFPE tissue
section. They anchor field effects rather than naming a privileged target. No
target has to occupy the complete reference combination. A target at all three
references receives no $\gamma$ contribution; it still carries sampling error,
study-level uncertainty $\eta_d$, and any separately justified explicit assay
conversion.

The primary weights are fixed at

\[
w_{\mathrm{assay}}=w_{\mathrm{material}}=w_{\mathrm{preservation}}=1/3.
\]

These weights divide a fixed prior variance budget; they are not likelihood
weights. All modeled non-reference levels within one active field are
exchangeable a priori and receive the same variance relative to that field's
reference. This is an equal prior root-mean-square departure assumption, not a
claim that, for example, mIF and scRNA-seq are equally similar to mIHC. The
assumption and any alternative level-distance sensitivity must be declared
before fitting.

### No target or row partition

Every active empirical target is passed through the same patient-level
measurement map. Do not declare some targets location-eligible or width-eligible
and do not route reported statistics into separate likelihoods. The retained
$\gamma$ shift is applied on the internal channel to each patient's readout;
the model then computes whatever statistic the source reported. It may therefore
change both a natural-unit center and a natural-unit width through the inverse
link, but it cannot independently stretch patient differences on the internal
channel. There is no $\kappa$ hierarchy or target-specific discrepancy term.

An SEM remains a distinct reported statistic, not an across-patient SD. When
the source meaning and sample size have been checked, retain it as `stat: se`;
vpop predicts the expected sample SD divided by $\sqrt n$ from the same corrected
patient cloud. Do not convert it into an inferred `stat: sd`. If an accepted SEM
is left only in provenance, it supplies no likelihood information.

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
is not a substitute for an unreviewed missing value. `not_applicable` means
the field genuinely has no referent, such as preservation for an in-situ image
or a tumour sampling region for peripheral blood. Neither sentinel can be a
reference. In an active field, either sentinel contributes no model column: it
creates neither a shared effect nor a target-private correction. An `unknown`
active-field value is flagged in the pre-fit audit because this lean choice
adds no extra uncertainty for the unreported feature. A missing field is a
schema error.

The normalization describes the **source measurement before any observable
conversion**, not merely the final units presented to vpop.  Thus the Ghassem-
Zadeh IL-6 and CCL2 targets use
`analyte_amount_per_total_protein_mass`, even though their empirical values
have already been converted from pg/mg protein to nM.

The three active fields are global main effects. Two targets carrying the same
modeled non-reference level share that field contribution without an additional
partition by `specimen_compartment`, `analyte_pool`, quantity kind, study, or
another recorded field. The inactive fields do not create interactions or
target-private effects. This stronger pooling assumption is deliberate: it
keeps the primary model low-dimensional and makes failures of that assumption
visible rather than automatically adding increasingly specific mechanisms.

The three active references are fixed method inputs, not categories selected
from the current corpus. An alternative scientifically defensible reference is
a sensitivity analysis; it is not silently substituted when the reference
level has low or zero support in a particular corpus. Inactive fields require
no reference in the primary model merely because their enum values are stored.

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

## Implemented PDAC migration snapshot

The protocol review was applied on 2026-08-26 to the 39 active empirical
targets. All nine context fields are populated, all values validate against the
Maple enums, and none of the three active fields is `unknown`.

The judgment-bearing spatial decisions were resolved as follows:

- Li 2022 uses an FFPE EUS-FNB section for the pretreatment target and FFPE
  resection sections for the post-treatment targets. The measurement unit is an
  ROI; the region is `non_lymphoid_tumor` except for the explicitly lymphoid-
  aggregate Treg target.
- Liudahl 2021's segmented `Tumor (T)` compartment is recorded as a
  `region_of_interest` in a `selected_tumor_region`, not as a whole-tumour
  section.
- Jansen 2021, Bengtsson 2026 and Golesworthy 2022 use FFPE TMA cores. The first
  two are selected tumour regions; Golesworthy's explicitly selected geometry
  is a `tumor_cluster`.
- Plesca 2022 uses an FFPE whole section and the paper's whole-tumour area.
- Costa 2022 and Hiraoka 2006 use stromal ROIs. Shen 2017 uses a selected tumour
  ROI. Ogawa 2021 uses the whole section but normalizes within tumour stroma.
- Xu 2017 uses a selected image field on a frozen tissue section. The field is
  recorded as spatial sampling context and does not become a primary
  discrepancy effect.
- Dissociated-cell, homogenate, whole-blood and in-situ imaging protocols use
  their corresponding material, preservation, sampling and normalization enums
  directly from the source methods.

With the frozen active fields, references and equal weights, the realized
primary design has 39 rows, 14 columns, rank 10 and no constant direction. The
reference supports are 26 for `assay_modality: mihc`, 32 for
`specimen_material: tissue_section`, and 31 for `preservation: ffpe`. Seven
columns are singletons. Exact duplicate columns occur for
`assay_modality: imaging` with `specimen_material: in_situ_tumor`, and for
`assay_modality: multiplex_immunoassay` with
`specimen_material: tissue_homogenate`; broader protocol co-occurrence accounts
for the remaining null directions. Per the frozen direct-design decision, the
audit reports these facts but does not merge, rotate, rank-reduce or delete any
declared column.

## Downstream ownership

The change spans three repositories but the responsibilities remain separate:

1. **Maple** owns and validates factual `measurement_context` on a literature
   readout and updates its extraction prompt/examples.
2. **pdac-paper** adds the new block to the 39 active empirical YAMLs and adapts
   `campaign/stages/corpus.py` to preserve it.
3. **vpop** adds the structured context to `Target`/`RowSpec` serialization and
   constructs the direct weighted main-effect matrix $X_\gamma$ over every
   empirical target. $K_\gamma$ is derived for audit, not factorized for fitting.

Study grouping remains separate.  The 20 active cohorts map to 17 studies.  The
PDAC campaign now uses each cohort registry entry's explicit `source_tag` as
study identity and assembles one joint study covariance over all rows, with
`tau_eta: 0.20` as the default and zero reserved for an ablation.  Do not also
insert study identity into the measurement-context kernel.

## Recommended implementation order

1. Review and freeze this vocabulary, the three active fields, their references,
   and equal prior-variance weights. **Completed in the design specification.**
2. Implement the Maple enums, model, validators, extraction prompt, examples,
   and schema tests. **Completed on the Maple feature branch.**
3. Migrate the 39 active targets by 17 reviewed protocol profiles. **Completed
   on the PDAC target-migration branch.**
4. Extend vpop's corpus schema, reference configuration and round-trip tests.
   **Completed in vpop.**
5. Carry the context through the PDAC corpus adapter and snapshot the resulting
   automatic design before changing any priors or rerunning the sampler. Audit
   shared target pairs, singleton levels, redundant columns, reference support,
   rank and constant-direction aliasing without using fit quality to tune the
   design.
6. Replace the retired kind-by-assay and scale-discrepancy constructions with
   the direct $X_\gamma$ main-effect design and rerun its tests and diagnostics.
   The vpop implementation is complete; the PDAC campaign adapter now builds and
   audits the direct design. The PDAC application now fixes
   $\tau_\gamma=0.29$ as a documented continuity prior, and the fit-stage adapter
   consumes the direct design rather than the retired intercept/slope terms.
   Study grouping is already implemented and remains an independently
   controlled model component.
