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

## Proposed Maple schema, version 1

Add a required `measurement_context` to a literature `Readout`.  Keep it absent
and forbidden for a mechanistic target, just as `readout` itself is absent.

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
      specimen:
        compartment: primary_tumor
        material: tissue_section
        preservation: ffpe
      sampling:
        unit: region_of_interest
        region: non_lymphoid_tumor
      analyte_pool: cellular
      normalization:
        basis: cell_count
        reference: all_nucleated_cells
```

### Typed components

```python
class MeasurementContext(BaseModel):
    specimen: SpecimenContext
    sampling: SamplingContext
    analyte_pool: AnalytePool
    normalization: NormalizationContext

class SpecimenContext(BaseModel):
    compartment: SpecimenCompartment
    material: SpecimenMaterial
    preservation: SpecimenPreservation

class SamplingContext(BaseModel):
    unit: SamplingUnit
    region: SamplingRegion

class NormalizationContext(BaseModel):
    basis: NormalizationBasis
    reference: str | None
```

The required enum values for the active corpus are:

| Type | Required values |
|---|---|
| `SpecimenCompartment` | `primary_tumor`, `peripheral_blood` |
| `SpecimenMaterial` | `tissue_section`, `tissue_homogenate`, `dissociated_cells`, `whole_blood`, `in_situ_tumor` |
| `SpecimenPreservation` | `ffpe`, `fresh`, `frozen`, `not_applicable`, `unknown` |
| `SamplingUnit` | `whole_section`, `tissue_microarray_core`, `region_of_interest`, `bulk_tissue_sample`, `blood_draw`, `longitudinal_imaging` |
| `SamplingRegion` | `whole_tumor`, `tumor_region`, `non_lymphoid_tumor`, `lymphoid_aggregate`, `tumor_stroma`, `tumor_cluster`, `not_applicable` |
| `AnalytePool` | `cellular`, `soluble_tissue_extract`, `structural_matrix`, `tissue_morphology`, `anatomic_lesion` |
| `NormalizationBasis` | `cell_count`, `tissue_area`, `protein_mass`, `fluid_volume`, `elapsed_time` |

`normalization.reference` should be a canonical lower-snake-case identifier,
but not a closed Maple enum.  Parent populations and physical reference bases
will grow with new indications.  Examples in this corpus include
`all_nucleated_cells`, `cd4_t_cells`, `cafs`, `total_dcs`,
`tumor_tissue_area`, `tumor_stromal_area`, `total_protein`, and
`whole_blood_volume`.  Maple should validate the identifier syntax; a project
lint can enforce a local vocabulary and catch near-duplicates.

The normalization describes the **source measurement before any observable
conversion**, not merely the final units presented to vpop.  Thus the Ghassem-
Zadeh IL-6 and CCL2 targets have `basis: protein_mass` and `reference:
total_protein`, even though their empirical values have already been converted
from pg/mg protein to nM.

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
| Li 2022 | 15 | biopsy section/non-LA ROI; resection section/non-LA ROI; resection section/lymphoid aggregate | Confirm preservation once from Methods; distinguish the TLA target and baseline biopsy from the 12 non-LA resection fractions |
| Liudahl 2021 | 6 | FFPE section/tumour region; cell densities and a DC ratio derived from area densities | Decide whether the paper's `Tumor (T)` region is best named `tumor_region` or `whole_tumor` |
| Jansen 2021 | 2 | FFPE TMA core/complete core area | Confirm preservation from the shared protocol; propagate identically to DOG1 strata |
| Ghassem-Zadeh 2017 | 2 | frozen tissue homogenate/soluble extract/protein-mass normalization | No target-specific decision; preserve the original pg/mg protein basis despite conversion to nM |
| Plesca 2022 | 2 | FFPE section/whole tumour cross-section/tissue-area normalization | Confirm `whole_tumor` region label once |
| Costa 2022 | 1 | FFPE section/stromal ROI/cellular/tissue-area basis | Record that the final M1:M2 ratio is derived from two densities sharing stromal area |
| Xu 2017 | 1 | tissue section/tumour image field/structural-matrix signal/tissue-area basis | Confirm section preservation and whether the imaged field was selected or systematic |
| Bengtsson 2026 | 1 | FFPE TMA core/tumour-selected region/tissue morphology/tissue-area basis | Decide whether `tumor_region` is sufficient or whether `tumor_selected` is a necessary region enum |
| Shen 2017 | 1 | FFPE section/tumour region/cellular/CD8 denominator | Confirm whole-section versus selected-field sampling |
| Shibuya 2014 | 1 | fresh dissociated tumour cells/cellular/parent-cell denominator | `dissociated_cells` already represents enzymatic processing; no separate digestion flag is needed in v1 |
| Sierzega 2016 | 1 | fresh whole blood/blood draw/cellular/fluid-volume normalization | Direct mapping |
| Elyada 2019 | 1 | fresh dissociated tumour cells/cellular/CAF denominator | Record the pooled-cell rather than patient-level nature only in existing evidence provenance, not measurement context |
| Hiraoka 2006 | 1 | FFPE section/tumour stroma/cellular/CD4 denominator | Confirm whether the analyzed fields were selected ROIs or whole stromal regions |
| Ogawa 2021 | 1 | FFPE section/whole-tissue slide/stromal region/tissue-area normalization | Canonicalize the ACTA2/FAP fibroblast-area denominator |
| Golesworthy 2022 | 1 | FFPE TMA core/tumour-cluster region/cellular/tissue-area basis | Record that the final CD8:Treg ratio derives from counts on the same core geometry |
| Delitto 2015 | 1 | fresh tissue homogenate/soluble extract/protein-mass normalization | Direct mapping; retain total-protein normalization |
| Ahn 2017 | 1 | in-situ tumour/longitudinal imaging/anatomic lesion/elapsed time | Uses `preservation: not_applicable` and `region: not_applicable` |

## Deterministic migration versus review

The following can be populated mechanically, followed by protocol-level review:

- `compartment` from system and tissue source;
- `material` from assay, system, and tissue source;
- `sampling.unit` from TMA/ROI/whole-section/homogenate/blood/imaging language;
- `analyte_pool` from assay and measured entity;
- normalization for the 35 targets already carrying a free-text experimental
  denominator, plus the original source units for the remaining concentration
  targets.

The genuinely judgment-bearing fields are:

- preservation where FFPE/frozen/fresh is not explicit in the current target;
- whole-section versus selected-field sampling in several histology studies;
- the canonical region token for `Tumor (T)` and tumour-selected TMA cores;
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
   constructs the automatic discrepancy design or kernel from selected fields.

Study grouping remains separate.  The 20 active cohorts map to 17 studies.
Before activating `tau_eta`, replace the project's cohort-name-prefix heuristic
with an explicit `study_id` in the cohort registry (or an equally explicit
registry mapping).  Do not also insert unrestricted study identity into the
systematic measurement-discrepancy kernel.

## Recommended implementation order

1. Agree on the v1 field names and the two open region labels noted above.
2. Implement the Maple models, validators, prompt, examples, and schema tests.
3. Migrate the 39 active targets by 17 reviewed protocol profiles.
4. Extend vpop's corpus schema and round-trip tests.
5. Carry the context through the PDAC corpus adapter and snapshot the resulting
   automatic design before changing any priors or rerunning the sampler.
6. Add explicit study grouping and evaluate nonzero `tau_eta` separately from
   the measurement-context change.
