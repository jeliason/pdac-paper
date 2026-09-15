# Proposed PDAC evidence-registry schema

The registry should not be a single flat target table. Provenance, cohort
identity, observed data, statistical interpretation, and model mapping change
at different rates and should therefore be separate linked records.

```text
Source ──< Study ──< Cohort ──< DataAsset ──< Estimand ──< ModelMapping
                    │              │             │
                    └── relations ─┴─────────────┘
```

An inventory candidate may be incomplete. Promotion into the curated registry
requires stable IDs, direct source support, a resolved cohort, and an explicit
statement of what data are actually available.

## 1. Source

One bibliographic or repository object. A paper and its deposited dataset are
different sources linked by `source_relations`.

| Field | Meaning |
|---|---|
| `source_id` | Stable internal ID |
| `source_type` | Publication, repository, registry, supplement, protocol |
| `title` | Canonical title |
| `identifiers` | DOI, PMID, PMCID, NCT, GEO/SRA/dbGaP/etc. accessions |
| `url` | Direct landing page |
| `citation` | Human-readable citation |
| `license` | Reuse license when known |
| `access_status` | Open, controlled, request-only, summary-only, unclear |
| `retrieved_at` | Date the source was checked |
| `evidence_notes` | Narrow claims supported by this source |

## 2. Study

The scientific study or trial. Multiple publications and deposits may describe
one study.

| Field | Meaning |
|---|---|
| `study_id` | Stable internal ID |
| `name` | Canonical study/trial name |
| `source_ids` | Linked publications, protocols, and deposits |
| `design` | Trial phase/design or observational design |
| `sites` | Single/multicenter and geography |
| `recruitment_dates` | Enrollment window |
| `eligibility` | Inclusion and exclusion criteria |
| `disease_definition` | PDAC confirmation and mixed-histology caveats |
| `time_origins` | Diagnosis, surgery, randomization, treatment start, etc. |
| `selection_process` | Sampling, enrichment, outcome selection, attrition |

## 3. Cohort

The resampling unit for population inference. Arms, longitudinal subsets, assay
subsets, and outcome-selected subsets are explicit rather than hidden in target
descriptions.

| Field | Meaning |
|---|---|
| `cohort_id` | Stable internal ID |
| `study_id` | Parent study |
| `parent_cohort_id` | Optional nesting relationship |
| `label` | Human-readable cohort/arm label |
| `clinical_setting` | Resectable, locally advanced, metastatic, recurrence |
| `line_of_therapy` | Neoadjuvant/adjuvant/first-line/etc. |
| `interventions` | Regimen, schedule, dose, radiation, surgery |
| `n_enrolled` | Initially enrolled patients |
| `n_evaluable` | Evaluable patients for this cohort |
| `unit_of_independence` | Patient, lesion, sample, core, cell, experiment |
| `covariates` | Available demographic, clinical, and molecular strata |
| `overlap_relations` | Same, subset, superset, partial, disjoint, unknown |
| `selection_and_attrition` | Why this analytic subset exists |

## 4. Data asset

What can actually be acquired or reconstructed, independently of how it will be
used statistically.

| Field | Meaning |
|---|---|
| `asset_id` | Stable internal ID |
| `cohort_id` | Cohort represented by the asset |
| `source_id` | Repository, supplement, paper figure/table, or request channel |
| `asset_type` | File, API, table, figure, KM curve, image collection |
| `format` | CSV, TSV, DICOM, FASTQ, h5ad, image, PDF figure, etc. |
| `resolution` | IPD, sample-level, lesion-level, aggregate, digitizable |
| `modalities` | Clinical, imaging, pathology, omics, biomarker, PK/PD |
| `variables` | Available measurements and covariates |
| `time_structure` | Cross-sectional, paired, longitudinal, event-history |
| `access` | URL/accession, permissions, data-use restrictions |
| `integrity` | Checksums/version/release date when available |
| `acquisition_status` | Located, requested, acquired, parsed, unusable |

## 5. Estimand

The precise empirical quantity and its observation process. An asset may yield
many estimands, while one estimand may use several linked asset fields.

| Field | Meaning |
|---|---|
| `estimand_id` | Stable internal ID |
| `asset_id` | Source data asset |
| `cohort_id` | Exact analytic population |
| `endpoint` | Biological/clinical quantity and denominator |
| `population_scope` | Overall population or covariate stratum |
| `time_origin` | Reference event for time |
| `times` | Measurement schedule or event-time support |
| `units` | Canonical and reported units |
| `summary_or_rows` | Raw rows, sufficient statistics, curve, distribution |
| `observation_family` | Continuous, count, ordinal, binary, survival, competing risk |
| `error_model` | Distribution/link/dispersion or empirical likelihood |
| `censoring` | Left/right/interval censoring, LOD/LOQ, administrative censoring |
| `truncation` | Entry/truncation mechanism |
| `missingness` | Missingness and dropout description |
| `dependence_block` | Repeated measures, paired values, shared patients/endpoints |
| `derived_steps` | Digitization, unit conversion, reconstruction, transformations |

## 6. Model mapping

The model-facing evidence layer. It is versioned separately because model outputs
can change without altering the evidence record.

| Field | Meaning |
|---|---|
| `mapping_id` | Stable internal ID |
| `estimand_id` | Empirical target being predicted |
| `model_id` | PDAC model/version or commit |
| `scenario_id` | Treatment/disease simulation scenario |
| `observable` | State/readout expression with units |
| `virtual_population_scope` | Eligibility or covariate constraints on simulated patients |
| `prediction_transform` | Aggregation, normalization, response rule, event definition |
| `likelihood` | Family and parameters consumed by Bayes-VPop |
| `nuisance_parameters` | Study bias, assay scaling, background, frailty, etc. |
| `applicability` | Assumptions required for this mapping to be valid |
| `role` | Calibration, validation, prediction-only, contextual |
| `status` | Proposed, reviewed, active, retired |

## Cross-record relations

Relations are first-class records, not prose flags:

- cohort overlap: `same_as`, `subset_of`, `partial_overlap`, `disjoint`, `unknown`
- source lineage: `describes`, `deposits`, `reuses`, `secondary_analysis_of`
- data derivation: `derived_from`, `digitized_from`, `reconstructed_from`
- endpoint dependence: `paired_with`, `repeated_measure_of`, `shares_patients_with`

Each relation carries `source_ids`, a confidence level, and reviewer notes.

## Minimal promotion rule

A scout candidate can enter the curated registry when it has:

1. at least one direct primary or repository source;
2. a resolvable study and cohort identity;
3. an explicit statement of available data resolution;
4. accession/access details checked against the landing page;
5. known and unknown cohort-overlap risks recorded; and
6. a reviewer decision separate from the discovering agent.
