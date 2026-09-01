# PDAC data inventory: scouting round 1

> The scout index remains unverified discovery output, not curated evidence records or Maple targets.
> Six priority candidates now have separate source-checked verification reports below.

## Result

- 10 completed scout assignments
- 72 raw candidate records
- 58 exact-linkage candidate clusters
- 14 repeated discoveries merged
- 8 candidates discovered by more than one scout

Deduplication is conservative and deterministic: records merge only when they share an exact normalized title, accession, publication identifier, or direct source URL. Near-duplicates may remain.

## Candidates by scout

| Value | Count |
|---|---:|
| `omics_mechanistic` | 8 |
| `omics_repository` | 8 |
| `biomarker_clinical` | 8 |
| `clinical_literature` | 7 |
| `clinical_registry` | 7 |
| `imaging_natural_history` | 7 |
| `biomarker_repository` | 7 |
| `pharmacology_response` | 7 |
| `microenvironment_literature` | 7 |
| `microenvironment_repository` | 6 |

## Access status

| Value | Count |
|---|---:|
| `open_download` | 25 |
| `controlled_access` | 17 |
| `summary_only` | 12 |
| `supplement_only` | 7 |
| `available_on_request` | 7 |
| `unclear` | 4 |

## Data resolution

| Value | Count |
|---|---:|
| `individual_patient` | 21 |
| `patient_resolved_figure_or_table` | 14 |
| `mixed` | 13 |
| `sample_level_omics` | 12 |
| `aggregate_summary` | 6 |
| `time_to_event_curve` | 5 |
| `image_level` | 1 |

## High-priority verification queue

This ordering is a triage heuristic, not an evidence grade. It favors open access, patient/sample-level resolution, explicit accessions, repository support, and repeated discovery.

| Rank | Candidate | Access | Resolution | Hits | Accessions |
|---:|---|---|---|---:|---|
| 1 | AACR Project GENIE BioPharma Collaborative Pancreatic Cancer Cohort v1.0-public | `open_download` | `individual_patient` | 3 | GENIE-BPC-PANC-1.0-public |
| 2 | Multimodal mapping of the tumor and peripheral-blood immune landscape in human pancreatic cancer | `open_download` | `sample_level_omics` | 3 | GSE155698 |
| 3 | Single-Cell RNA-seq Highlights Intratumoral Heterogeneity and Malignant Progression in PDAC | `open_download` | `individual_patient` | 2 | CRA001160, PRJCA001063 |
| 4 | Australian Pancreatic Cancer Genome Initiative / ICGC PACA-AU (now APGI-AU in ICGC-ARGO) | `controlled_access` | `individual_patient` | 5 | PACA-AU, APGI-AU |
| 5 | CPTAC Pancreatic Ductal Adenocarcinoma Discovery Study | `open_download` | `sample_level_omics` | 2 | PDC000270, PDC000271, PDC000272, phs001287, CPTAC-PDA |
| 6 | Single-nucleus and spatial transcriptome profiling of pancreatic cancer identifies multicellular dynamics associated with neoadjuvant treatment | `open_download` | `mixed` | 2 | GEO:GSE199102, GEO:GSE202051, SRA:PRJNA818705, DUOS:000139, Science Data Bank:10.57760/sciencedb.01706, Single Cell Portal:SCP1089, Single Cell Portal:SCP1096 |
| 7 | Gemcitabine and nab-paclitaxel with or without the VDR agonist paricalcitol for metastatic pancreatic cancer: a randomized, multiarm, run-in phase trial | `open_download` | `individual_patient` | 1 | Zenodo concept:10.5281/zenodo.17771349; current v1.0.1:10.5281/zenodo.17969216; ClinicalTrials.gov:NCT03520790 |
| 8 | High-dimensional mass cytometry reveals stemness state heterogeneity in pancreatic ductal adenocarcinoma | `open_download` | `individual_patient` | 1 | Zenodo:10.5281/zenodo.10824571 |
| 9 | Multiplexed imaging mass cytometry analysis characterizes the vascular niche in pancreatic cancer | `open_download` | `individual_patient` | 1 | Zenodo:10.5281/zenodo.10246315 |
| 10 | Pancreatic Cancer (MSK, 2024) clinicogenomic cohort | `open_download` | `individual_patient` | 1 | cBioPortal:pdac_msk_2024 |
| 11 | REVOLUTION phase 1 trial public clinical, laboratory, serum-proteomic, and immune-monitoring data | `open_download` | `individual_patient` | 1 | NCT04787991 |
| 12 | PDAC Prognosis Biomarkers in Genomic and Transcriptomic Molecular Data | `controlled_access` | `individual_patient` | 3 | phs002347.v1.p1 |
| 13 | Activated stroma dictates response to gemcitabine in combination with nab-paclitaxel in pancreatic ductal adenocarcinoma patient-derived xenografts | `open_download` | `sample_level_omics` | 1 | GSE234259, GSE234257, GSE234258, PRJNA980635 |
| 14 | Elucidation of tumor-stromal heterogeneity and the ligand-receptor interactome by single-cell transcriptomics in real-world pancreatic cancer biopsies | `open_download` | `sample_level_omics` | 1 | GSE156405, PRJNA657844, SRP277925 |
| 15 | IL-1β+ tumor-associated macrophages fuel pathogenic inflammation in pancreatic cancer — human PDAC scRNA-seq | `open_download` | `sample_level_omics` | 1 | GSE217845, PRJNA901009 |
| 16 | Integrating microarray-based spatial transcriptomics and single-cell RNA-seq reveals tissue architecture in pancreatic ductal adenocarcinomas | `open_download` | `mixed` | 1 | GEO:GSE111672, BioProject:PRJNA437847, SRA:SRP134863 |
| 17 | Spatial transcriptomic analysis of primary and metastatic pancreatic cancers highlights tumor microenvironmental heterogeneity | `open_download` | `sample_level_omics` | 1 | GSE272362, Zenodo: 10712047 |
| 18 | Effects of chemotherapy on human pancreatic adenocarcinoma and its tumor microenvironment | `open_download` | `sample_level_omics` | 1 | GSE205013, PRJNA843078 |
| 19 | PanTrack: Longitudinal Pancreatic Cancer Tracking Benchmark | `open_download` | `image_level` | 1 | Hugging Face: mrokuss/PanTrack, arXiv:2605.23118 |
| 20 | TCGA Pancreatic Adenocarcinoma Project with PDAC Histology Subset | `open_download` | `mixed` | 1 | TCGA-PAAD |

## Repeated discoveries

- **AACR Project GENIE BioPharma Collaborative Pancreatic Cancer Cohort v1.0-public** — 3 records from clinical_literature, clinical_registry, imaging_natural_history.
- **Multimodal mapping of the tumor and peripheral-blood immune landscape in human pancreatic cancer** — 3 records from biomarker_repository, omics_mechanistic, omics_repository.
- **Single-Cell RNA-seq Highlights Intratumoral Heterogeneity and Malignant Progression in PDAC** — 2 records from omics_mechanistic, omics_repository.
- **Australian Pancreatic Cancer Genome Initiative / ICGC PACA-AU (now APGI-AU in ICGC-ARGO)** — 5 records from clinical_literature, clinical_registry, omics_repository.
- **CPTAC Pancreatic Ductal Adenocarcinoma Discovery Study** — 2 records from clinical_literature, omics_repository.
- **Single-nucleus and spatial transcriptome profiling of pancreatic cancer identifies multicellular dynamics associated with neoadjuvant treatment** — 2 records from microenvironment_repository, omics_repository.
- **PDAC Prognosis Biomarkers in Genomic and Transcriptomic Molecular Data** — 3 records from clinical_literature, clinical_registry, omics_repository.
- **Circulating Nucleic Acids Are Associated With Outcomes of Patients With Pancreatic Cancer** — 2 records from biomarker_clinical, biomarker_repository.

## Priority verification pass

Six candidates were checked against official repository pages, primary publications,
dataset documentation, trial records, and—where practical—the downloadable files.
All six exist and contain potentially usable data, but every scout record required at
least one correction. The complete Pydantic-validated reports are in:

- `verification-priority1.md` — human review report
- `verification-priority1.json` — machine-readable report collection

Important corrections include:

- GENIE PANC contains 1,109 pancreatic-cancer patients and 1,130 samples, not a
  pre-filtered PDAC-only denominator; direct Synapse download was not verified.
- GSE199102/GSE202051 are cross-sectional treated-versus-untreated resection cohorts,
  not matched pre/post-treatment specimens.
- The current paricalcitol mIF release is Zenodo v1.0.1 (17969216). Its checksum-matched
  archive contains explicit patient, pre/on-treatment, arm, metastatic-site, ROI, and
  cell-level fields. The VDR panel has 707,874 cells from 35 patients, including 14
  matched pre/on patients; the fibroblast MSI table contains 13 matched patients.
- The vascular-niche IMC release contains 9 donors and 35 released ROIs; the paper is
  internally inconsistent where one passage says 34 ROIs.
- The public REVOLUTION clinical file contains 30 subjects (15 each in cohorts A/B),
  not the registry's full enrollment of 45; it includes explicit PFS/OS censoring flags.
- PanTrack contains 45 pancreatic-adenocarcinoma patients and 161 longitudinal CTs,
  but no released treatment, RECIST, survival, or censoring data.

## Next step

Continue verification with the remaining high-priority clusters. For the six checked
candidates, construct modality-specific extraction audits before calibration admission:
missingness, usable patient counts, hierarchy/linkage, units, censoring, and observation-
model requirements. No candidate should enter the calibration corpus solely because its
identity and files were verified.
