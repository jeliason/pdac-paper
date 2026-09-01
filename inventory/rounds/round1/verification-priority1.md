# Priority dataset verification — round 1

Status: source-checked machine verification with targeted file-level spot checks. This is a review artifact, not an evidence registry or calibration admission list.

All reports passed the strict `VerificationReport` Pydantic model. A dataset is not calibration-ready merely because its identity and files are verified.

## round1_001: AACR Project GENIE BioPharma Collaborative Pancreatic Cancer Cohort v1.0-public

- Verdict: `verified_with_corrections`
- Model utility: `needs_observation_model`
- Interpretation: This release can calibrate longitudinal CA19-9 and real-world response/progression observations against patient-linked treatment histories and OS/PFS. The current model lacks a CA19-9 observation model and survival/recurrence hazard; additionally, its mechanism set does not represent chemotherapy exposures. Thus direct calibration is not currently supported without an observation/end-point extension, with regimen effects initially handled empirically or through a subsequent mechanistic scenario extension.

Verified usable observations:

- 1,109 unique patients and 1,130 samples in the verified PANC v1.0-public release metadata.
- Longitudinal, patient-linked cancer-directed regimen exposure intervals and radiation records; investigational drugs can be masked and no dosing is provided.
- Repeated imaging-report cancer-status/response categories and anatomic-site fields, plus repeated monthly medical-oncology assessments.
- Repeated tumor-marker observations including CA19-9 marker type, numeric value, units, normal ranges, and timing relative to first project-cancer diagnosis.
- Right-censored OS and PFS-derived time/status variables, with documented endpoint-specific event and censoring rules.
- Histology, pathology-report, clinical-grade panel-test, and linked GENIE genomic identifiers for filtering or stratification.

Corrections and unresolved claims:

- `partially_verified` — PDAC specificity and denominator: Histology filtering is required. Eligibility includes Pancreatic Adenocarcinoma (PAAD), pancreatic adenosquamous carcinoma, acinar cell carcinoma, and undifferentiated pancreatic carcinoma—not PDAC alone. A PDAC/PAAD patient count is not established by the landing page, guide, or exposed Synapse metadata.
- `partially_verified` — Released files and downloadability: AACR states that complete post-processed data are available on Synapse. The official release folder exposes clinical-data file entities, including patient_level_dataset.csv, cancer-level diagnosis files, regimen_cancer_level_dataset.csv, ca_radtx_dataset.csv, pathology_report_level_dataset.csv, imaging_level_dataset.csv, med_onc_note_level_dataset.csv, tm_level_dataset.csv, and cancer_panel_test_level_dataset.csv. However, the audited official pages did not expose an actual file-download control or manifest URL; open download is therefore not verified.
- `partially_verified` — Publication linkage and overlap with a PDAC outcomes study: The release guide cites cross-cancer GENIE-BPC methods and quality-assurance publications, including the genieBPC processing-pipeline publication, but no primary publication reporting this PANC v1.0-public cohort or a PDAC-specific outcomes analysis was established in the audited sources. No patient-level cross-study linkage or overlap field was verified.

Remaining blockers:

- Obtain and inspect the official downloadable Synapse files or a file manifest to verify actual download access, row counts, missingness, and module completeness.
- Derive and validate the PAAD/PDAC analytic denominator from cancer_level_dataset_index.csv; do not treat all 1,109 patients as PDAC.
- Inspect treatment fields to identify usable standard chemotherapy regimens and quantify investigational-drug masking.
- Check CA19-9 completeness, units, assay/reference-range heterogeneity, and timing relative to systemic treatment before longitudinal calibration.
- Confirm whether imaging fields contain only curated report assessments/sites or any quantitative lesion measurements; the guide verifies categorical assessments, not RECIST target-lesion measurements.
- Define a censoring-aware metastatic transition endpoint; documented site-specific metastasis times alone are explicitly not valid time-to-event endpoints.

Next action: Request/download the Synapse release through the official access path, archive its manifest and data-use terms, then create a PAAD-only linked analytic extract using record_id/cohort/ca_seq. Audit per-patient availability of CA19-9, imaging, regimens, OS/PFS, and metastasis fields before constructing a CA19-9/progression observation model.

Primary/official sources:

- https://aacrprojectgenie.org/data/panc-1-0-public/
- https://www.aacr.org/wp-content/uploads/2026/03/GENIE-BPC-PANC-1.0-public-Analytic-Data-Guide.pdf
- https://www.synapse.org/Synapse:syn72666404
- https://www.synapse.org/Synapse:syn72666498

## round1_006: Single-nucleus and spatial transcriptome profiling of pancreatic cancer identifies multicellular dynamics associated with neoadjuvant treatment

- Verdict: `verified_with_corrections`
- Model utility: `needs_observation_model`
- Interpretation: This dataset can calibrate or test treatment-conditioned compartment fractions and spatial tumor/CAF/immune program observations, with hierarchical donor and AOI/segment structure. It is not currently a direct fit to the present mechanistic model because the released measurements are transcriptomic/imaging observations requiring an observation model, treatment is heterogeneous and non-random, and the model lacks chemotherapy and losartan mechanisms. Nivolumab exposure exists only in a very small heterogeneous subset; no survival/recurrence, metastatic-lesion, CA19-9, or ctDNA observation model is established for this cohort.

Verified usable observations:

- Patient/tumor-level snRNA-seq compartment compositions and malignant/CAF program scores across 43 primary PDAC tumors: 18 untreated and 25 neoadjuvant-treated.
- GeoMx AOI/segment-level raw and normalized whole-transcriptome counts, segment properties, and a laboratory worksheet for 21 PDAC tumors: 14 untreated and 7 heterogeneous neoadjuvant-treated.
- Within-tumor spatial epithelial, CAF, and immune segment expression and deconvolution observations; 18 DSP tumors are matched to snRNA-seq.
- Treatment-associated, non-random cross-sectional differences in tumor/immune/stromal composition and transcriptional programs.
- MIBI-derived composition comparison is available in the publication for a nested seven-tumor subset, but reusable raw-image downloads were not independently verified.

Corrections and unresolved claims:

- `partially_verified` — Dataset identity and accessions: The primary publication explicitly identifies GSE202051 for snRNA-seq and GSE199102 for NanoString GeoMx reads/count matrices. The GSE199102 landing page identifies BioProject PRJNA818705. The supplied record should not imply that PRJNA818705 covers the snRNA-seq accession as well: GSE202051 instead displays BioProject PRJNA834096.
- `partially_verified` — Patient/donor identifiers and cross-file linkage: The paper analyzes nuclei by patient ID and states that 18 of 21 DSP tumors have matching snRNA-seq; it also identifies downloadable GeoMx laboratory-worksheet and segment-properties files. However, the audited landing pages do not establish the exact patient-ID field names, whether all GEO files use a common donor key, or a donor-to-Science-Data-Bank-image linkage key. Those mappings remain unresolved without inspecting the downloadable tables/files.
- `partially_verified` — Endpoints and censoring variables: Directly supported observations are cell/nucleus composition, expression programs, and GeoMx AOI-segment expression/deconvolution by treatment status. Treated surgical samples also have pathology treatment-response grades in the publication. The reported TTP/OS analyses, including 154 progression events and 167 deaths, were conducted in separate TCGA and PanCuRx/ICGC bulk-RNA-seq cohorts rather than the 43-patient spatial/snRNA-seq cohort. No audited GEO landing page establishes released patient-level survival time, event, or censoring variables for this candidate dataset.

Remaining blockers:

- Inspect the GSE199102 laboratory worksheet and segment-properties file to identify patient, specimen, ROI, AOI/segment, tissue-compartment, and treatment fields and determine the complete linkage graph.
- Inspect GSE202051 H5AD observation metadata to identify donor/specimen/treatment identifiers, distinguish PDAC tumors from normal pancreas and organoids, and test linkage to the GeoMx worksheet.
- Determine whether the Science Data Bank record exposes downloadable raw images, processed MIBI segmentation/cell tables, image-to-patient identifiers, and a usable license.
- Establish whether pathology response grade and other clinicopathologic variables in the publication supplement are keyed to released donor IDs; do not assume survival/event/censoring columns are available.

Next action: Download and inspect the GSE199102 worksheet/segment-properties TXT files and GSE202051 aggregate H5AD metadata; construct a donor–specimen–ROI/AOI–modality linkage table, retain the 21-tumor DSP subset separately from the 43-tumor snRNA-seq cohort, and only then define hierarchical observation likelihoods.

Primary/official sources:

- https://doi.org/10.57760/sciencedb.01706
- https://pmc.ncbi.nlm.nih.gov/articles/PMC10290535/
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199102
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202051

## round1_007: Gemcitabine and nab-paclitaxel with or without the VDR agonist paricalcitol for metastatic pancreatic cancer: a randomized, multiarm, run-in phase trial

- Verdict: `verified_with_corrections`
- Model utility: `needs_mechanistic_extension`
- Interpretation: This is genuinely usable paired IPD for treatment-conditioned tumor, immune, myeloid, CAF, tumor/stroma, and spatial-distance observations, with randomized arm and patient-level pre/on pairing. It adds a within-patient pharmacodynamic axis absent from the current corpus. The present model still lacks gemcitabine/nab-paclitaxel and paricalcitol/VDR mechanisms, so treatment-effect calibration requires a mechanistic extension; public RECIST/PFS/OS are absent.

Verified usable observations:

- Checksum-verified CC BY 4.0 archive with six machine-readable XLSX tables from metastatic pancreatic biopsy whole slides.
- VDR panel: 707,874 cells from 35 patients and 433 MSI/ROI identifiers, including 14 patients with matched pre/on-treatment material.
- Fibroblast panel: 439,244 phenotype rows and a 389-row MSI-level density table from 35 patients, including 13 patients with matched pre/on-treatment material.
- One panel includes VDR with CD4+ T cells, CD8+ T cells, CD4−CD8− T cells, macrophages, other immune cells, stromal cells, pan-cytokeratin-positive tumor cells, and DAPI nuclei.
- A second panel identifies fibroblasts by alpha-SMA and FAP positivity, with pan-cytokeratin and DAPI included.
- Patient, pre/on-treatment timepoint, randomized arm, metastatic biopsy site, ROI, coordinates, tissue area, and phenotype are linked at row level; public RECIST/PFS/OS variables are absent.

Corrections and unresolved claims:

- `partially_verified` — PDAC specificity: The trial eligibility specifies histologically confirmed metastatic pancreatic adenocarcinoma or poorly differentiated carcinoma and excludes neuroendocrine and acinar carcinomas. Zenodo labels the dataset with the keyword “pancreatic adenocarcinoma.” The current archive carries no per-biopsy histology field, so strict all-sample PDAC status remains unresolved.
- `contradicted` — Clinical endpoints and censoring variables: The registry defines safety, overall survival, response rate, and progression-free survival as trial outcomes, but it states “No Results Posted.” The Zenodo record describes processed tissue mIF data and does not document RECIST, safety, survival-time, event, censoring, recurrence, or clinical follow-up fields. The public dataset should not be treated as providing patient-level endpoint or censoring variables.

Remaining blockers:

- Are every released biopsy and imaged specimen histologically PDAC, versus the broader registry eligibility category of pancreatic adenocarcinoma or poorly differentiated carcinoma?
- Why does the VDR panel contain 14 paired patients while the fibroblast MSI-level table contains 13, and which paired patients overlap across both panels?
- What exact biopsy day/cycle and dose/exposure correspond to the coarse pre/on labels?
- Can the 35 public mIF IDs be linked under an appropriate agreement to patient-level RECIST, safety, PFS, and OS data?

Next action: Admit v1.0.1 as verified paired individual-level mIF evidence. Build patient-panel-timepoint-arm-ROI summaries with area-normalized cell densities and spatial metrics, preserve patient/ROI hierarchy, and prototype likelihoods for within-patient change and treatment-by-time interaction before adding gemcitabine/nab-paclitaxel and paricalcitol/VDR mechanisms.

Primary/official sources:

- https://clinicaltrials.gov/study/NCT03520790
- https://www.nature.com/articles/s43018-026-01165-8
- https://zenodo.org/records/17969216

## round1_009: Multiplexed imaging mass cytometry analysis characterizes the vascular niche in pancreatic cancer

- Verdict: `verified_with_corrections`
- Model utility: `needs_observation_model`
- Interpretation: This is strong cross-sectional evidence for spatial cellular composition and tumor/immune/myeloid/stromal/endothelial/vascular relationships already represented mechanistically. It requires an explicit imaging-to-model observation layer and donor/ROI hierarchy; it cannot currently calibrate longitudinal treatment response, survival/recurrence, metastatic compartments, CA19-9/ctDNA, chemotherapy, or paricalcitol effects.

Verified usable observations:

- Nine resected human PDAC donors, with 35 pathology-guided IMC ROIs (P1: 3; P2-P9: 4 each).
- More than 140,000 single cells measured using a 26-antibody IMC panel, with available cell-type and neighborhood annotations in the released RDS.
- ROI-resolved raw marker images, processed OME-TIFFs, nuclear and whole-cell segmentation masks, and marker-intensity TXT files support reconstruction of cell counts, densities, and spatial coordinates.
- Case/ROI-linked image assets support donor-clustered estimation of tumor, immune, myeloid, stromal/collagen, and endothelial composition and vessel-proximity/spatial-neighborhood summaries.
- Table S1 supplies donor-level age, sex, grade, TNM, lymphovascular invasion, surgical margins, and pathology notes; it does not verify survival, recurrence, treatment exposure, or censoring data.

Corrections and unresolved claims:

- `partially_verified` — Unique donor count versus ROI and cell counts: The correct study-level count is 9 patients, 35 ROIs, and more than 140,000 cells. Table S1 assigns P1 through P9 and lists 3 ROIs for P1 plus 4 each for P2-P9, totaling 35. The source manuscript is internally inconsistent: its abstract reports 35 ROIs, whereas a Results/Discussion passage reports 34. The segmentation archive contains 35 ROI directories/masks, supporting 35 as the released-data count. Cells and ROIs are nested observations, not independent patients.
- `partially_verified` — Patient and ROI linkage: Cross-file linkage is verified for the imaging and segmentation assets: case and ROI tokens occur in raw-image and segmentation paths (for example, PDAC56841 ROI 01) and Table S1 maps patient labels P1-P9 to specimen IDs and ROI counts. The H&E archive contains the same nine case-level identifiers. However, the RDS contents/metadata schema were not exposed by the landing page or manifest; linkage from individual RDS cell records to patient and ROI identifiers remains unresolved until the RDS is inspected.
- `partially_verified` — Longitudinal, paired, treatment, and outcome structure: The evidence establishes one resection-specimen spatial-imaging set per patient with multiple within-specimen ROIs; no longitudinal or pre/post-treatment pairing is documented. Supplementary Table S1 provides age, sex, grade, TNM stage, lymphovascular invasion, margins, and pathology notes, but no treatment-arm, survival, recurrence, time-to-event, or censoring variables were verified in the released documentation. Whether unexamined RDS metadata contain additional clinical variables is unresolved.
- `partially_verified` — Overlap with the described publication and prior cohorts: Direct overlap with the named publication is verified because the Zenodo record explicitly states that it contains all data supporting that publication. The manuscript states that the CHTN specimens had been previously characterized, but the available sources do not establish participant-level overlap with a particular external Penn/CHTN dataset; that broader overlap remains unresolved.

Remaining blockers:

- Inspect PDAC_IMC_Seurat_FINAL.rds to verify its cell metadata columns, especially patient/specimen ID, ROI ID, coordinates, cell type, neighborhood, and area/scale fields.
- Determine whether the RDS contains any clinical, treatment, or outcome metadata beyond Table S1.
- Resolve participant-level overlap with the previously characterized CHTN cohort cited by the paper before pooling with other Penn/CHTN PDAC data.
- Use 35, not 34, as the released ROI count unless a formal author correction identifies one archived ROI as excluded from analysis.

Next action: Download and inspect the RDS plus the ROI/segmentation manifests; construct a donor-to-ROI linkage table from the verified specimen IDs, then derive donor-clustered spatial composition and vessel-distance observations.

Primary/official sources:

- https://aacrjournals.org/cancerres/article-abstract/84/14/2364/746369/Multiplexed-Imaging-Mass-Cytometry-Analysis?redirectedFrom=fulltext
- https://aacrjournals.org/cancerres/article-split/84/14/2364/746369/Multiplexed-Imaging-Mass-Cytometry-Analysis
- https://pmc.ncbi.nlm.nih.gov/articles/PMC11250934/
- https://zenodo.org/records/10246315
- https://zenodo.org/records/10246315/preview/HE_Images_40x_SVS.zip?include_deleted=0
- https://zenodo.org/records/10246315/preview/Raw_Data_TIFF_Files.zip?include_deleted=0
- https://zenodo.org/records/10246315/preview/Segmentation_Files.zip?include_deleted=0

## round1_011: REVOLUTION phase 1 trial public clinical, laboratory, serum-proteomic, and immune-monitoring data

- Verdict: `verified_with_corrections`
- Model utility: `needs_mechanistic_extension`
- Interpretation: The release is useful for arm-linked longitudinal biomarker and clinical-outcome calibration, but the trial regimens include gemcitabine/nab-paclitaxel, ipilimumab, and hydroxychloroquine, for which the current model has no chemotherapy, CTLA-4, or hydroxychloroquine mechanisms. Moreover, PFS/OS require a survival/recurrence hazard not in the present model, and CA19-9 has no current observation model. Olink cytokine/immune proteins and flow-derived immune populations could support observation-model extensions or limited anti-PD-1-related exploratory analyses.

Verified usable observations:

- Thirty released A/B participants with assigned regimen, baseline tumor burden, baseline CA19-9, baseline CEA, RECIST best overall response, PFS duration/event status, and OS duration/event status.
- Repeated routine clinical laboratory measurements with study-day timing, test units, reference ranges, baseline values, and changes from baseline; serial CA19-9 and CEA were not verified.
- Repeated serum Olink NPX protein observations and peripheral-blood flow-cytometry percent-of-parent-population observations, linkable by deidentified participant ID and treatment arm.
- Selected tumor genomic summary observations: MSI classification and TMB at baseline or archival timepoint, plus mutation-call summaries.

Corrections and unresolved claims:

- `contradicted` — Unique participant count versus trial enrollment: The released subject-level clinical CSV has 30 data rows: 15 deidentified IDs in cohort A (1A–15A) and 15 in cohort B (1B–15B). Thus the public A/B clinical dataset contains 30 unique participants, not the registry's full trial enrollment of 45. The registry includes cohort C, whereas the repository release lists A/B data only.

Remaining blockers:

- Whether all released Olink and flow records cover the same 30 participants and which participants/timepoints overlap across modalities requires programmatic file-level counting.
- No released treatment-administration dates, doses, exposure intensity, or dated imaging assessments were verified.
- The repository does not establish a license, a DOI/versioned archive, or whether its summary data are complete representations of the publication analysis sets.
- The public release omits registry cohort C despite total registry enrollment of 45; no public C-cohort subject-level data were verified.

Next action: Acquire and checksum the repository at a recorded commit; programmatically count IDs and timepoints in every CSV, build the manuscript.id linkage matrix, and restrict initial use to A/B arm-linked clinical/laboratory/Olink/flow observations while explicitly excluding serial CA19-9/CEA, dosing, imaging-time, and cohort-C analyses.

Primary/official sources:

- https://clinicaltrials.gov/study/NCT04787991
- https://github.com/ParkerICI/revolution-trial-data
- https://github.com/ParkerICI/revolution-trial-data/blob/main/clinical-data/REV_labs_public.csv
- https://github.com/ParkerICI/revolution-trial-data/tree/main/clinical-data
- https://github.com/ParkerICI/revolution-trial-data/tree/main/translational-data
- https://pmc.ncbi.nlm.nih.gov/articles/PMC12863344/
- https://raw.githubusercontent.com/ParkerICI/revolution-trial-data/refs/heads/main/clinical-data/REV_clinical_data_public.csv
- https://raw.githubusercontent.com/ParkerICI/revolution-trial-data/refs/heads/main/clinical-data/REV_labs_public.csv
- https://raw.githubusercontent.com/ParkerICI/revolution-trial-data/refs/heads/main/translational-data/REV_cohortA_olink_public.csv

## round1_019: PanTrack: Longitudinal Pancreatic Cancer Tracking Benchmark

- Verdict: `verified_with_corrections`
- Model utility: `needs_scenario_extension`
- Interpretation: The release can inform an imaging observation model and longitudinal primary-lesion segmentation-derived burden trajectories. Its explicitly linked liver metastases would require a metastatic-lesion compartment absent from the current model. Patient-level therapy, dosing, survival/recurrence, and clinical response endpoints are not released, so it cannot calibrate chemotherapy effects, treatment-response mechanisms, or survival hazards.

Verified usable observations:

- Per-scan portal-venous CT volumes and lesion instance segmentation masks for 161 examinations across 45 pancreatic-adenocarcinoma patients.
- Patient-linked, chronologically ordered serial scan identifiers, allowing derivation of per-patient imaging intervals from the released scan IDs, subject to unresolved date-shifting/de-identification status.
- Lesion-level consecutive baseline-to-follow-up correspondence, lesion centroids, propagated points, and merge/vanishing annotation states in tracking.json.
- Per-scan lesion organ and anatomic-location metadata, with explicit caution that its lesion numbering differs from mask instance labels.
- Derived longitudinal lesion volumes or diameters for annotated primary pancreatic lesions and radiologist-selected hepatic metastases; liver coverage is incomplete and should not be interpreted as whole-liver tumor burden.

Corrections and unresolved claims:

- `partially_verified` — PDAC specificity: Both the repository and publication describe 45 patients with pancreatic adenocarcinoma. Neither source establishes histopathologic PDAC restriction, diagnostic criteria, or exclusion of other pancreatic adenocarcinoma histologies. The dataset should therefore not be labeled histology-confirmed PDAC.
- `partially_verified` — Treatment/arm linkage and clinical endpoints: The primary publication states that the cohort includes patients with long-term stable chemotherapy and rapid progression, but it provides no patient-level treatment assignment. The released schema documents imaging, masks, organ metadata, patient scan order, tracking points, and a suggested split; it does not document treatment/arm fields or survival, recurrence, RECIST, death, or censoring variables. Absence from undocumented file contents cannot be established beyond this published release schema.

Remaining blockers:

- Is the pancreatic-adenocarcinoma cohort histologically confirmed PDAC, and are any non-PDAC adenocarcinoma subtypes included?
- Were YYYYMMDD values in released scan identifiers consistently shifted/de-identified, and can they be used as true interscan intervals?
- Are treatment regimens, timing, and clinical outcome data available through a controlled-access companion source?
- What selection rule determined which hepatic metastases were annotated, beyond radiologist relevance?

Next action: Include as an open longitudinal imaging/lesion-tracking asset, labeled pancreatic adenocarcinoma rather than confirmed PDAC. Use only annotated-lesion imaging trajectories and explicitly model partial hepatic annotation; do not infer treatment exposure, response, survival, or clinical disappearance from the release.

Primary/official sources:

- https://arxiv.org/abs/2605.23118
- https://arxiv.org/pdf/2605.23118
- https://huggingface.co/datasets/mrokuss/PanTrack
- https://huggingface.co/datasets/mrokuss/PanTrack/blob/main/images/PanTrack_001_20220111_0000.nii.gz
- https://huggingface.co/datasets/mrokuss/PanTrack/resolve/main/patients.json?download=true
- https://huggingface.co/datasets/mrokuss/PanTrack/resolve/main/tracking.json?download=true
- https://huggingface.co/datasets/mrokuss/PanTrack/tree/main
