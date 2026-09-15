# PDAC virtual population paper — manuscript map

This is the PDAC application paper. The statistical validation and benchmarking
of Bayes-VPop belong in the separate methods paper. Here, Bayes-VPop is the fitting engine,
not the scientific subject.

## Working paper question

- What can a calibrated mechanistic virtual population reveal about biological
  heterogeneity in pancreatic ductal adenocarcinoma and heterogeneous response
  to GVAX and nivolumab?

## Working title

- **A calibrated virtual population model of pancreatic cancer heterogeneity and
  neoadjuvant immunotherapy response**

## Abstract

- PDAC has marked stromal and immune heterogeneity and generally poor response to
  immunotherapy.
- We constructed a mechanistic QSP model and a source-backed calibration corpus
  spanning untreated PDAC, tumor progression, GVAX, and GVAX plus nivolumab.
- We calibrated a virtual population rather than a single nominal patient.
- The fitted population reproduces 84 of 93 statistics within 90% posterior-
  predictive intervals.
- Calibration preserves most literature-informed centers while broadly
  increasing inferred between-patient variation.
- Incremental nivolumab produces heterogeneous CD8/Treg changes rather than a
  uniform favorable shift.
- An independent resected-PDAC cohort supports mean CD8 density but exposes
  macrophage-scale, distribution-shape, and cross-patient-covariance mismatches.
- Close with the intended use and the limits of the model.

## Introduction

- Clinical problem
  - PDAC remains highly lethal and immunologically resistant.
  - GVAX and checkpoint blockade alter the tumor immune microenvironment, but
    responses vary substantially across patients.
- Modeling problem
  - A single nominal QSP patient cannot represent the observed variation in
    tumor, stromal, and immune measurements.
  - Published PDAC evidence is fragmented across studies, assays, cohorts, and
    treatment settings.
- Gap
  - Existing PDAC QSP work does not provide a calibrated joint population that
    connects mechanistic heterogeneity to treatment-response heterogeneity.
- Objective
  - Build and calibrate a PDAC virtual population from published evidence.
  - Determine which biological features vary across the inferred population.
  - Use paired simulations to characterize heterogeneous responses to GVAX and
    incremental nivolumab treatment.

## Results

### 1. A mechanistic PDAC model connects tumor, stroma, and immunity across treatment scenarios

- Summarize the biological modules and compartments.
- Show the modeled interactions most relevant to the paper's biological claims.
- Define the untreated, progression, GVAX, and GVAX plus nivolumab scenarios.
- State what the model does not represent and which clinical claims are outside
  scope.

### 2. A source-backed evidence corpus defines the calibratable population

- Describe the baseline, progression, and neoadjuvant evidence.
- Summarize targets by biological system, scenario, measurement type, and cohort.
- Explain the mapping from published measurements to model observables.
- Describe which evidence constrains population centers versus population
  variation.
- Introduce the biological prior and fixed correlation structure only as needed
  to understand the PDAC population.

### 3. The calibrated virtual population reproduces the retained PDAC evidence

- Present posterior predictive checks for every fitted target.
- Show performance by scenario and biological subsystem.
- Identify systematic successes and remaining mismatches.
- Distinguish calibration performance from external prediction.

### 4. Calibration changes specific features of the inferred PDAC population

- Compare prior and posterior population centers and widths.
- Map the largest supported changes back to interpretable mechanisms.
- Emphasize biological patterns rather than listing parameters.
- Report where the data leave the prior essentially unchanged.

### 5. The inferred population captures clinically relevant PDAC heterogeneity

- Select a small set of interpretable baseline population features, such as:
  - CD8/Treg balance;
  - progenitor and terminal CD8 exhaustion;
  - macrophage M1/M2 balance;
  - dendritic-cell abundance or maturation;
  - stromal and collagen burden;
  - untreated tumor growth.
- Show distributions within posterior population draws.
- Identify coherent biological phenotypes or axes only if they are robust and
  interpretable.

### 6. Exact paired virtual-patient simulations reveal heterogeneous immunotherapy responses

- Compare untreated progression, GVAX, and GVAX plus nivolumab in the same
  virtual patients using exact QSP simulations.
- Define response using biological or tumor endpoints.
- Quantify the fraction and range of patients with favorable, neutral, and
  unfavorable responses.
- Relate baseline biological features to treatment response without claiming
  causal biomarkers unless the analysis supports that interpretation.
- Report nested 125-, 250-, and 500-patient checks and retain the largest
  population only if the conclusions are stable.

### 7. Predictive evaluation tests the population outside its calibration data

- Use the Sivakumar et al. publication-level cohort, which was not part of the
  whole-model calibration corpus.
- State exactly what was withheld and why it is informative.
- Compare predicted cohort summaries with withheld observations.
- Describe the result as a limited predictive test, not broad clinical
  validation.
- Report the CD8 successes and the macrophage/covariance failures separately.

## Discussion

- Principal biological finding from the inferred PDAC population.
- What the population suggests about heterogeneous response to GVAX and
  nivolumab.
- How the findings relate to existing experimental and clinical literature.
- What a population model adds beyond a nominal-patient QSP analysis.
- Limitations
  - aggregate and cross-study calibration data;
  - fixed between-parameter correlation;
  - model structural uncertainty and omitted biology;
  - diagnosis and cohort-selection assumptions;
  - emulator and fitting approximations;
  - no individual-patient or survival prediction claim.
- Experimental or clinical measurements that would most reduce uncertainty.
- Appropriate future uses of the virtual population.

## Methods

- Model lineage and reporting scope.
  - Identify the systemic QSP model of Wang et al. (iScience, 2022) and the HCC
    spQSP model of Zhang et al. (PNAS, 2026) as the cumulative foundation.
  - State that the present work uses and extends the non-spatial ODE component;
    it does not use the HCC agent-based spatial component.
  - Summarize inherited compartments and modules and refer readers to the two
    predecessor papers for their complete formulations.
  - Give complete state definitions and equations for every new or materially
    modified PDAC mechanism, including its coupling to inherited modules.
- PDAC-specific and materially modified model components.
  - PDAC tumor growth, vascular support, diagnosis-state initialization, and
    tumor-volume accounting.
  - Dendritic-cell lineage specialization and antigen-presentation routing.
  - CD8 and CD4 T-cell state transitions, local cytokine niches, exhaustion,
    and stromal regulation.
  - PDAC stellate-cell/CAF subtype dynamics and extracellular-matrix mechanics.
  - PDAC-specific cytokine and myeloid couplings.
  - GVAX injection-site, antigen-transfer, and epitope-spreading mechanisms.
  - Low-dose cyclophosphamide pharmacodynamics and nivolumab coupling.
  - Aggregate observables used to map model states to reported measurements.
- Treatment scenarios, dosing, and simulation protocol.
- Whole-model calibration corpus and model-observable mapping.
  - Human-PDAC inclusion rule and separation of clinical population targets
    from proxy-system evidence used only in submodel priors.
  - Thirty-seven targets and 93 statistics from 21 contributing cohorts in 17
    source studies, summarized across the four simulation scenarios.
  - Executable readout definitions with explicit units, denominators, scenario,
    and time point.
  - Statistic-preserving comparison of quantiles, means, SEs, SDs, and IQRs on
    logit, asinh, or log scales fixed by quantity support.
  - Joint cohort resampling and counted patient-sharing blocks to retain
    dependence without double-counting reported summaries.
- Evidence-specific submodel priors.
  - Retained target corpus, source provenance, executable data derivations, and
    typed forward models.
  - Bootstrap observation models and explicit translation uncertainty for
    species, indication, assay, and experimental-system mismatch.
  - Evidence-connected inference components, partial pooling, cascade cuts,
    NUTS/NPE diagnostics, and posterior predictive checks.
  - Empirical log-marginals, the block-diagonal epistemic copula, structural
    derived priors, and freshness hashes.
  - Explicit separation of uncertainty in the population center from
    between-patient widths and correlations.
- Population-prior construction as a primary methodological component, because
  the whole-model corpus is sparse relative to the parameter dimension.
  - The 219-parameter patient law, with lognormal and bounded logit-normal
    margins and a distinct epistemic prior on the population center.
  - Composition of 152 submodel-informed marginals with independent elicited
    fallbacks, the structural derived prior, and the asserted presentation-size
    marginal.
  - Role-based between-patient widths, their biological rationales, and the
    explicit statement that no current width is inferred by reinterpreting
    sampling error as patient heterogeneity.
  - Eight elicited biological axes, the positive-definite factor correlation,
    and independence as the default when no correlation was justified.
  - Global and relative-width hyperpriors, followed by sensitivity-based
    restriction to directions supported by the limited calibration corpus.
- Brief PDAC-specific application of Bayes-VPop: the four simulated scenarios,
  training and held-out designs, emulator adequacy, retained center/width
  dimensions, fitting settings, and production-fit quality checks.
- Explicitly refer the Bayes-VPop derivation, benchmark studies, general convergence
  assessment, and dimension-reduction validation to its separate methods paper.
- Posterior predictive checks and biological population summaries.
- Paired treatment contrasts.
- Independent Sivakumar publication-level assessment.
- Sensitivity analyses and reproducibility.

## Main figures

- **Figure 1:** PDAC model, treatment scenarios, and evidence-to-population
  workflow.
- **Figure 2:** Detailed compartment-resolved interaction map rendered from the
  canonical `qspio-pdac` D2 schematic.
- **Figure 3:** Structure of the whole-model evidence corpus.
- **Figure 4:** Posterior predictive checks for the retained evidence.
- **Figure 5:** Prior-to-posterior changes in the inferred population.
- **Figure 6:** Baseline biological heterogeneity across posterior populations.
- **Figure 7:** Paired GVAX and nivolumab response heterogeneity.
- **Figure 8:** Independent Sivakumar cohort assessment.

## Tables

- **Table 1:** Model scope, scenarios, and calibration evidence.
- **Table 2:** Primary biological population and treatment-response endpoints.
- **Supplementary Tables S1--S7:** full evidence corpus, submodel-prior
  inventory, posterior parameter learning, corpus composition, width-role
  inventory, independent-cohort statistics, and response-threshold sensitivity.
