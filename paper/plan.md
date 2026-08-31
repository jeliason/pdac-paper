# Paper plan and outline

Working title: **Inferring virtual patient populations from finite-cohort
summary statistics: validation and application to pancreatic cancer QSP**

This is a proposed argument, not a record of settled results. The final title,
journal, and emphasis should follow the completed vpop2 evaluation.

## Proposed paper story

- Published QSP calibration data usually consist of means, quantiles, and
  dispersion summaries from finite and heterogeneous cohorts, not patient-level
  observations.
- Treating each reported summary as its infinite-population counterpart ignores
  finite-cohort sampling variation and can distort uncertainty about a virtual
  population.
- vpop2 fits population centers and widths using a finite-cohort likelihood,
  while retaining a fixed, externally constructed between-parameter correlation
  structure.
- A tractable immune-tumor model tests whether the method recovers prespecified
  population functionals and whether it improves on the population-centered
  approximation as cohort size changes.
- The method is then applied to a mechanistic PDAC model using published baseline,
  untreated-growth, GVAX, and GVAX+nivolumab evidence.
- The PDAC result should emphasize posterior predictive calibration, how the data
  change population distributions, paired treatment-response heterogeneity, and
  prediction of one withheld publication.

## Claims the completed analyses could support

- The finite-cohort likelihood recovers population functionals with calibrated
  uncertainty in the small-model benchmark.
- It improves on, or clearly characterizes the limits of, the approximation that
  centers observed cohort summaries on population statistics.
- Emulator and reduced-coordinate approximations are accurate enough for the
  reported inferential and predictive quantities.
- A reproducible virtual population can reconcile the retained PDAC evidence and
  quantify uncertainty in prespecified biological outputs and paired treatment
  contrasts.
- A publication-level holdout provides an out-of-sample test in a scientifically
  relevant scenario.

## Claims we should not make

- The fixed between-parameter correlation matrix was learned from the aggregate
  PDAC data.
- All 219 biological parameters are independently identified.
- Posterior patients correspond to identifiable real patients or predict
  individual clinical outcomes.
- The model validates survival, resection, adjuvant therapy, or long-horizon
  clinical efficacy; those analyses are not currently in scope.
- Five LLM personas constitute five independent human experts. If the elicited
  prior is described, call it an LLM-assisted, auditable prior-construction
  procedure and test sensitivity to it.
- Agreement with fitted cohort summaries is external validation.

## Bullet outline of the manuscript

- **Abstract**
  - Problem: virtual populations must often be inferred from finite-cohort
    summary statistics.
  - Method: finite-cohort population likelihood with fixed correlation and
    emulator-assisted inference.
  - Validation: recovery and comparison against the population-centered
    approximation in a tractable model.
  - Application: PDAC corpus, posterior predictive performance, biological
    population outputs, and publication-level holdout.
  - Conclusion: what the method enables and the limits imposed by aggregate data.

- **Introduction**
  - Why patient heterogeneity matters in PDAC and immunotherapy QSP.
  - Why a single nominal patient or range-matched virtual population is
    insufficient.
  - The statistical difficulty of means, quantiles, SDs, SEs, and IQRs reported
    from different finite cohorts.
  - Limitations of treating cohort summaries as exact population quantities.
  - Contribution: validated finite-cohort inference plus a substantive PDAC
    application.

- **Results 1 — Overview of the inference framework**
  - Population parameterization: centers, widths, and fixed correlation.
  - Flow from published cohort summaries through QSP simulations, emulator,
    reduced coordinates, posterior populations, and predictions.
  - Diagnosis conditioning and what population is being inferred.
  - Prespecified validation and PDAC analyses.

- **Results 2 — Small-model recovery validates the finite-cohort likelihood**
  - Kirschner-Panetta benchmark and synthetic study design.
  - Recovery of four prespecified population functionals.
  - Bias, RMSE, 90% coverage, and interval width across cohort sizes.
  - Direct comparison with the population-centered approximation.
  - Reference and perturbed truths.

- **Results 3 — Computational approximations preserve the reported quantities**
  - Held-out emulator accuracy at patient and cohort-summary levels.
  - Full-coordinate versus 99% reduced-basis comparison.
  - Monte Carlo and frozen-random-number robustness.
  - Sampling diagnostics and computational cost.

- **Results 4 — The PDAC evidence base and prior define the inferential scope**
  - Active source corpus: 38 targets, 95 statistics, and 22 cohorts.
  - Exact retained vpop2 analysis table after resolving the current MDSC omission.
  - Evidence by scenario, biological system, statistic type, and cohort size.
  - PDAC model scope and diagnosis-conditioned target population.
  - Marginal prior construction, fixed correlation, and sensitivity limitations.

- **Results 5 — PDAC posterior predictive calibration**
  - Fit diagnostics and convergence.
  - Prior versus posterior predictive distributions.
  - Every fitted cohort summary with 90% posterior predictive interval and
    standardized residual.
  - Patterns of misfit by scenario and biological subsystem.
  - Explicit separation of fitted-data checks from external prediction.

- **Results 6 — What the PDAC evidence changes about the virtual population**
  - Prior-to-posterior shifts and contractions in retained center and width
    coordinates.
  - Mapping reduced directions back to interpretable parameters and mechanisms.
  - Six to eight prespecified biological population outputs.
  - Patient distributions within posterior populations; never pool patients
    across posterior population draws.
  - Posterior distributions of population quantiles and paired treatment
    contrasts.

- **Results 7 — Publication-level predictive test**
  - Prespecified withheld publication and why it is scientifically informative.
  - Refit without that publication.
  - Predicted cohort summaries versus held-out observations.
  - What passes, what fails, and how much generalization can honestly be claimed.

- **Discussion**
  - What finite-cohort treatment changes relative to conventional calibration.
  - Biological interpretation of the PDAC population and treatment heterogeneity.
  - What aggregate data can and cannot identify.
  - Fixed-correlation, model-discrepancy, cohort-selection, emulator, and
    diagnosis-conditioning limitations.
  - Implications for future patient-level data, experiments, and intervention
    modeling.

- **Methods**
  - PDAC QSP model, scenarios, and diagnosis definition.
  - Corpus inclusion, extraction, transformations, and cohort blocking.
  - Population prior and fixed correlation construction.
  - Finite-cohort synthetic likelihood and comparison method.
  - Emulator construction and validation.
  - Likelihood-informed dimension reduction.
  - Bayesian computation and diagnostics.
  - Posterior predictive and population-functional calculations.
  - Holdout and sensitivity analyses.
  - Reproducibility manifest and software environment.

- **Data and code availability**
  - `pdac-paper`: source-backed corpus and prior inputs.
  - `qspio-pdac`: mechanistic model and simulator.
  - `vpop`: population-prior construction components.
  - `vpop2`: active inference, validation, and reporting workflow.
  - Versioned release and persistent archive for exact paper artifacts.

- **Supplement**
  - Full corpus table and extraction provenance.
  - Full prior and fixed-correlation provenance, including LLM prompts and review.
  - Complete small-model design and all replicate-level results.
  - Emulator and dimension-reduction diagnostics.
  - Full posterior parameter tables and all cohort-level predictive checks.
  - Prior sensitivity and additional robustness results.
  - Analysis manifest, seeds, hashes, and environment lock.

## Proposed main figures

- **Figure 1:** QSP-to-virtual-population inference and evaluation workflow.
- **Figure 2:** Small-model recovery and finite-cohort comparison across cohort
  sizes.
- **Figure 3:** PDAC model scope and evidence map by scenario and biological
  subsystem.
- **Figure 4:** PDAC posterior predictive checks across every fitted cohort.
- **Figure 5:** Prior-to-posterior changes in population centers, widths, and
  prespecified biological outputs.
- **Figure 6:** Paired GVAX and GVAX+nivolumab population contrasts plus the
  publication-level holdout result.

## Proposed tables

- **Table 1:** PDAC corpus and model summary.
- **Table 2:** Prespecified biological outputs, estimands, scenarios, and why each
  matters.
- **Table 3:** Small-model recovery and method-comparison summary.
- **Supplement tables:** all corpus rows, parameter shifts, posterior predictive
  checks, diagnostics, and sensitivity results.

## Decisions needed before drafting results

- Is this one integrated methods-and-application paper, or is part of the method
  owned by a companion paper? Freeze the boundary before writing.
- Select the target journal and its figure, word-count, reporting, and supplement
  constraints.
- Choose the six to eight PDAC biological outputs and their estimands before
  inspecting final posterior results.
- Choose the publication-level holdout before running the primary fit.
- Decide whether the MDSC target belongs in the primary analysis; the source
  corpus currently has 95 statistics, while the staged vpop2 table deliberately
  omits its two rows and has 93.
