# Posterior refit release checklist

The posterior used for the current manuscript figures and numerical summaries
was superseded on 2026-09-07 after a sampler bug was identified. Do not interpret
or regenerate posterior-dependent results until a corrected fit has passed this
checklist. The evidence corpus, model equations, priors, and other
posterior-independent manuscript content remain usable.

## Release the corrected fit

- [ ] Complete the corrected `vpop2` fit and retain all independent chains.
- [ ] Review the fit diagnostics in `vpop2`, including convergence, acceptance,
      mixing, and agreement among independent chains.
- [ ] Copy the slim chains, fit summary, and every reconstruction dependency
      named by `paper/figures/build_posterior_results.py` into this workspace.
- [ ] Update the fit tag and artifact names in the analysis code if they changed.
- [ ] Set `paper/posterior_status.json` to `ready` and record the corrected fit
      tag, source revision, and artifact hashes.

## Regenerate posterior-dependent manuscript outputs

- [ ] Run `make paper-results` to replace the posterior predictive check,
      parameter-learning, baseline-heterogeneity, external-assessment, treatment,
      table, and `paper/numbers.json` outputs.
- [ ] Review every posterior-derived number in the abstract, Results, Discussion,
      Methods diagnostics, figure captions, and Supplementary Information.
- [ ] Confirm that all output manifests identify the corrected posterior and a
      clean source revision.

## Run the exact treatment analysis

- [ ] Run `make exact-treatment-pool` for 100 posterior populations and 500
      eligibility-weighted patients per population.
- [ ] Submit a small smoke campaign with `reduce/submit.py`; confirm that
      `submit_cpp_fused_jobs` shares initialization and branches into untreated,
      GVAX, and GVAX-plus-nivolumab trajectories.
- [ ] Reduce the smoke campaign with the matching `--expected` count and verify
      simulator status, endpoint completeness, and sample-index uniqueness.
- [ ] Submit the full fused campaign on Rockfish and retain the job metadata.
- [ ] Reduce diagnosis and day-21 endpoints with
      `reduce.reduce_exact_treatment`, then copy the compact results and summary
      manifest back into this repository.
- [ ] Recompute the treatment figure and tables from exact trajectories, including
      both GVAX-versus-untreated and nivolumab-increment contrasts.
- [ ] Compare nested subsets of 125, 250, and 500 patients per posterior
      population; retain 500 only if the reported conclusions are stable.

## Final reproducibility checks

- [ ] Run the full test suite.
- [ ] Compile `paper/main.tex` and `paper/supplement.tex` from clean auxiliary
      files and inspect unresolved-reference, bibliography, and layout warnings.
- [ ] Review both rendered PDFs, then commit and push the corrected generated
      figures, tables, numerical record, manuscript text, and provenance files.
