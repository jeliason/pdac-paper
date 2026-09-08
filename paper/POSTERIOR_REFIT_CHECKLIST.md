# Posterior refit release checklist

The posterior used for the current manuscript figures and numerical summaries
was superseded on 2026-09-07 after a sampler bug was identified. The corrected
four-ensemble fit and exact treatment campaign completed this release checklist
on 2026-09-07. The accepted fit tag is
`eligibility_weighted_delta_corrected_de_4k20k_slim`.

## Release the corrected fit

- [x] Complete the corrected `vpop2` fit and retain all independent chains.
- [x] Review the fit diagnostics in `vpop2`, including convergence, acceptance,
      mixing, and agreement among independent chains.
- [x] Copy the slim chains, fit summary, and every reconstruction dependency
      named by `paper/figures/build_posterior_results.py` into this workspace.
- [x] Update the fit tag and artifact names in the analysis code if they changed.
- [x] Set `paper/posterior_status.json` to `ready` and record the corrected fit
      tag, source revision, and artifact hashes.

## Regenerate posterior-dependent manuscript outputs

- [x] Run `make paper-results` to replace the posterior predictive check,
      parameter-learning, baseline-heterogeneity, external-assessment, treatment,
      table, and `paper/numbers.json` outputs.
- [x] Review every posterior-derived number in the abstract, Results, Discussion,
      Methods diagnostics, figure captions, and Supplementary Information.
- [x] Confirm that all output manifests identify the corrected posterior and
      source revisions. The exact campaign manifest documents the unrelated
      dirty `vpop2/manuscript/main.tex` path present during pool creation and
      separately hashes the reconstruction code.

## Run the exact treatment analysis

- [x] Run `make exact-treatment-pool` for 100 posterior populations and 500
      eligibility-weighted patients per population.
- [x] Submit a small smoke campaign with `reduce/submit.py`; confirm that
      `submit_cpp_fused_jobs` shares initialization and branches into untreated,
      GVAX, and GVAX-plus-nivolumab trajectories.
- [x] Reduce the smoke campaign with the matching `--expected` count and verify
      simulator status, endpoint completeness, and sample-index uniqueness.
- [x] Submit the full fused campaign on Rockfish and retain the job metadata.
- [x] Reduce diagnosis and day-21 endpoints with
      `reduce.reduce_exact_treatment`, then copy the compact results and summary
      manifest back into this repository.
- [x] Recompute the treatment figure and tables from exact trajectories, including
      both GVAX-versus-untreated and nivolumab-increment contrasts.
- [x] Compare nested subsets of 125, 250, and 500 patients per posterior
      population; retain 500 only if the reported conclusions are stable.

## Final reproducibility checks

- [x] Run the full test suite.
- [x] Compile `paper/main.tex` and `paper/supplement.tex` from clean auxiliary
      files and inspect unresolved-reference, bibliography, and layout warnings.
- [x] Review both rendered PDFs, then commit and push the corrected generated
      figures, tables, numerical record, manuscript text, and provenance files.
