# Posterior refit release checklist

The September 14, 2026 update selects
`eligibility_weighted_de_4k100k_from_saved`: four 64-walker ensembles, 4,000 new
warm-up iterations and 100,000 retained iterations per walker, initialized from
the corresponding preliminary runs with fresh seeds. Parameter diagnostics use
all retained iterations; output diagnostics use 800 reconstructed draws per
ensemble. Residual parameter mixing remains an explicit limitation.

## Release the corrected fit

- [x] Complete the corrected Bayes-VPop fit and retain all independent chains.
- [x] Review the fit diagnostics in Bayes-VPop, including convergence, acceptance,
      mixing, and agreement among independent chains.
- [x] Copy the full chains, fit summary, and every reconstruction dependency
      named by `paper/figures/build_posterior_results.py` into this workspace.
- [x] Update the fit tag and artifact names in the analysis code if they changed.
- [x] Set `paper/posterior_status.json` to `ready` and record the corrected fit
      tag, source revision, and artifact hashes.

## Regenerate posterior-dependent manuscript outputs

- [x] Run `make paper-results` to replace the posterior predictive check,
      parameter-learning, baseline-heterogeneity, external-assessment,
      table, and `paper/numbers.json` outputs.
- [x] Review every posterior-derived number in the abstract, Results, Discussion,
      Methods diagnostics, figure captions, and Supplementary Information.
- [x] Confirm that all output manifests identify the corrected posterior and
      source revisions. The exact campaign manifest documents the
      working-tree state present during pool creation and separately hashes
      the reconstruction code and fit artifacts.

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

- [x] Run the posterior-release and exact-treatment analysis tests.
- [x] Compile `paper/main.tex` and `paper/supplement.tex` from clean auxiliary
      files and inspect unresolved-reference, bibliography, and layout warnings.
- [x] Review both rendered PDFs and generated figures, tables, numerical records,
      manuscript text, and provenance files.

The completed fit predates the repository rename; archived provenance retains
its original repository names and revisions.
