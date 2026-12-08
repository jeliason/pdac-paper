# pdac-paper — the campaign, the corpus and the priors.
# `make help` for the menu.
#
# The synchronization targets compare a paper-side artifact against a model-side one,
# so they need the qspio-pdac checkout. MODEL_ROOT names it in one place; the
# Python side reads the same variable through scripts/model_root.py, so the
# Makefile and a bare `python scripts/...` agree about which checkout they mean.
#
# The local model checkout is qspio-pdac. Rockfish may override MODEL_ROOT when
# its checkout lives under a historical directory name.

SHELL      := /bin/bash
MODEL_ROOT ?= ../qspio-pdac
export MODEL_ROOT

# The interpreter. The paper/campaign repository owns its local environment;
# Rockfish keeps one shared venv for the QSP projects, so override there:
#   make PY=~/qsp-projects/.venv/hpc-qsp-312/bin/python <target>
# ?= rather than :=, so PY=... in the environment works as well as on the
# command line. Found by running Phase 3 on the cluster, where := did not.
PY         ?= .venv/bin/python
PYTEST     ?= $(PY) -m pytest
RECORDED_SOURCE_ROOT ?=
RECORDED_SOURCE_ARG = $(if $(RECORDED_SOURCE_ROOT),--recorded-source-root "$(RECORDED_SOURCE_ROOT)",)
FINAL_REVIEW_DIR ?= work/final-six-250-review-v1
FIGURE_FONT ?= Optima
SOURCE_DATE_EPOCH ?= 0
export SOURCE_DATE_EPOCH

OBSERVABLES := campaign/generated/observables.py
LIVE_ARMS   := baseline_no_treatment clinical_progression gvax_neoadjuvant \
               gvax_nivo_neoadjuvant
LIVE_TARGETS := $(shell find $(addprefix corpus/,$(LIVE_ARMS)) -name '*.yaml' 2>/dev/null)

.PHONY: help check-model-root check-priors-sync check-posterior-ready \
        paper-evidence paper-results paper-exact-treatment paper-baseline-response \
        paper-biomarker-trajectories paper-baseline-mechanism paper-gvax-proliferation paper-nivolumab-diagnostics paper-antigen-gate-compensation paper-exhaustion-turnover paper-treatment-followup paper-collagen-vaccine paper-stromal-barriers paper-collagen-growth-diagnostic paper-caf-state paper-caf-growth-diagnostic paper-macrophage paper-pex-space paper-nivolumab-cell-balance paper-progenitor-supply paper-progenitor-sources paper-model-schematic \
        paper-macros check-paper-sync paper-pdfs paper-chase-responses paper-reproduce \
        exact-treatment-pool \
        refresh-observables check-observables-sync check-cpp-sync \
        test test-fast test-slow

help:
	@echo "pdac-paper — corpus, priors and the campaign."
	@echo
	@echo "  make test                     -- the suite"
	@echo "  make check-priors-sync        -- parameters_PDAC.m vs pdac_priors.csv"
	@echo "  make check-cpp-sync           -- live priors vs param_all.xml"
	@echo "  make paper-evidence           -- regenerate Figure 3 and evidence tables"
	@echo "  make paper-results            -- regenerate posterior result figures/numbers"
	@echo "  make paper-exact-treatment    -- analyze reduced exact paired treatment runs"
	@echo "  make paper-baseline-response  -- analyze baseline correlates of treatment remodeling"
	@echo "  make paper-biomarker-trajectories -- rerun and plot longitudinal biomarker subset"
	@echo "  make paper-gvax-proliferation -- test vaccine-specific tumor CD8 proliferation"
	@echo "  make paper-macros             -- validate records and emit LaTeX result macros"
	@echo "  make check-paper-sync         -- fail if the committed result macros are stale"
	@echo "  make paper-pdfs               -- refresh macros and compile main + supplement"
	@echo "  make paper-chase-responses    -- compile point-by-point Chase response draft"
	@echo "  make paper-reproduce          -- fit artifacts -> all figures/numbers/PDFs"
	@echo "  make exact-treatment-pool     -- emit deduplicated posterior patients for exact QSP runs"
	@echo "  make refresh-observables      -- re-emit $(OBSERVABLES) from the SBML"
	@echo "  make check-observables-sync   -- is $(OBSERVABLES) stale?"
	@echo
	@echo "  MODEL_ROOT=$(MODEL_ROOT)"
	@echo "  The campaign itself needs none of the above: python -m campaign.run <rung>"

# Every target below reads the model checkout. Checking once, by name, beats five
# tools each reporting a different missing file.
check-model-root:
	@test -f $(MODEL_ROOT)/model_structure.json || { \
	  echo "MODEL_ROOT=$(MODEL_ROOT) is not a qspio-pdac checkout."; \
	  echo "  git clone git@github.com:popellab/qspio-pdac.git $(MODEL_ROOT)"; \
	  echo "  or: make MODEL_ROOT=/path/to/qspio-pdac <target>"; exit 1; }
	@command -v $(PY) >/dev/null 2>&1 || test -x $(PY) || { \
	  echo "PY=$(PY) is not executable."; \
	  echo "  make PY=/path/to/python <target>"; exit 1; }

check-priors-sync: check-model-root
	@$(PY) scripts/check_priors_sync.py
	@echo
	@echo ">> test_prior_consistency (median==exp(mu), CSV/.m default + unit match)..."
	@$(PYTEST) tests/scenarios/test_prior_consistency.py -q

check-cpp-sync: check-model-root
	$(PYTEST) tests/test_cpp_xml_sync.py -q

paper-evidence: check-model-root
	$(PY) paper/figures/build_evidence_corpus.py

check-posterior-ready:
	$(PY) scripts/check_posterior_status.py

paper-results: check-posterior-ready
	$(PY) paper/figures/build_posterior_results.py

paper-exact-treatment: check-posterior-ready
	$(PY) paper/figures/build_exact_treatment_results.py

paper-baseline-response: check-posterior-ready
	$(PY) paper/analysis/baseline_response_analysis.py

paper-biomarker-trajectories: check-model-root check-posterior-ready
	$(PY) paper/figures/longitudinal_biomarker/build_trajectories.py
	$(PY) paper/figures/longitudinal_biomarker/build_main_figure.py
	$(PY) paper/figures/longitudinal_biomarker/build_cy_sensitivity.py

paper-baseline-mechanism: check-model-root check-posterior-ready
	$(PY) paper/analysis/baseline_pex_mechanism.py
	$(PY) -m paper.analysis.native.run_pex_counterfactuals --n 60 --workers 4
	$(PY) paper/analysis/summarize_pex_counterfactuals.py

paper-gvax-proliferation: check-model-root check-posterior-ready
	$(PY) paper/analysis/gvax_proliferation_sensitivity.py --n 60 --workers 4

paper-nivolumab-diagnostics: check-model-root check-posterior-ready
	$(PY) paper/analysis/nivolumab_exhaustion_diagnostics.py --workers 4

paper-antigen-gate-compensation: check-model-root check-posterior-ready
	$(PY) paper/analysis/antigen_gate_compensation.py --n 60 --workers 4

paper-exhaustion-turnover: check-model-root check-posterior-ready
	$(PY) paper/analysis/exhaustion_turnover_diagnostics.py --n 60 --workers 4

paper-treatment-followup: check-model-root check-posterior-ready
	$(PY) -m paper.analysis.experiments.treatment.treatment_followup --n 60 --workers 4

paper-collagen-vaccine: check-model-root check-posterior-ready paper-treatment-followup
	$(PY) -m paper.analysis.experiments.stroma.collagen_vaccine_interaction --n 60 --workers 4

paper-stromal-barriers: check-model-root check-posterior-ready paper-collagen-vaccine
	$(PY) -m paper.analysis.experiments.stroma.stromal_barrier_comparison --n 60 --workers 4
	$(PY) -m paper.analysis.experiments.stroma.stromal_entry_balance

paper-collagen-growth-diagnostic: check-model-root check-posterior-ready paper-collagen-vaccine
	$(PY) -m paper.analysis.experiments.stroma.collagen_growth_diagnostic --n 60 --workers 4

paper-caf-state: check-model-root check-posterior-ready paper-collagen-vaccine
	$(PY) -m paper.analysis.experiments.stroma.caf_state_experiment --n 60 --workers 4

paper-caf-growth-diagnostic: check-model-root check-posterior-ready paper-caf-state
	$(PY) -m paper.analysis.experiments.stroma.caf_growth_diagnostic --n 60 --workers 4

paper-macrophage: check-model-root check-posterior-ready paper-collagen-vaccine
	$(PY) -m paper.analysis.experiments.macrophages.macrophage_experiment --n 60 --workers 4

paper-pex-space: check-model-root check-posterior-ready paper-treatment-followup
	$(PY) -m paper.analysis.experiments.nivolumab.pex_space_diagnostic --n 60 --workers 4

paper-nivolumab-cell-balance: check-model-root check-posterior-ready paper-pex-space
	$(PY) -m paper.analysis.experiments.nivolumab.nivolumab_cell_balance

paper-progenitor-supply: check-model-root check-posterior-ready paper-pex-space
	$(PY) -m paper.analysis.experiments.nivolumab.progenitor_supply_experiment --n 60 --workers 4
	$(PY) -m paper.analysis.experiments.nivolumab.progenitor_pool_audit

paper-progenitor-sources: check-model-root check-posterior-ready paper-progenitor-supply
	$(PY) -m paper.analysis.experiments.nivolumab.progenitor_source_experiment --n 60 --workers 4

paper-model-schematic: check-model-root
	$(MAKE) -C $(MODEL_ROOT) schematic
	cp $(MODEL_ROOT)/figures/qsp_schematic.pdf paper/figures/qsp_schematic.pdf

paper-macros: check-model-root check-posterior-ready
	$(PY) paper/figures/build_result_macros.py $(RECORDED_SOURCE_ARG)
	$(PY) paper/figures/build_final_biology_macros.py --review-dir "$(FINAL_REVIEW_DIR)"

check-paper-sync: check-model-root check-posterior-ready
	$(PY) paper/figures/build_result_macros.py $(RECORDED_SOURCE_ARG) --check
	$(PY) paper/figures/build_final_biology_macros.py --review-dir "$(FINAL_REVIEW_DIR)" --check

paper-intervention-figure:
	mkdir -p paper/figures/out/intervention_matrix tmp/matplotlib tmp/xdg-cache
	MPLCONFIGDIR="$(CURDIR)/tmp/matplotlib" XDG_CACHE_HOME="$(CURDIR)/tmp/xdg-cache" $(PY) paper/figures/build_intervention_matrix.py \
		--summary "$(FINAL_REVIEW_DIR)/posterior_summary.csv" \
		--interactions "$(FINAL_REVIEW_DIR)/vaccine_interactions/posterior_vaccine_interactions.csv" \
		--font-family "$(FIGURE_FONT)" --output-dir paper/figures/out/intervention_matrix
	cp paper/figures/out/intervention_matrix/intervention_matrix.pdf paper/figures/intervention_matrix.pdf

.PHONY: paper-intervention-figure

paper-treatment-overview:
	mkdir -p paper/figures/out/treatment_overview tmp/matplotlib tmp/xdg-cache
	MPLCONFIGDIR="$(CURDIR)/tmp/matplotlib" XDG_CACHE_HOME="$(CURDIR)/tmp/xdg-cache" $(PY) paper/figures/build_treatment_overview.py \
		--immune-record paper/exact_treatment_numbers.json \
		--summary "$(FINAL_REVIEW_DIR)/posterior_summary.csv" \
		--font-family "$(FIGURE_FONT)" --output-dir paper/figures/out/treatment_overview
	cp paper/figures/out/treatment_overview/treatment_overview.pdf paper/figures/treatment_overview.pdf

.PHONY: paper-treatment-overview

# Reconstruct plotting arrays only when their frozen source record changes.
FOUNDATION_PLOT_DATA ?= work/foundation-figure-review/source
$(FOUNDATION_PLOT_DATA)/provenance.json: paper/numbers.json paper/figures/prepare_foundation_plot_data.py paper/figures/build_posterior_results.py
	mkdir -p tmp/matplotlib tmp/xdg-cache
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$(CURDIR)/tmp/matplotlib" XDG_CACHE_HOME="$(CURDIR)/tmp/xdg-cache" $(PY) paper/figures/prepare_foundation_plot_data.py --output-dir "$(FOUNDATION_PLOT_DATA)"

paper-foundation-figures: $(FOUNDATION_PLOT_DATA)/provenance.json
	mkdir -p paper/figures/out/foundation tmp/matplotlib tmp/xdg-cache
	MPLCONFIGDIR="$(CURDIR)/tmp/matplotlib" XDG_CACHE_HOME="$(CURDIR)/tmp/xdg-cache" $(PY) paper/figures/build_foundation_figures.py --data-dir "$(FOUNDATION_PLOT_DATA)" --output-dir paper/figures/out/foundation --font-family "$(FIGURE_FONT)"
	cp paper/figures/out/foundation/*.pdf paper/figures/
	cp paper/figures/out/foundation/calibration_misses.tex paper/tables/calibration_misses.tex

paper-workflow-figure: paper-macros
	mkdir -p paper/build/model_workflow tmp/luatex-cache
	cd paper && TEXMFVAR="$(CURDIR)/tmp/luatex-cache" TEXMFCACHE="$(CURDIR)/tmp/luatex-cache" lualatex -interaction=nonstopmode -halt-on-error -jobname=model_workflow -output-directory=build/model_workflow '\def\FigureFont{$(FIGURE_FONT)}\input{figures/model_workflow_standalone.tex}'
	cp paper/build/model_workflow/model_workflow.pdf paper/figures/model_workflow.pdf

.PHONY: paper-foundation-figures paper-workflow-figure

paper-pdfs: paper-macros paper-intervention-figure paper-treatment-overview paper-foundation-figures paper-workflow-figure
	mkdir -p paper/build/main paper/build/supplement
	cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error \
		-jobname=paper_supplement -outdir=build/supplement supplement.tex
	cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error \
		-jobname=paper_main -outdir=build/main main.tex
	cp paper/build/main/paper_main.pdf paper/main.pdf
	cp paper/build/supplement/paper_supplement.pdf paper/supplement.pdf

paper-chase-responses: paper-pdfs
	mkdir -p paper/build/chase_responses
	cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error \
		-jobname=paper_chase_responses -outdir=build/chase_responses chase_responses.tex
	cp paper/build/chase_responses/paper_chase_responses.pdf paper/chase_responses.pdf

# Deliberately sequential: each record is regenerated before the macro layer
# validates fit tags and hashes, and the PDFs are compiled only after that.
paper-reproduce: check-model-root check-posterior-ready
	$(MAKE) paper-model-schematic
	$(MAKE) paper-evidence
	$(MAKE) paper-results
	$(MAKE) paper-exact-treatment
	$(MAKE) paper-baseline-response
	$(MAKE) paper-biomarker-trajectories
	$(MAKE) paper-baseline-mechanism
	$(MAKE) paper-gvax-proliferation
	$(MAKE) paper-pdfs

exact-treatment-pool: check-posterior-ready
	$(PY) scripts/build_exact_treatment_pool.py

refresh-observables: $(OBSERVABLES)

# Depends on the targets as well as the SBML: the closure is over the symbols the
# live targets name, so a target that starts reading a new aggregate widens both
# it and the simulator's output contract.
$(OBSERVABLES): $(MODEL_ROOT)/PDAC_model.sbml $(LIVE_TARGETS)
	@echo ">> emit-observables: $(MODEL_ROOT)/PDAC_model.sbml -> $(OBSERVABLES) ..."
	$(PY) scripts/emit_observables.py --root $(CURDIR) --model-root $(MODEL_ROOT)
	@echo ">> REMINDER: commit $(OBSERVABLES) and observables_symbols.txt."
	@echo ">> If the state list changed, the emulator campaign is stale."

# $(OBSERVABLES) depends on the SBML and the targets, but not on the emitter,
# which lives in a sibling repo. So an emitter change leaves a stale artifact in
# place with nothing to notice: regenerate to a scratch file and diff.
check-observables-sync: check-model-root
	@tmp=$$(mktemp -d); \
	$(PY) scripts/emit_observables.py --root $(CURDIR) --model-root $(MODEL_ROOT) \
	      --out $$tmp/observables.py >/dev/null; \
	if diff -q $$tmp/observables.py $(OBSERVABLES) >/dev/null; then \
	    echo "OK  $(OBSERVABLES) matches the current emitter and model"; \
	    rm -rf $$tmp; \
	else \
	    echo "STALE  $(OBSERVABLES) differs from a fresh emit:"; \
	    diff $$tmp/observables.py $(OBSERVABLES) | head -20; \
	    rm -rf $$tmp; exit 1; \
	fi

test:
	$(PYTEST) tests/ -q

test-fast:
	$(PYTEST) tests/ -m "not slow" -q

test-slow:
	$(PYTEST) tests/ -m slow -q

# Selected-mechanism confirmation. Scientific choices live in the frozen JSON.
CONFIRMATION_SELECTION ?= paper/analysis/confirmation/selections/selection_posterior_v2.json
CONFIRMATION_OUTPUT ?= paper/analysis/confirmation/results_posterior_v2
CONFIRMATION_WORK ?= tmp/confirmation_posterior_v2
CONFIRMATION_WORKERS ?= 4
.PHONY: paper-confirmation paper-confirmation-preflight paper-confirmation-select
paper-confirmation-preflight: check-model-root check-posterior-ready
	$(PY) -m paper.analysis.confirmation.reproduce_mechanisms --selection "$(CONFIRMATION_SELECTION)" \
	  --output-dir "$(CONFIRMATION_OUTPUT)" --work-dir "$(CONFIRMATION_WORK)" --dry-run

paper-confirmation: check-model-root check-posterior-ready
	$(PY) -m paper.analysis.confirmation.reproduce_mechanisms --selection "$(CONFIRMATION_SELECTION)" \
	  --output-dir "$(CONFIRMATION_OUTPUT)" --work-dir "$(CONFIRMATION_WORK)" --workers $(CONFIRMATION_WORKERS)

paper-confirmation-select: check-model-root check-posterior-ready
	$(PY) -m paper.analysis.confirmation.select_confirmation
