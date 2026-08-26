# pdac-paper — the campaign, the corpus and the priors.
# `make help` for the menu.
#
# Five of these targets compare a paper-side artifact against a model-side one,
# so they need the qspio-pdac checkout. MODEL_ROOT names it in one place; the
# Python side reads the same variable through scripts/model_root.py, so the
# Makefile and a bare `python scripts/...` agree about which checkout they mean.
#
# The local model checkout is qspio-pdac. Rockfish may override MODEL_ROOT when
# its checkout lives under a historical directory name.

SHELL      := /bin/bash
MODEL_ROOT ?= ../qspio-pdac
export MODEL_ROOT

# The interpreter. The default is the model checkout's venv, which is where it
# sits on a laptop; Rockfish keeps one venv for every project, so override:
#   make PY=~/qsp-projects/.venv/hpc-qsp-312/bin/python <target>
# ?= rather than :=, so PY=... in the environment works as well as on the
# command line. Found by running Phase 3 on the cluster, where := did not.
PY         ?= $(MODEL_ROOT)/.venv/bin/python
PYTEST     ?= $(PY) -m pytest

OBSERVABLES := campaign/generated/observables.py
LIVE_ARMS   := baseline_no_treatment clinical_progression gvax_neoadjuvant \
               gvax_nivo_neoadjuvant
LIVE_TARGETS := $(shell find $(addprefix corpus/,$(LIVE_ARMS)) -name '*.yaml' 2>/dev/null)

.PHONY: help check-model-root check-priors-sync check-submodel-sync \
        refresh-observables check-observables-sync check-cpp-sync \
        test test-fast test-slow numbers figures paper clean-paper

help:
	@echo "pdac-paper — corpus, priors and the campaign."
	@echo
	@echo "  make test                     -- the suite"
	@echo "  make check-priors-sync        -- parameters_PDAC.m vs pdac_priors.csv"
	@echo "  make check-submodel-sync      -- submodel target YAMLs vs the model"
	@echo "  make check-cpp-sync           -- live priors vs param_all.xml"
	@echo "  make refresh-observables      -- re-emit $(OBSERVABLES) from the SBML"
	@echo "  make check-observables-sync   -- is $(OBSERVABLES) stale?"
	@echo
	@echo "  make numbers                  -- paper/numbers.{json,tex} from a campaign"
	@echo "  make figures                  -- paper/figures/out/*.pdf"
	@echo "  make paper                    -- both"
	@echo "     ARTIFACTS=$(ARTIFACTS)"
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

check-submodel-sync: check-model-root
	@$(PY) scripts/check_submodel_sync.py

check-cpp-sync: check-model-root
	$(PYTEST) tests/test_cpp_xml_sync.py -q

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

# ---------------------------------------------------------------------- paper
#
# Nothing in the manuscript is typed by hand: figures are scripts over an
# artifact directory and every quoted scalar comes from numbers.json. Re-pointing
# the paper at a new campaign is this one variable. See paper/README.md.
#
# The default is the read-only mirror and NOT campaign.yaml's out:. The prior is
# not bit-reproducible across machines, so the laptop must never read a directory
# a local campaign run could also write.
ARTIFACTS  ?= $(if $(PAPER_ARTIFACTS),$(PAPER_ARTIFACTS),artifacts/rockfish-mirror-2026-08)
# The figures want matplotlib, which the root requirements deliberately exclude.
PAPER_PY   ?= $(PY)
FIGURES    := $(wildcard paper/figures/fig_*.py)

numbers:
	@$(PAPER_PY) paper/make_numbers.py --artifacts $(ARTIFACTS)

figures:
	@for f in $(FIGURES); do \
	    echo ">> $$f"; \
	    $(PAPER_PY) $$f --artifacts $(ARTIFACTS) || exit 1; \
	done

paper: numbers figures

clean-paper:
	rm -rf paper/figures/out

test:
	$(PYTEST) tests/ -q

test-fast:
	$(PYTEST) tests/ -m "not slow" -q

test-slow:
	$(PYTEST) tests/ -m slow -q
