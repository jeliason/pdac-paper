"""Ensure moving source packages does not redirect model inputs or results."""
from pathlib import Path
import importlib
import pytest

ROOT=Path(__file__).resolve().parents[2]
ANALYSIS=ROOT/'paper/analysis'


@pytest.mark.parametrize('module',[
    'experiments.treatment.treatment_followup',
    'experiments.stroma.caf_state_experiment',
    'experiments.stroma.caf_growth_diagnostic',
    'experiments.stroma.collagen_vaccine_interaction',
    'experiments.stroma.collagen_growth_diagnostic',
    'experiments.stroma.stromal_barrier_comparison',
    'experiments.stroma.stromal_entry_balance',
    'experiments.macrophages.macrophage_experiment',
    'experiments.nivolumab.pex_space_diagnostic',
    'experiments.nivolumab.progenitor_supply_experiment',
    'experiments.nivolumab.progenitor_source_experiment',
    'experiments.nivolumab.progenitor_pool_audit',
    'experiments.nivolumab.nivolumab_cell_balance',
])
def test_historical_output_location_is_independent_of_source_folder(module):
    assert importlib.import_module('paper.analysis.'+module).OUT==ANALYSIS


@pytest.mark.parametrize('name',[
    'build_antigen_gate_runner','build_caf_growth_runner',
    'build_collagen_growth_runner','build_pex_source_runner','build_pex_space_runner',
])
def test_native_hooks_resolve_to_the_new_cpp_folder(name):
    module=importlib.import_module('paper.analysis.native.'+name)
    assert module.ROOT==ROOT
    assert module.HOOK.parent==ANALYSIS/'native/cpp'
    assert module.HOOK.is_file()


def test_repository_root_and_scenarios_are_unchanged():
    from paper.analysis.native import run_pex_counterfactuals as shared
    from paper.analysis.experiments.treatment import treatment_followup as followup
    assert shared.ROOT==ROOT
    assert followup.ROOT==ROOT
    assert all(path.is_file() for horizons in followup.SCENARIOS.values() for path in horizons.values())
