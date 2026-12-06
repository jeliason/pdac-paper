"""Selection, pairing and resume checks for the confirmation workflow."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from paper.analysis.confirmation.select_confirmation import make_selection
from paper.analysis.confirmation import reproduce_mechanisms as r


def test_selection_ignores_response_and_input_order():
    frame = pd.DataFrame([dict(population_id=p, sample_index=p*10+i,
        baseline__progenitor_exhausted_fraction_of_cd8=p/100, response=i*p)
        for p in range(1, 7) for i in range(5)])
    protocol = dict(population_quantiles=[.1, .5, .9], patients_per_population=3, random_seed=37)
    chosen, _ = make_selection(frame, protocol)
    modified = frame.sample(frac=1, random_state=17).copy()
    modified['response'] = np.arange(len(frame))*-10000
    assert make_selection(modified, protocol)[0] == chosen
    assert len({p['population_id'] for p in chosen}) == 3
    assert all(len({s['sample_index'] for s in p['patients']}) == 3 for p in chosen)


def test_duplicate_assignments_do_not_bias_unique_patient_selection():
    frame = pd.DataFrame([dict(population_id=1, sample_index=i,
        baseline__progenitor_exhausted_fraction_of_cd8=.1) for i in range(5)])
    protocol = dict(population_quantiles=[.5], patients_per_population=5, random_seed=2)
    duplicates = pd.concat([frame, frame.iloc[[0, 0]]], ignore_index=True)
    patients = make_selection(duplicates, protocol)[0][0]['patients']
    assert len(patients) == 5
    assert patients[0]['assignment_multiplicity'] == 3


def test_cache_detects_changed_inputs_and_archive_corruption(tmp_path):
    prefix = tmp_path/'branch'
    for suffix in ('.bin.gz', '.species.txt', '.comps.txt', '.rules.txt'):
        prefix.with_suffix(suffix).write_bytes(b'original')
    record = dict(simulation_id='a', archive_hashes=r.archive_hashes(prefix))
    assert r.validate_cache(prefix, record, 'a')
    assert not r.validate_cache(prefix, record, 'changed')
    prefix.with_suffix('.bin.gz').write_bytes(b'changed')
    with pytest.raises(ValueError, match='corrupt cache'):
        r.validate_cache(prefix, record, 'a')


def test_aggregation_uses_paired_changes_and_keeps_populations_separate():
    frame = pd.DataFrame([dict(population_id=p, day=90, comparison='test',
        assignment_multiplicity=w, cancer_cells_change_pct=x)
        for p, w, x in [(1, 1, -50), (1, 3, 10), (2, 1, 40)]])
    summary = r.summarize_effects(frame).set_index('population_id')
    assert summary.loc[1, 'median'] == -20
    assert summary.loc[1, 'assignment_weighted_median'] == 10
    assert summary.loc[1, 'fraction_decreased'] == .5
    assert summary.loc[2, 'median'] == 40


def test_diagnostic_environment_is_isolated(monkeypatch):
    monkeypatch.setenv('PDAC_PEX_SPACE_REFERENCE', '/unrelated/file')
    monkeypatch.setenv('PDAC_PEX_SOURCE_MODE', 'renewal')
    assert not any(k.startswith('PDAC_') for k in r.clean_env())
    assert r.clean_env(Path('/expected'))['PDAC_PEX_SPACE_REFERENCE'] == '/expected'


def test_design_rejects_unknown_intervention():
    with pytest.raises(ValueError, match='unknown experiment'):
        r.design({'caf': ['unrecognized']}, [21])
    branches = r.design({'pex-space': ['space_replay']}, [21, 90])
    assert len(branches) == len(set(branches)) == 20


def test_posterior_draws_are_balanced_and_independent_of_baseline_values():
    locations = [dict(chain=p//4, walker=p, iteration=10) for p in range(8)]
    frame = pd.DataFrame([dict(population_id=p, sample_index=p*10+i,
        baseline__progenitor_exhausted_fraction_of_cd8=p/100) for p in range(8) for i in range(3)])
    protocol = dict(population_selection='posterior_random_by_fitting_run', draws_per_fitting_run=2,
        patients_per_population=2, random_seed=17)
    selected = make_selection(frame, protocol, locations)[0]
    changed = frame.copy()
    changed['baseline__progenitor_exhausted_fraction_of_cd8'] *= -100
    second = make_selection(changed, protocol, locations)[0]
    assert [p['population_id'] for p in selected] == [p['population_id'] for p in second]
    assert [p['patients'] for p in selected] == [p['patients'] for p in second]
    assert sum(p['population_id'] < 4 for p in selected) == 2
    assert sum(p['population_id'] >= 4 for p in selected) == 2


def test_numerical_controls_use_absolute_scale_for_subcell_burdens():
    baseline = {k: 10. for k in r.MEASURES}
    current = dict(baseline)
    baseline['cancer_cells'] = 1e-24
    current['cancer_cells'] = 1e-29
    assert r.endpoint_control_error(current, baseline) < 1e-20
    current['functional_cd8'] *= 1.01
    assert r.endpoint_control_error(current, baseline) == pytest.approx(.01)


def test_subcell_percentages_are_undefined_but_absolute_effects_retained():
    baseline = {k: 10. for k in r.MEASURES}
    baseline['cancer_cells'] = .01
    current = dict(baseline, cancer_cells=20.)
    contrast = r.contrast_values(current, baseline)
    assert contrast['cancer_cells_change_pct'] is None
    assert contrast['cancer_cells_difference'] == pytest.approx(19.99)
    assert contrast['crossed_above_one_cell']
    assert not contrast['both_cancer_below_one_cell']
    frame = pd.DataFrame([dict(population_id=1,day=90,comparison='test',assignment_multiplicity=1,**contrast)])
    summary = r.summarize_effects(frame).set_index('measure')
    assert summary.loc['cancer_cells_change_pct','n_unique'] == 1
    assert summary.loc['cancer_cells_change_pct','n_defined'] == 0
    assert summary.loc['cancer_cells_difference','n_defined'] == 1
    assert summary.loc['cancer_cells_difference','median'] == pytest.approx(19.99)


def test_report_excludes_all_contrasts_for_a_patient_failing_any_control():
    from paper.analysis.confirmation.summarize_mechanism_confirmation import validated_effects
    effects=pd.DataFrame([dict(population_id=1,sample_index=i,day=day) for i in (2,3) for day in (21,90)])
    controls=pd.DataFrame([dict(population_id=1,sample_index=2,maximum_relative_error=.0011),
                           dict(population_id=1,sample_index=3,maximum_relative_error=.0009)])
    validated,bad=validated_effects(effects,controls)
    assert bad=={(1,2)}
    assert set(validated.sample_index)=={3}
    assert set(validated.day)=={21,90}


def test_stromal_extension_preserves_frozen_population_and_patient_selection():
    from paper.analysis.confirmation.extend_confirmation_selection import extend_selection
    source=dict(protocol=dict(random_seed=17),populations=[dict(population_id=1,patients=[dict(sample_index=10)])])
    extended=extend_selection(source,dict(random_seed=17,experiments={'stromal':['cxcl12_tenth']}))
    assert extended['populations']==source['populations']
    with pytest.raises(ValueError,match='changes selection rule'):
        extend_selection(source,dict(random_seed=18))


def test_stromal_cases_change_only_intended_production_parameters():
    from paper.analysis.experiments.stroma.stromal_barrier_comparison import CX_PARAMETERS
    from paper.analysis.experiments.stroma.collagen_vaccine_interaction import PARAMETER
    params={PARAMETER:4.,**{k:5. for k in CX_PARAMETERS},'other':9.}
    single=r.altered(params,'cxcl12_tenth')
    combined=r.altered(params,'combined_tenth')
    assert single[PARAMETER]==4.
    assert combined[PARAMETER]==2.
    assert all(single[k]==combined[k]==.5 for k in CX_PARAMETERS)
    assert single['other']==combined['other']==9.


def test_combination_is_compared_with_each_component_within_patient():
    rows=[]
    for case,multiplier in [('original',1.),('production_50pct',.8),('cxcl12_tenth',.9),('combined_tenth',.7)]:
        for arm,arm_multiplier in [('cy_only',1.),('gvax',.5)]:
            rows.append(dict(population_id=1,sample_index=2,day=90,case=case,arm=arm,assignment_multiplicity=1,
                             **{key:100*multiplier*arm_multiplier for key in r.MEASURES}))
    effects,_=r.paired_results(pd.DataFrame(rows))
    matched=effects.set_index('comparison')
    assert matched.loc['combined_tenth:gvax_vs_production_50pct:gvax','cancer_cells_change_pct']==pytest.approx(-12.5)
    assert matched.loc['combined_tenth:gvax_vs_cxcl12_tenth:gvax','cancer_cells_change_pct']==pytest.approx(100*(.7/.9-1))
    assert matched.loc['combined_tenth:gvax_vs_combined_tenth:cy_only','cancer_cells_change_pct']==pytest.approx(-50)


def test_nivolumab_design_uses_only_requested_treatment_arms():
    branches=r.design({'treatment':['original']},[21,90],['gvax','nivo'])
    assert len(branches)==8
    assert {arm for _,arm,_ in branches}=={'gvax','nivo'}
    with pytest.raises(ValueError,match='omit an intervention control'):
        r.design({'caf':['toward_iCAF']},[21],['gvax','nivo'])


def test_nested_patient_expansion_keeps_original_prefix_and_ignores_outcomes():
    from paper.analysis.confirmation.expand_confirmation_patients import expand_patients
    source=dict(populations=[dict(population_id=1,patients=[dict(sample_index=2,assignment_multiplicity=1)])])
    frame=pd.DataFrame([dict(population_id=1,sample_index=i,response=i) for i in range(10)])
    expanded=expand_patients(source,frame,6,37)
    patients=expanded['populations'][0]['patients']
    assert patients[:1]==source['populations'][0]['patients']
    assert len({p['sample_index'] for p in patients})==6
    shuffled=frame.sample(frac=1,random_state=5).assign(response=-100)
    assert expand_patients(source,shuffled,6,37)==expanded
    assert source['populations'][0]['patients']==[dict(sample_index=2,assignment_multiplicity=1)]
