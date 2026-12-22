"""Checks for intervention isolation, paired contrasts and final design coverage."""
import json
import numpy as np
import pandas as pd
import pytest
from paper.analysis.confirmation import final_experiments as final
from paper.analysis.native import build_final_mechanism_runner as native


def test_frozen_protocol_matches_executable_design():
    protocol=json.loads((final.shared.ROOT/'paper/analysis/confirmation/protocols/protocol_final_six_v1.json').read_text())
    for q in range(1,7):
        settings=protocol['questions'][str(q)]
        expected={(c,a,d) for c in settings['cases'] for a in settings['arms'] for d in protocol['days']}
        assert set(final.branches(q))==expected
        assert len(final.branches(q))==len(expected)


def test_rhs_changes_only_killing_pd1_and_adds_gate_free_export():
    text=(final.shared.MODEL/'cpp/qsp/ode/ODE_system.cpp').read_text()
    changed=native.modified_rhs(text)
    assert changed.count('diagnostic_pd1_kill_gate(t,')==1
    assert changed.count('diagnostic_pex_space(t,')==4
    assert changed.count('CVodeSetMaxStep(_cvode_mem,')==1
    assert changed.count('if (name == "diagnostic_kill_base")')==1
    for n in (54,56,57,58):
        line=next(l for l in changed.splitlines() if f'realtype ReactionFlux{n} =' in l)
        assert 'diagnostic_pd1_kill_gate' not in line


def test_killing_correction_handles_zero_natural_gate():
    names=['k_C_Tcell_eff','diagnostic_kill_base','R_Tcell','V_T.C1']
    raw=np.array([[0.,2.,3.,10.],[0.,4.,5.,20.]])
    actual=final.correct_exports(raw,names,{},np.array([0.,1.]),'kill_replay',np.array([[0.,.25],[1.,.5]]))
    np.testing.assert_allclose(actual[:,0],[.5,2.])
    np.testing.assert_allclose(actual[:,2],[8.,45.])
    np.testing.assert_array_equal(raw[:,0],0.)


def test_caf_and_collagen_replays_change_only_intended_parameters():
    p={k:1. for k in ('k_iCAF_to_myCAF','k_myCAF_to_iCAF','k_iCAF_death','k_myCAF_death','k_apCAF_death','k_col_myCAF_sec','rho_pex_max')}
    for case,keys in [('caf_replay',{'k_iCAF_to_myCAF','k_myCAF_to_iCAF'}),('collagen_replay',{'k_col_myCAF_sec'}),('capacity_25x',{'rho_pex_max'})]:
        result=final.parameters(p,case)
        assert {k for k in p if p[k]!=result[k]}==keys


def test_partial_pairs_do_not_invent_missing_comparisons():
    rows=[]
    for case,cancer in [('original',100.),('combined_tenth',80.)]:
        rows.append(dict(population_id=0,sample_index=1,day=90,patient_order=0,assignment_multiplicity=1,case=case,arm='gvax',
            **{k:cancer if k=='cancer_cells' else 1. for k in final.MEASURES}))
    effects,controls=final.compare(pd.DataFrame(rows))
    assert effects.comparison.tolist()==['combined_tenth:gvax_vs_original:gvax']
    assert controls.empty


def test_patient_preparation_uses_exact_days_and_keeps_frozen_order(tmp_path,monkeypatch):
    from paper.analysis.confirmation import prepare_final_patients as prep
    inputs=tmp_path/'inputs';inputs.mkdir()
    theta=inputs/'theta.csv';pd.DataFrame({'sample_index':range(60),'x':np.ones(60)}).to_csv(theta,index=False)
    patients=[dict(sample_index=i,assignment_multiplicity=1) for i in range(60)]
    plan=dict(theta_sha256=final.shared.sha256(theta),target_patients=60,required_hashes={},
              populations=[dict(population_id=0,posterior_draw_location={'chain':0},patients=patients,topup_candidates=[])])
    (inputs/'patient_plan.json').write_text(json.dumps(plan))
    def preflight(selection,allow_rebuilt):
        assert selection['protocol']['days']==[21,90]
        assert allow_rebuilt
    monkeypatch.setattr(prep.common,'preflight',preflight)
    monkeypatch.setattr(prep,'prepare_one',lambda patient,params,folder:dict(patient,snapshot='/fixed/state.qsth'))
    output=tmp_path/'prepared';prep.prepare(inputs,output,0,4)
    selected=json.loads((output/'selection.json').read_text())
    assert [p['sample_index'] for p in selected['patients']]==list(range(60))
    assert [p['patient_order'] for p in selected['patients']]==list(range(60))
