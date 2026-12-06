"""Guard independent P-source scope, unit conversion, and outcome comparisons."""
import os
import subprocess
import numpy as np
import pandas as pd
import pytest
from paper.analysis.native.build_pex_source_runner import modified_rhs,HOOK
from paper.analysis.experiments.nivolumab.progenitor_source_experiment import source_flux,lineage_budgets,compare,CASES,ARMS


def test_new_source_is_added_to_progenitors_only():
    e='    NV_DATA_S(ydot)[SP_V_T_CD8] = functional_fluxes;\n'
    p='    NV_DATA_S(ydot)[SP_V_T_CD8_pex] = inflow - exits;\n'
    x='    NV_DATA_S(ydot)[SP_V_T_CD8_exh] = terminal_fluxes;\n'
    source='check_flag(&flag, "CVodeRootInit", 1);\n'+e+p+x
    patched=modified_rhs(source)
    assert e in patched and x in patched
    assert patched.count('diagnostic_pex_source(')==1
    assert 'inflow - exits + (PARAM(P_cell) / PARAM(P_day))' in patched
    with pytest.raises(ValueError):modified_rhs(source+p)


def test_selfrenewal_requires_existing_progenitors_but_external_input_does_not():
    assert source_flux(np.array([0.]),100.,'renewal',2.)==pytest.approx([0.])
    assert source_flux(np.array([0.]),100.,'inflow',2.)==pytest.approx([200.])
    for mode in ('renewal','inflow'):
        assert source_flux(np.array([100.,110.]),100.,mode,2.)==pytest.approx([0.,0.])


def test_native_source_matches_python_in_cells_per_day(tmp_path):
    src=tmp_path/'source.cpp';binary=tmp_path/'source'
    src.write_text('#include "pex_source.h"\n#include <iostream>\nint main(){double cell=1.66053872801495e-24,day=86400.; double si=(cell/day)*diagnostic_pex_source(10.,100.);std::cout<<si*day/cell;}\n')
    subprocess.run(['clang++','-std=c++17','-I'+str(HOOK.parent),str(src),'-o',str(binary)],check=True,capture_output=True)
    env=dict(os.environ)
    for k in ('PDAC_PEX_SOURCE_MODE','PDAC_PEX_SOURCE_RATE_DAY'):env.pop(k,None)
    assert float(subprocess.check_output([str(binary)],env=env))==0
    for mode in ('renewal','inflow'):
        env.update(PDAC_PEX_SOURCE_MODE=mode,PDAC_PEX_SOURCE_RATE_DAY='2')
        assert float(subprocess.check_output([str(binary)],env=env))==pytest.approx(source_flux(np.array([10.]),100.,mode,2.)[0])


def test_population_budget_includes_independently_added_cells():
    v={k:np.zeros(2) for k in ('pex_inflow','progenitor_differentiation','progenitor_death','progenitor_reflux','reinvigoration','effector_clearance','terminal_death','effector_basal_growth','effector_vaccine_growth','effector_entry','effector_death','terminal_net','functional_net')}
    v.update(progenitor_cd8=np.array([5.,15.]),functional_cd8=np.ones(2),terminal_cd8=np.ones(2),new_progenitor_source=np.full(2,10.),progenitor_net=np.full(2,10.))
    assert max(lineage_budgets(np.array([0.,1.]),v).values())==0


def test_net_target_uses_original_treatment_not_worse_capacity_control():
    rows=[]
    endpoints=('functional_cd8','progenitor_cd8','terminal_cd8','combined_exhausted','cancer_cells','cd8_killing','cd8_kill_rate_per_cancer')
    for case,(capacity,mode,multiplier) in CASES.items():
        for arm in ARMS:
            cancer=(200. if arm=='gvax' else 150.) if capacity==25 else (100. if arm=='gvax' else 90.)
            if case=='cap25_inflow4':cancer=100. if arm=='gvax' else 85.
            r={k:1. for k in endpoints}
            r.update(sample_index=1,case=case,arm=arm,day=21,cancer_cells=cancer,progenitor_cd8__day6=1.,functional_cd8__day6=10.,total_cd8__day6=12.)
            rows.append(r)
    effects,nivo,controls=compare(pd.DataFrame(rows))
    e=effects[(effects.case=='cap25_inflow4')&(effects.arm=='nivo')].iloc[0]
    assert e.cancer_cells_change_vs_capacity_pct==pytest.approx(100*(85/150-1))
    assert e.cancer_cells_change_vs_original_pct==pytest.approx(100*(85/90-1))
    assert not e.at_least_20pct_less_cancer_vs_original
    assert nivo[nivo.case=='cap25_inflow4'].iloc[0].cancer_cells_nivo_change_pct==pytest.approx(-15.)
