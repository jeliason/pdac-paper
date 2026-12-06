"""Check scope and population conservation of the progenitor-space replay."""
import os
import subprocess
import numpy as np
import pytest
from paper.analysis.native.build_pex_space_runner import modified_rhs,GATE,FLUXES,HOOK
from paper.analysis.experiments.nivolumab.pex_space_diagnostic import exhaustion_fluxes,ENV
from paper.analysis.experiments.treatment.treatment_followup import DEFAULTS


def test_patch_changes_all_four_entry_gates_and_no_exit_or_other_gate():
    source='check_flag(&flag, \"CVodeRootInit\", 1);\n'+''.join(f'realtype ReactionFlux{i} = other_{i} * {GATE};\n' for i in FLUXES)
    other=f'realtype unrelated = {GATE};\nrealtype ReactionFlux63 = reinvigoration;\n'
    patched=modified_rhs(source+other)
    assert patched.count('diagnostic_pex_space(t,')==4
    assert other in patched
    with pytest.raises(ValueError):modified_rhs(source.replace('ReactionFlux58','ReactionFlux99'))


def test_entry_gate_scales_all_routes_and_transfers_conserve_total_cd8():
    c={k:np.array([v]) for k,v in {'V_T.CD8':10.,'V_T.CD8_pex':2.,'V_T.CD8_exh':3.,'C_total':100.,'V_T':1.,'H_PD1_C1':.4,'Tregs_':1.,'H_IL10_Treg':.5,'H_stiff_Texh':.2,'phi_aPD1_C1':.9,'H_P1_spread':.2,'V_C.CD8':100.,'H_CXCL12_Texcl':.1,'H_vasc':.8}.items()}
    a=exhaustion_fluxes(c,DEFAULTS,np.array([.1]));b=exhaustion_fluxes(c,DEFAULTS,np.array([.2]))
    for k in ('antigen_inflow','treg_inflow','pd1_inflow','stiffness_inflow','pex_inflow'):assert b[k]==pytest.approx(2*a[k])
    assert a['reinvigoration']==pytest.approx(b['reinvigoration'])
    for v in (a,b):
        net=v['functional_net']+v['progenitor_net']+v['terminal_net']
        expected=v['effector_basal_growth']+v['effector_vaccine_growth']+v['effector_entry']-v['effector_death']-v['progenitor_death']-v['terminal_death']
        assert net==pytest.approx(expected)


def test_replay_clock_interpolation_uses_gvax_factor_directly(tmp_path):
    source=tmp_path/'gate.cpp';binary=tmp_path/'gate'
    source.write_text('#include "pex_space_reference.h"\n#include <iostream>\nint main(){std::cout<<diagnostic_pex_space(86450.,.2);}\n')
    subprocess.run(['clang++','-std=c++17','-I'+str(HOOK.parent),str(source),'-o',str(binary)],check=True,capture_output=True)
    env=dict(os.environ);env.pop(ENV,None)
    assert float(subprocess.check_output([str(binary)],env=env))==pytest.approx(.2)
    reference=tmp_path/'ref.tsv';reference.write_text('86400 .01\n86500 .03\n');env[ENV]=str(reference)
    assert float(subprocess.check_output([str(binary)],env=env))==pytest.approx(.02)


def test_controls_do_not_divide_by_nearly_zero_gvax_occupancy():
    import pandas as pd
    from paper.analysis.experiments.nivolumab.pex_space_diagnostic import paired_effects,CASES,ARMS,MEASURES
    rows=[]
    for case in CASES:
        for arm in ARMS:
            row={k:1. for k in MEASURES}
            row.update(sample_index=1,day=21,case=case,arm=arm)
            if arm=='gvax':
                row['antibody_occupancy']=1e-25 if case=='original' else 2e-25
                row['reinvigoration']=row['antibody_occupancy']
            for k in ('pex_inflow','reinvigoration','progenitor_differentiation'):
                row['integrated_'+k+'_day6_end']=1.
            rows.append(row)
    _,controls=paired_effects(pd.DataFrame(rows))
    assert controls.maximum_population_relative_error.max()==0
    assert controls.maximum_gate_absolute_error.max()<1e-20
    assert controls.maximum_flux_scaled_error.max()<1e-20
