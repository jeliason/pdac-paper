"""Check selective CAF-support replay, unit conversion, and paired contrasts."""
import os
import subprocess
import numpy as np
import pandas as pd
import pytest
from paper.analysis.native.build_caf_growth_runner import modified_rhs,SUPPORT,HOOK
from paper.analysis.experiments.stroma.caf_growth_diagnostic import corrected_capacity,paired_effects,ENV,CASES,MEASURES
from paper.analysis.experiments.treatment.treatment_followup import FLUXES


def test_rhs_patch_preserves_collagen_and_vascular_terms():
    line=f'realtype AUX_VAR_C_max = (PARAM(P_C_cap0) + SPVAR(SP_V_T_K_vasc) + {SUPPORT}) * collagen_gate;\n'
    export='realtype AUX_VAR_C_max = exported_state_rule;\n'
    patched=modified_rhs(export+line)
    assert patched.count('diagnostic_caf_growth_support(t,')==1
    assert export in patched
    assert 'PARAM(P_C_cap0) + SPVAR(SP_V_T_K_vasc)' in patched
    assert '* collagen_gate;' in patched
    assert SUPPORT+' / PARAM(P_cell)' in patched
    with pytest.raises(ValueError):modified_rhs(line+line)


def test_output_capacity_replaces_only_additive_caf_support_before_collagen_gate():
    # Baseline + vascular support vary freely. Replaying CAF support must not
    # pin total capacity or remove the evolving collagen growth multiplier.
    other=np.array([100.,200.]);natural=np.array([20.,30.]);gate=np.array([.5,.25])
    reference=np.array([[86400.,40.],[86500.,60.]])
    raw=(other+natural)*gate
    corrected=corrected_capacity(raw,gate,natural,[86400.,86450.],reference)
    assert corrected==pytest.approx([(100+40)*.5,(200+50)*.25])


def test_native_support_replay_uses_cell_counts_not_si_or_unit_interval(tmp_path):
    source=tmp_path/'support.cpp';binary=tmp_path/'support'
    source.write_text('#include "caf_growth_reference.h"\n#include <iostream>\nint main(){double cell=1.66053872801495e-24;double original_si=1e7*cell;std::cout<<cell*diagnostic_caf_growth_support(86450.,original_si/cell)/cell;}\n')
    subprocess.run(['clang++','-std=c++17','-I'+str(HOOK.parent),str(source),'-o',str(binary)],check=True,capture_output=True)
    env=dict(os.environ);env.pop(ENV,None)
    assert float(subprocess.check_output([str(binary)],env=env))==pytest.approx(1e7)
    reference=tmp_path/'ref.tsv';reference.write_text('86400 20000000\n86500 40000000\n');env[ENV]=str(reference)
    assert float(subprocess.check_output([str(binary)],env=env))==pytest.approx(3e7)


def test_replay_contrast_uses_correct_patient_denominator():
    rows=[]
    for case in CASES:
        row={k:1. for k in MEASURES}
        row.update(sample_index=1,day=90,arm='gvax',case=case,cancer_cells={'original':100.,'toward_iCAF':80.,'rebuilt_original':100.,'self_replay':100.,'shift_support_replay':90.}[case],baseline_cancer_cells=1000.)
        row.update({'cumulative_'+k:1. for k in FLUXES});rows.append(row)
    effects,controls=paired_effects(pd.DataFrame(rows));g=effects.set_index('case').loc['shift_support_replay']
    assert g.cancer_cells_change_pct==pytest.approx(-10.)
    assert g.cancer_change_vs_free_shift_pct==pytest.approx(12.5)
    assert g.cancer_effect_change_pp==pytest.approx(10.)
    assert controls.maximum_relative_error.max()==0
    with pytest.raises(ValueError,match='incomplete'):paired_effects(pd.DataFrame(rows[:-1]))
