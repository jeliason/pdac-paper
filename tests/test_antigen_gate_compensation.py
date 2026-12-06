"""Guard the structural diagnostic's isolation, clock interpolation and pairing."""
import os
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
import pytest
from paper.analysis.native.build_antigen_gate_runner import modified_rhs, HOOK
from paper.analysis.antigen_gate_compensation import contrasts, CASES, ENDPOINTS


def test_rhs_patch_changes_only_antigen_gate_not_killing_gate():
    gate='((1.0 - AUX_VAR_H_PD1_C1))'
    source=f'realtype killing = other * {gate};\nrealtype ReactionFlux54 = PARAM(P_k_CD8_basal_exh) * {gate} * cells;\n'
    patched=modified_rhs(source)
    assert f'realtype killing = other * {gate};' in patched
    assert patched.count('diagnostic_antigen_gate(t,')==1
    with pytest.raises(ValueError,match='exactly one'):
        modified_rhs(source+source)


def test_native_gate_replay_uses_absolute_solver_time_and_interpolation(tmp_path):
    source=tmp_path/'gate.cpp'
    source.write_text('#include "antigen_gate_reference.h"\n#include <iostream>\nint main() {std::cout << diagnostic_antigen_gate(86450.,.25);}\n')
    binary=tmp_path/'gate'
    subprocess.run(['clang++','-std=c++17','-I'+str(HOOK.parent),str(source),'-o',str(binary)],check=True,capture_output=True)
    environment=dict(os.environ);environment.pop('PDAC_ANTIGEN_GATE_REFERENCE',None)
    assert float(subprocess.check_output([str(binary)],env=environment))==pytest.approx(.25)
    reference=tmp_path/'reference.tsv';reference.write_text('86400 0.8\n86500 0.6\n')
    environment['PDAC_ANTIGEN_GATE_REFERENCE']=str(reference)
    assert float(subprocess.check_output([str(binary)],env=environment))==pytest.approx(.7)


def test_gate_effect_is_paired_within_patient_before_summarizing():
    rows=[]
    for case in CASES:
        for arm in ('gvax','nivo'):
            ratio={'pinned':.9,'rebuilt_original':.9,'reference_gate':.8}[case] if arm=='nivo' else 1
            row={'sample_index':7,'case':case,'arm':arm}
            for endpoint in (*ENDPOINTS,'combined_exhausted','exhausted_fraction'):
                row[f'{endpoint}__day21']=10*ratio
            rows.append(row)
    frame=pd.DataFrame(rows)
    result=contrasts(frame).set_index('case')
    assert result.loc['reference_gate','exhausted_fraction_nivo_log2_interaction']==pytest.approx(np.log2(.8/.9))
    with pytest.raises(ValueError,match='incomplete paired design'):
        contrasts(frame.iloc[:-1])
