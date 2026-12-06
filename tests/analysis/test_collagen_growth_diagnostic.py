"""Verify selective growth restraint replay and solver-clock interpolation."""
import os
import subprocess
import numpy as np
import pytest
from paper.analysis.native.build_collagen_growth_runner import modified_rhs,GATE,HOOK
from paper.analysis.experiments.stroma.collagen_growth_diagnostic import corrected_capacity,ENV


def test_patch_only_changes_rhs_collagen_capacity_multiplier():
    source=f'realtype AUX_VAR_C_max = exported * {GATE};\nrealtype AUX_VAR_C_max = SPVAR(SP_V_T_K_vasc) * {GATE};\nrealtype immune = {GATE};\n'
    patched=modified_rhs(source)
    assert patched.count('diagnostic_collagen_growth_gate(t,')==1
    assert f'realtype AUX_VAR_C_max = exported * {GATE};' in patched
    assert f'realtype immune = {GATE};' in patched
    with pytest.raises(ValueError):modified_rhs(source+source)


def test_capacity_correction_preserves_other_growth_factors():
    native=np.array([.4,.2]);other=np.array([100.,200.])
    reference=np.array([[86400.,.8],[86500.,.6]])
    assert corrected_capacity(other*native,native,[86400.,86450.],reference)==pytest.approx([80.,140.])


def test_cpp_replay_matches_analysis_interpolation_and_boundary_clamping(tmp_path):
    source=tmp_path/'gate.cpp'
    source.write_text('#include "collagen_growth_reference.h"\n#include <iostream>\nint main(){for(double t:{86300.,86400.,86450.,86500.,86600.})std::cout<<diagnostic_collagen_growth_gate(t,.25)<<" ";}\n')
    binary=tmp_path/'gate'
    subprocess.run(['clang++','-std=c++17','-I'+str(HOOK.parent),str(source),'-o',str(binary)],check=True,capture_output=True)
    env=dict(os.environ);env.pop(ENV,None)
    assert np.fromstring(subprocess.check_output([str(binary)],env=env).decode(),sep=' ')==pytest.approx([.25]*5)
    reference=tmp_path/'reference.tsv';reference.write_text('86400 .8\n86500 .6\n');env[ENV]=str(reference)
    actual=np.fromstring(subprocess.check_output([str(binary)],env=env).decode(),sep=' ')
    assert actual==pytest.approx(np.interp([86300.,86400.,86450.,86500.,86600.],[86400.,86500.],[.8,.6]))
