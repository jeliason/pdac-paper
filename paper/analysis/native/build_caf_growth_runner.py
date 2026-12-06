"""Replay only CAF growth support in an isolated RHS with dense differences.

Reference/output support is in native SBML cell counts. PARAM(P_cell) converts
counts to the solver's SI amount, exactly as the generated capacity export does.
"""
from pathlib import Path
from paper.analysis.native.build_antigen_gate_runner import build as build_native
ROOT=Path(__file__).resolve().parents[3]
BUILD=ROOT/'tmp/caf_growth_runner'
HOOK=ROOT/'paper/analysis/native/cpp/caf_growth_reference.h'
SUPPORT='(PARAM(P_k_stroma_support) * (PARAM(P_k_stroma_myCAF) * SPVAR(SP_V_T_myCAF) + PARAM(P_k_stroma_iCAF) * SPVAR(SP_V_T_iCAF) + PARAM(P_k_stroma_apCAF) * SPVAR(SP_V_T_apCAF)))'

def modified_rhs(source):
    lines=source.splitlines(keepends=True)
    matches=[i for i,line in enumerate(lines) if 'realtype AUX_VAR_C_max =' in line and 'SPVAR(' in line]
    if len(matches)!=1:raise ValueError('expected one RHS cancer-capacity rule')
    i=matches[0]
    if lines[i].count(SUPPORT)!=1:raise ValueError('unexpected CAF support expression')
    lines[i]=lines[i].replace(SUPPORT,'(PARAM(P_cell) * diagnostic_caf_growth_support(t, '+SUPPORT+' / PARAM(P_cell)))')
    return '#include "caf_growth_reference.h"\n'+''.join(lines)

def build():
    return build_native(build_dir=BUILD,hook=HOOK,transform=modified_rhs,
                        binary_name='qsp_sim_caf_growth_reference',
                        intervention='Replay only additive CAF growth-support term of C_max, matched original drug arm; cell-count reference converted with PARAM(P_cell)')
