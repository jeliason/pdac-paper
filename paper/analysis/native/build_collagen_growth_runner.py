"""Isolated RHS-only replay of the collagen multiplier in cancer capacity.

Exported C_max remains the state-based native rule. The analysis replaces its
collagen factor with the same reference interpolation before deriving budgets.
"""
from pathlib import Path
from paper.analysis.native.build_antigen_gate_runner import build as build_native
ROOT=Path(__file__).resolve().parents[3]
BUILD=ROOT/'tmp/collagen_growth_runner'
HOOK=ROOT/'paper/analysis/native/cpp/collagen_growth_reference.h'
GATE='((1.0 - AUX_VAR_phi_collagen / (AUX_VAR_phi_collagen + PARAM(P_phi_col_50_Kmax))))'

def modified_rhs(source):
    lines=source.splitlines(keepends=True)
    matches=[i for i,line in enumerate(lines) if 'realtype AUX_VAR_C_max =' in line and 'SPVAR(' in line]
    if len(matches)!=1:raise ValueError('expected one RHS cancer-capacity rule')
    i=matches[0]
    if lines[i].count(GATE)!=1:raise ValueError('unexpected collagen growth multiplier')
    lines[i]=lines[i].replace(GATE,'diagnostic_collagen_growth_gate(t, '+GATE+')')
    return '#include "collagen_growth_reference.h"\n'+''.join(lines)

def build():
    return build_native(build_dir=BUILD,hook=HOOK,transform=modified_rhs,
                        binary_name='qsp_sim_collagen_growth_reference',
                        intervention='Replay only collagen-dependent multiplier of C_max from matched original drug arm')
