"""Isolate progenitor-space feedback in all four functional-to-P routes."""
from pathlib import Path
from paper.analysis.native.build_antigen_gate_runner import build as build_native
ROOT=Path(__file__).resolve().parents[3]
BUILD=ROOT/'tmp/pex_space_runner'
HOOK=ROOT/'paper/analysis/native/cpp/pex_space_reference.h'
GATE='((1.0 - SPVAR(SP_V_T_CD8_pex) / (PARAM(P_rho_pex_max) * AUX_VAR_V_T + PARAM(P_cell))))'
FLUXES=(54,56,57,58)

def modified_rhs(source):
    lines=source.splitlines(keepends=True)
    for flux in FLUXES:
        matches=[i for i,line in enumerate(lines) if f'realtype ReactionFlux{flux} =' in line]
        if len(matches)!=1:raise ValueError('expected one declaration per progenitor-entry route')
        i=matches[0]
        if lines[i].count(GATE)!=1:raise ValueError('unexpected progenitor-space expression')
        lines[i]=lines[i].replace(GATE,'diagnostic_pex_space(t, '+GATE+')')
    result=''.join(lines)
    marker='check_flag(&flag, "CVodeRootInit", 1);'
    if result.count(marker)!=1:raise ValueError('expected one CVODE initialization hook')
    result=result.replace(marker,marker+'\n    flag = CVodeSetMaxStep(_cvode_mem, 3600.0);\n    check_flag(&flag, "diagnostic CVodeSetMaxStep", 1);')
    return '#include "pex_space_reference.h"\n'+result

def build():
    return build_native(build_dir=BUILD,hook=HOOK,transform=modified_rhs,binary_name='qsp_sim_pex_space_reference',
      intervention='Replay GVAX-only progenitor available-space factor in ReactionFlux54/56/57/58 of both arms; all other flux factors evolve freely; solver maximum step 3600 SI seconds')
