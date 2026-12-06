"""Add one P-only source in an isolated, one-hour-step diagnostic runner."""
from pathlib import Path
from paper.analysis.native.build_antigen_gate_runner import build as build_native
ROOT=Path(__file__).resolve().parents[3];BUILD=ROOT/'tmp/pex_source_runner';HOOK=ROOT/'paper/analysis/native/cpp/pex_source.h'
SOURCE='(PARAM(P_cell) / PARAM(P_day)) * diagnostic_pex_source(SPVAR(SP_V_T_CD8_pex) / PARAM(P_cell), (PARAM(P_rho_pex_max) * AUX_VAR_V_T + PARAM(P_cell)) / PARAM(P_cell))'

def modified_rhs(source):
    lines=source.splitlines(keepends=True)
    matches=[i for i,l in enumerate(lines) if l.strip().startswith('NV_DATA_S(ydot)[SP_V_T_CD8_pex] =')]
    if len(matches)!=1:raise ValueError('expected one progenitor equation')
    i=matches[0]
    if not lines[i].rstrip().endswith(';'):raise ValueError('unexpected progenitor equation')
    lines[i]=lines[i].rstrip().removesuffix(';')+' + '+SOURCE+';\n'
    result=''.join(lines);marker='check_flag(&flag, "CVodeRootInit", 1);'
    if result.count(marker)!=1:raise ValueError('expected one solver initialization')
    result=result.replace(marker,marker+'\n    flag = CVodeSetMaxStep(_cvode_mem, 3600.0);\n    check_flag(&flag, "diagnostic CVodeSetMaxStep", 1);')
    return '#include "pex_source.h"\n'+result

def build():
    return build_native(build_dir=BUILD,hook=HOOK,transform=modified_rhs,binary_name='qsp_sim_pex_source',
      intervention='Add independent density-limited P self-renewal or effective external P input only to P equation; source off controls; one-hour maximum step')
