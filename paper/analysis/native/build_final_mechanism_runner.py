"""Build the isolated, source-pinned runner for the final six experiments.

All hooks default to the original equations. Only explicitly configured RHS
terms change. State-based exports are corrected by final_experiments before
flux accounting. The production checkout and executable remain untouched.
"""
from pathlib import Path
from paper.analysis.native import build_antigen_gate_runner as native
from paper.analysis.native import build_caf_growth_runner as caf
from paper.analysis.native import build_collagen_growth_runner as collagen
from paper.analysis.native import build_pex_space_runner as space
from paper.analysis.native import build_pex_source_runner as source

ROOT = Path(__file__).resolve().parents[3]
BUILD = ROOT/'tmp/final_mechanism_runner'
GATE = '((1.0 - AUX_VAR_H_PD1_C1))'


def kill_transform(text):
    lines = text.splitlines(keepends=True)
    hits = [i for i, line in enumerate(lines) if 'realtype AUX_VAR_k_C_Tcell_eff =' in line and 'SPVAR(' in line]
    if len(hits) != 1 or lines[hits[0]].count(GATE) != 1:
        raise ValueError('expected one RHS PD-1 killing gate')
    lines[hits[0]] = lines[hits[0]].replace(GATE, 'diagnostic_pd1_kill_gate(t, '+GATE+')')
    text = ''.join(lines)
    # A gate-free native export avoids division by a nearly zero PD-1 gate.
    start = text.index('    if (name == "k_C_Tcell_eff") {')
    end = text.index('\n    }', start)+6
    block = text[start:end]
    if block.count(GATE) != 1:
        raise ValueError('unexpected killing export')
    extra = block.replace('name == "k_C_Tcell_eff"', 'name == "diagnostic_kill_base"').replace(GATE, '1.0')
    text = text[:end]+'\n'+extra+text[end:]
    marker = '        "k_C_Tcell_eff",'
    if text.count(marker) != 1:
        raise ValueError('unexpected assignment-rule list')
    return text.replace(marker, marker+'\n        "diagnostic_kill_base",')


def modified_rhs(text):
    for transform in (caf.modified_rhs, collagen.modified_rhs, space.modified_rhs):
        text = transform(text)
    # The source transform also installs a step cap. Keep exactly one cap.
    cap = '\n    flag = CVodeSetMaxStep(_cvode_mem, 3600.0);\n    check_flag(&flag, "diagnostic CVodeSetMaxStep", 1);'
    text = text.replace(cap, '')
    text = source.modified_rhs(text)
    text = kill_transform(text)
    text = text.replace('CVodeSetMaxStep(_cvode_mem, 3600.0)',
                        'CVodeSetMaxStep(_cvode_mem, diagnostic_max_step_seconds())')
    for name in ('caf_growth_reference.h', 'collagen_growth_reference.h', 'pex_space_reference.h', 'pex_source.h'):
        text = text.replace('#include "'+name+'"\n', '')
    return '#include "final_mechanism_hooks.h"\n'+text


def build():
    BUILD.mkdir(parents=True, exist_ok=True)
    chunks = []
    for module in (caf, collagen, space, source):
        chunks.extend(['// Builder SHA256: '+native.sha256(Path(module.__file__)), module.HOOK.read_text()])
    pd1 = collagen.HOOK.read_text().replace('diagnostic_collagen_growth_gate', 'diagnostic_pd1_kill_gate').replace('PDAC_COLLAGEN_GROWTH_GATE_REFERENCE', 'PDAC_PD1_KILL_REFERENCE').replace('collagen_growth-gate', 'PD1-killing-gate')
    chunks.append(pd1)
    chunks.append('''
inline double diagnostic_max_step_seconds() {
    const char* value=std::getenv("PDAC_DIAGNOSTIC_MAX_STEP_SECONDS");
    if (!value || !*value) return 3600.0;
    char* end=nullptr; double step=std::strtod(value,&end);
    if (end==value || *end || !std::isfinite(step) || step<900 || step>3600)
        throw std::runtime_error("invalid diagnostic maximum step");
    return step;
}
''')
    hook = BUILD/'final_mechanism_hooks.h'
    hook.write_text('\n'.join(chunks))
    return native.build(build_dir=BUILD, hook=hook, transform=modified_rhs,
        binary_name='qsp_sim_final_mechanisms', intervention='Isolated final mechanism hooks, default original RHS, dense finite differences, 3600-second maximum step with 1800/900-second convergence settings')


if __name__ == '__main__':
    print(build())
