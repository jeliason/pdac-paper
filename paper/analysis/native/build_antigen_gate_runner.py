"""Build an isolated replay-gate diagnostic executable from the local simulator.

Only ReactionFlux54's (1-H_PD1_C1) gate is replaced. Dense finite-difference
Jacobians are explicitly selected, so a stale generated analytical Jacobian
cannot be applied to the altered RHS. Production sources/binary are read-only.
The local simulator build supplies pinned link inputs, headers, and libraries.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from paper.analysis.native.run_pex_counterfactuals import MODEL, sha256
BUILD=ROOT/'tmp/antigen_gate_runner'
HOOK=ROOT/'paper/analysis/native/cpp/antigen_gate_reference.h'


def modified_rhs(source):
    lines=source.splitlines(keepends=True)
    matches=[i for i,line in enumerate(lines) if 'realtype ReactionFlux54 =' in line]
    if len(matches)!=1:
        raise ValueError('expected exactly one chronic-antigen flux')
    i=matches[0]
    gate='((1.0 - AUX_VAR_H_PD1_C1))'
    if lines[i].count(gate)!=1 or 'P_k_CD8_basal_exh' not in lines[i]:
        raise ValueError('unexpected chronic-antigen flux expression')
    lines[i]=lines[i].replace(gate,'diagnostic_antigen_gate(t, (1.0 - AUX_VAR_H_PD1_C1))')
    return '#include "antigen_gate_reference.h"\n'+''.join(lines)


def relink_command(links, objects, binary):
    """Replace executable objects in place, before their static libraries."""
    command=[];inserted=False;i=0
    while i<len(links):
        token=links[i]
        if token.endswith('.o'):
            if not inserted:command.extend(map(str,objects));inserted=True
            i+=1;continue
        if token=='-o':
            command.extend(['-o',str(binary)]);i+=2;continue
        command.append(token);i+=1
    if not inserted:raise ValueError('native link command has no executable objects')
    return command


def is_library(token):
    return not token.startswith('-') and (token.endswith(('.a','.dylib','.so')) or '.so.' in Path(token).name)


def build(*, build_dir=BUILD, hook=HOOK, transform=modified_rhs, intervention=None, binary_name="qsp_sim_antigen_reference"):
    BUILD, HOOK = build_dir, hook
    source_dir=MODEL/'cpp/qsp/ode'
    native_build=MODEL/'cpp/sim/build'
    flags_path=native_build/'CMakeFiles/qsp_sim.dir/flags.make'
    link_path=native_build/'CMakeFiles/qsp_sim.dir/link.txt'
    flags_text=flags_path.read_text()
    get=lambda name: shlex.split(re.search(r'^'+name+r' = (.*)$',flags_text,re.M).group(1))
    links=shlex.split(link_path.read_text())
    # Recompile all executable translation units against the copied model
    # header so its explicit finite-difference Jacobian hooks are consistent.
    sources=[Path(MODEL/'cpp/sim/set_healthy_populations.cpp'),
             Path(MODEL/'cpp/sim/evolve_to_diagnosis.cpp'),source_dir/'QSPParam.cpp']
    driver_objects=[token for token in links if token.endswith('qsp_sim_main.cpp.o')]
    if len(driver_objects)!=1:
        raise ValueError('cannot locate simulator driver object')
    # CMake embeds the absolute source path after qsp_sim.dir/ in the object.
    marker='CMakeFiles/qsp_sim.dir/'
    driver_source=Path('/'+driver_objects[0].split(marker,1)[1].removesuffix('.o'))
    if not driver_source.is_file():
        raise ValueError(f'cannot locate driver source: {driver_source}')
    sources.append(driver_source)
    tracked_inputs=[Path(__file__),Path(transform.__code__.co_filename),HOOK,flags_path,link_path,*sources,*source_dir.glob('*.h'),source_dir/'ODE_system.cpp']
    libraries=[(native_build/token).resolve() if not Path(token).is_absolute() else Path(token)
               for token in links if is_library(token)]
    tracked_inputs+=libraries
    manifest={'inputs':{str(path):sha256(path) for path in tracked_inputs},
              'original_binary_sha256':sha256(native_build/'qsp_sim'),
              'intervention':intervention or 'Replay paired GVAX control (1-H_PD1_C1) only in ReactionFlux54',
              'jacobian':'dense finite difference, explicitly disable analytical hooks'}
    manifest_path=BUILD/'build_manifest.json'
    binary=BUILD/binary_name
    if binary.exists() and manifest_path.exists():
        old=json.loads(manifest_path.read_text())
        if old.get('inputs')==manifest['inputs'] and old.get('binary_sha256')==sha256(binary):
            return binary
    BUILD.mkdir(parents=True,exist_ok=True)
    for path in source_dir.glob('*.h'):
        text=path.read_text()
        if path.name=='ODE_system.h':
            for old,new in [('return _jac_nnz;','return 0;'),('return &ODE_system::jac;','return nullptr;')]:
                if text.count(old)!=1:raise ValueError('unexpected Jacobian hook')
                text=text.replace(old,new)
        (BUILD/path.name).write_text(text)
    (BUILD/HOOK.name).write_text(HOOK.read_text())
    rhs=BUILD/'ODE_system.cpp'
    rhs.write_text(transform((source_dir/'ODE_system.cpp').read_text()))
    sources.append(rhs)
    objects=[]
    for i,source in enumerate(sources):
        obj=BUILD/f'unit{i}.o'
        command=[links[0],*get('CXX_DEFINES'),'-I'+str(BUILD),*get('CXX_INCLUDES'),*get('CXX_FLAGS'),'-c',str(source),'-o',str(obj)]
        subprocess.run(command,check=True,cwd=native_build,capture_output=True,text=True)
        objects.append(str(obj))
    new_links=relink_command(links,objects,binary)
    subprocess.run(new_links,check=True,cwd=native_build,capture_output=True,text=True)
    manifest.update(binary_sha256=sha256(binary),modified_rhs_sha256=sha256(rhs),
                    modified_header_sha256=sha256(BUILD/'ODE_system.h'))
    manifest_path.write_text(json.dumps(manifest,indent=2)+'\n')
    return binary


if __name__=='__main__':
    print(build())
