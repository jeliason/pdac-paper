"""Compile the pinned PDAC C++ sources in a new build directory."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--model-root', type=Path, required=True)
    ap.add_argument('--codegen-root', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    subprocess.run(['cmake', '-S', str(args.model_root / 'cpp/sim'), '-B', str(args.output),
        '-DCMAKE_BUILD_TYPE=Release', '-DUSE_KLU=OFF',
        '-DQSP_SIM_CORE_PREFIX=' + str(args.codegen_root / 'cpp/cmake')], check=True)
    subprocess.run(['cmake', '--build', str(args.output), '--target', 'qsp_sim', '-j', '4'], check=True)
    record = {}
    for name in ('sundials', 'yaml-cpp'):
        source = args.output / f'_deps/{name}-src'
        if source.exists():
            record[name] = subprocess.check_output(['git', '-C', str(source), 'rev-parse', 'HEAD'], text=True).strip()
    for name in ('CMakeCache.txt', 'qsp_sim'):
        record[name] = hashlib.sha256((args.output / name).read_bytes()).hexdigest()
    record['cmake'] = subprocess.check_output(['cmake', '--version'], text=True)
    record['compiler'] = subprocess.check_output(['c++', '--version'], text=True)
    (args.output / 'build.json').write_text(json.dumps(record, indent=2) + '\n')


if __name__ == '__main__':
    main()
