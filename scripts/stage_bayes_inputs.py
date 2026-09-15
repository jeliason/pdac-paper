"""Stage shared, hash-verified Bayes release inputs for application-paper analysis."""
import argparse
import errno
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def stage(bayes, destination=ROOT):
    bayes, destination = Path(bayes), Path(destination)
    selected = json.loads((bayes / 'config/pdac_bundle.json').read_text())['files']
    expected = json.loads((destination / 'paper/numbers.json').read_text())['source']['artifacts']
    pending = []
    for name, digest in expected.items():
        if Path(name).name != name:
            raise ValueError(f'Expected artifact basename: {name}')
        relative = ('data/' if name == 'calibration_targets.csv' else 'artifacts/') + name
        if relative not in selected:
            continue  # Application-specific files arrive in its supplementary bundle.
        if selected[relative]['sha256'] != digest:
            raise ValueError(f'Application and methods releases disagree: {name}')
        source, target = bayes / relative, destination / 'artifacts' / name
        if sha256(source) != digest:
            raise ValueError(f'Changed shared input: {source}')
        if target.exists() or target.is_symlink():
            if not target.is_file() or sha256(target) != digest:
                raise ValueError(f'Conflicting application input: {target}')
        else:
            pending.append((source, target, digest))
    for source, target, digest in pending:
        target.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.link(source.resolve(), target)
        except OSError as error:
            if error.errno != errno.EXDEV:
                raise
            fd, temporary = tempfile.mkstemp(dir=target.parent, prefix='.input-')
            os.close(fd)
            try:
                shutil.copyfile(source, temporary)
                if sha256(temporary) != digest:
                    raise ValueError(f'Input changed while copying: {source}')
                os.link(temporary, target)
            finally:
                Path(temporary).unlink(missing_ok=True)
    return len(pending)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--bayes-vpop-paper-root', type=Path,
                    default=Path(os.environ.get('BAYES_VPOP_PAPER_ROOT', ROOT.parent / 'bayes-vpop-paper')))
    ap.add_argument('--root', type=Path, default=ROOT)
    args = ap.parse_args()
    print(f'Staged {stage(args.bayes_vpop_paper_root, args.root)} shared inputs; matching files retained')


if __name__ == '__main__':
    main()
