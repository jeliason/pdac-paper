"""Build Bayes paper inputs from canonical evidence and the mechanistic model.

The elicited marginal grids and extracted clinical observations are source data.
No prior, emulator, reduction, or posterior from an earlier Bayes run is read.
"""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--analysis-root', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--model-root', type=Path, required=True)
    args = ap.parse_args()
    sys.path[:0] = [str(ROOT)]
    from scripts.export_bayes_bundle import canonical_rows
    from campaign.config import load_config
    from campaign.stages.prior import build
    from campaign.prior import save_prior
    output = args.output.resolve()
    paths = [output / name for name in ('artifacts/prior.npz',
             'data/calibration_targets.csv', 'data/pdac/observables.py')]
    for path in paths:
        if path.exists():
            raise FileExistsError(path)
    prior, _ = build(load_config(ROOT / 'campaign/campaign.yaml'))
    rows = canonical_rows(args.analysis_root.resolve())
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
    save_prior(paths[0], prior)
    with paths[1].open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('scenario', 'cohort_id', 'n', 'target_id', 'observable',
                         'type', 'q', 'transform', 'value'))
        writer.writerows(rows)
    subprocess.run([sys.executable, str(ROOT / 'scripts/emit_observables.py'),
                    '--root', str(ROOT), '--model-root', str(args.model_root),
                    '--out', str(paths[2])], check=True)
    print(f'Built {len(prior.names)} prior parameters and {len(rows)} calibration rows')


if __name__ == '__main__':
    main()
