"""Recover frozen plotting data for Figures 2/7 without refitting or ODE runs.

Checks the original artifact and analysis hashes, reuses the recorded draw
locations and seeds, and verifies coverage and external-assessment summaries
against the committed numerical record before writing an ignored plot cache.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from paper.figures import build_posterior_results as original


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output-dir', type=Path, required=True)
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    record_path = ROOT/'paper/numbers.json'
    record = json.loads(record_path.read_text())
    original.require_ready()
    sibling = original.default_bayes_vpop_paper()
    hashes = original.require_inputs(sibling)
    if hashes != record['source']['artifacts']:
        raise ValueError('Posterior artifacts differ from the recorded figure inputs')
    if original.sha256(sibling/'tools/pdac_numpy.py') != record['source']['pdac_numpy_sha256']:
        raise ValueError('Original posterior analysis implementation changed')
    source = sibling/'data/fig6_savikumar.csv'
    if original.sha256(source) != record['source']['external_sivakumar_digitization_sha256']:
        raise ValueError('External digitization changed')
    post = original.import_bayes_vpop_paper(sibling)
    draws, locations = original.posterior_draws(post, record['posterior_evaluation']['draws_per_chain'])
    if locations != record['posterior_evaluation']['posterior_draw_locations']:
        raise ValueError('Posterior draw selection changed')
    ppc = original.posterior_predictive(post, draws, 100)
    for scenario, counts in record['posterior_predictive_coverage_90pct'].items():
        selected = ppc if scenario=='overall' else [r for r in ppc if r['scenario']==scenario]
        if len(selected)!=counts['total'] or sum(r['covered'] for r in selected)!=counts['covered']:
            raise ValueError('Calibration coverage differs from the recorded result')
    rng = np.random.default_rng(record['posterior_evaluation']['seeds']['omitted_coordinate_recovery'])
    recovered = [post.recover(*draw, rng) for draw in draws]
    external = original.external_validation(post, recovered, source)
    old = record['external_sivakumar_assessment']
    labels = ['CD8_mean','CD8_SD','CD8_median','CD163_q25','CD163_median','CD163_q75']
    intervals = np.quantile(external['posterior_density'], original.POSTERIOR_INTERVAL, axis=0)
    for i, label in enumerate(labels):
        np.testing.assert_allclose(intervals[:, i],
            [old['density_metrics'][label][k] for k in ['posterior_q05','posterior_median','posterior_q95']],
            rtol=1e-5, atol=1e-8)
    np.testing.assert_allclose(np.quantile(external['posterior_correlation'], original.POSTERIOR_INTERVAL),
        [old['log_density_correlation'][k] for k in ['posterior_q05','posterior_median','posterior_q95']],
        rtol=1e-5, atol=1e-8)
    np.savez_compressed(args.output_dir/'external_plot_data.npz', **external)
    (args.output_dir/'ppc_rows.json').write_text(json.dumps(ppc, indent=2)+'\n')
    provenance = dict(numbers_sha256=original.sha256(record_path), artifact_hashes=hashes,
                      analysis_sha256=record['source']['pdac_numpy_sha256'],
                      source_helpers_sha256=original.sha256(Path(original.__file__)),
                      preparation_sha256=original.sha256(Path(__file__)), verified=True)
    (args.output_dir/'provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')
    print('Frozen coverage and external-assessment summaries reproduced.', flush=True)


if __name__=='__main__':
    main()
