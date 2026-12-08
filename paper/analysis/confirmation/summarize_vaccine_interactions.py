"""Summarize intervention-by-added-GVAX effects from completed paired runs.

No simulations are run. Within each question's frozen passing patient cohort,
compare the added-GVAX effect (Cy+GVAX versus Cy) with and without each mechanism
intervention. Subtract within patients before taking population medians.
Negative percentage-point changes indicate a more negative added-GVAX effect
on the named outcome, not necessarily an additive interaction in cell counts.
The separate cancer-cell difference-in-differences retains that additive scale.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

CASES = {
    2: ('production_50pct', 'collagen_replay'),
    3: ('production_50pct', 'cxcl12_tenth', 'combined_tenth'),
    4: ('toward_iCAF', 'toward_myCAF', 'CAF_death_4x', 'caf_replay'),
    5: ('recruitment_tenth', 'M1_transition_4x'),
}
MEASURES = (
    'cancer_cells_change_pct', 'tumor_volume_ml_change_pct',
    'functional_cd8_change_pct', 'cd8_treg_change_pct',
    'macrophage_m1_change_pct', 'macrophage_m2_change_pct',
    'cancer_cells_difference',
)
KEYS = ['population_id', 'sample_index', 'day']
BASELINE = 'original:gvax_vs_original:cy_only'


def paired_interactions(frame: pd.DataFrame, cases) -> pd.DataFrame:
    """Return paired changes in vaccination effects, retaining undefined values."""
    baseline = frame[frame.comparison == BASELINE].set_index(KEYS).sort_index()
    if baseline.empty or not baseline.index.is_unique:
        raise ValueError('missing or duplicated original vaccination comparisons')
    rows = []
    for case in cases:
        comparison = f'{case}:gvax_vs_{case}:cy_only'
        changed = frame[frame.comparison == comparison].set_index(KEYS).sort_index()
        if not changed.index.is_unique or not changed.index.equals(baseline.index):
            raise ValueError(f'vaccination comparisons use different patients: {case}')
        for measure in MEASURES:
            original = baseline[measure].to_numpy(dtype=float)
            intervention = changed[measure].to_numpy(dtype=float)
            if np.isinf(original).any() or np.isinf(intervention).any():
                raise ValueError('infinite paired effect')
            paired = baseline.index.to_frame(index=False)
            paired['case'] = case
            paired['measure'] = measure
            paired['original_vaccine_effect'] = original
            paired['intervention_vaccine_effect'] = intervention
            paired['change_in_vaccine_effect'] = intervention - original
            rows.append(paired)
    return pd.concat(rows, ignore_index=True)


def summarize_population(paired: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for keys, group in paired.groupby(['population_id', 'day', 'case', 'measure']):
        valid = group.dropna(subset=['original_vaccine_effect', 'intervention_vaccine_effect'])
        rows.append(dict(zip(('population_id', 'day', 'case', 'measure'), keys)) | {
            'n_patients': len(group), 'n_defined': len(valid),
            'original_vaccine_median': valid.original_vaccine_effect.median(),
            'intervention_vaccine_median': valid.intervention_vaccine_effect.median(),
            'median_paired_change': valid.change_in_vaccine_effect.median(),
            'patient_q10_paired_change': valid.change_in_vaccine_effect.quantile(.1),
            'patient_q90_paired_change': valid.change_in_vaccine_effect.quantile(.9),
            'fraction_patients_more_negative': (valid.change_in_vaccine_effect < 0).mean(),
        })
    return pd.DataFrame(rows)


def summarize_posterior(populations: pd.DataFrame, expected_populations=100) -> pd.DataFrame:
    rows = []
    for keys, group in populations.groupby(['question', 'day', 'case', 'measure']):
        if len(group) != expected_populations or group.population_id.duplicated().any():
            raise ValueError('incomplete posterior population coverage')
        valid = group.dropna(subset=['median_paired_change'])
        rows.append(dict(zip(('question', 'day', 'case', 'measure'), keys)) | {
            'n_populations': len(valid), 'minimum_defined_patients': int(group.n_defined.min()),
            'median_original_vaccine_effect': valid.original_vaccine_median.median(),
            'median_intervention_vaccine_effect': valid.intervention_vaccine_median.median(),
            'median_paired_change': valid.median_paired_change.median(),
            'q05_paired_change': valid.median_paired_change.quantile(.05),
            'q95_paired_change': valid.median_paired_change.quantile(.95),
            'n_populations_more_negative': int((valid.median_paired_change < 0).sum()),
        })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-root', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--target-patients', type=int, choices=(125, 250), default=250)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    records, hashes = [], {}
    usecols = KEYS + ['comparison', 'patient_order'] + list(MEASURES)
    for question, cases in CASES.items():
        for population in range(100):
            path = args.run_root/'results'/f'q{question}'/str(population)/'paired_effects.csv'
            frame = pd.read_csv(path, usecols=usecols)
            frame = frame[frame.patient_order < args.target_patients]
            if set(frame.population_id) != {population}:
                raise ValueError('unexpected population identity')
            summary = summarize_population(paired_interactions(frame, cases))
            summary['question'] = question
            records.append(summary)
            hashes[str(path.relative_to(args.run_root))] = hashlib.sha256(path.read_bytes()).hexdigest()
        print(f'Question {question}: 100 populations summarized', flush=True)
    populations = pd.concat(records, ignore_index=True)
    posterior = summarize_posterior(populations)
    populations.to_csv(args.output_dir/'population_vaccine_interactions.csv', index=False)
    posterior.to_csv(args.output_dir/'posterior_vaccine_interactions.csv', index=False)
    metadata = dict(target_patients=args.target_patients, questions=list(CASES),
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    source_sha256=hashes,
                    primary='Day-90 cancer-cell added-GVAX effect change, paired within patients, percentage points.',
                    additional='Day 21 and other immune/volume outcomes are descriptive. Cancer-cell difference-in-differences is a separate additive scale.',
                    cohort='Existing frozen passing paired_effects.csv cohort, separately within each question; patients are not pooled across populations.')
    (args.output_dir/'vaccine_interaction_provenance.json').write_text(json.dumps(metadata, indent=2)+'\n')


if __name__ == '__main__':
    main()
