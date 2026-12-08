"""Demo a compact shared treatment figure for Results 2.4 and 2.5.

Reads existing day-21 immune summaries and audited final cancer-effect
summaries. It does not rerun simulations or overwrite the current Figure 5.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

BLUE, ORANGE, GRAY = '#1769C2', '#E67E22', '#6E7781'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def interval(values):
    values = np.asarray(values, dtype=float)
    if values.shape != (3,) or not np.isfinite(values).all() or np.any(np.diff(values)<0):
        raise ValueError('Invalid posterior interval')
    return values


def cancer(frame, question, day, comparison):
    selected = frame[(frame.question==question)&(frame.day==day)&(frame.comparison==comparison)]
    if len(selected)!=1 or int(selected.iloc[0].n_posterior_draws)!=100:
        raise ValueError('Expected one final 100-population cancer summary')
    row = selected.iloc[0]
    return -interval([row.q05_population_median, row.median_population_median,
                      row.q95_population_median])[::-1]


def dot(ax, values, y, color, marker='o'):
    lower, median, upper = interval(values)
    ax.errorbar(median, y, xerr=[[median-lower], [upper-median]],
                fmt=marker, markersize=4.4, color=color, elinewidth=1.3,
                capsize=0, zorder=3)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--immune-record', type=Path, default=Path('paper/exact_treatment_numbers.json'))
    p.add_argument('--summary', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--font-file', type=Path)
    p.add_argument('--font-family', default='Optima')
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    immune = json.loads(args.immune_record.read_text())
    if immune['n_posterior_populations']!=100:
        raise ValueError('Unexpected immune-summary population count')
    summary = pd.read_csv(args.summary)
    summary = summary[(summary.nested_patient_target==250)&(summary.measure=='cancer_cells_change_pct')]
    if args.font_file:
        font_manager.fontManager.addfont(args.font_file)
        family = font_manager.FontProperties(fname=args.font_file).get_name()
    else:
        family = args.font_family
    resolved_font = Path(font_manager.findfont(family, fallback_to_default=False))
    plt.rcParams.update({'font.family': family, 'font.size': 12,
                         'axes.titlesize': 11, 'axes.labelsize': 11,
                         'xtick.labelsize': 10.5, 'ytick.labelsize': 11,
                         'axes.linewidth': .7, 'pdf.fonttype': 42,
                         'svg.fonttype': 'none'})
    fig = plt.figure(figsize=(7.2, 6.6), facecolor='white')
    axes = [fig.add_axes([.34, bottom, .64, height])
            for bottom, height in [(.77, .18), (.44, .15), (.11, .15)]]
    titles = ['Immune composition at day 21', 'Cancer control at days 21 and 90',
              'Contribution of CD8 killing at day 90']
    for i, ax in enumerate(axes):
        ax.set_title(titles[i], loc='left', pad=8)
        ax.text(-.09, 1.07, 'ABC'[i], transform=ax.transAxes,
                fontsize=13, fontweight='bold')
        ax.spines[['top', 'right', 'left']].set_visible(False)
        ax.tick_params(axis='y', length=0)
        ax.tick_params(axis='x', width=.7)
        ax.set_axisbelow(True)
        ax.grid(axis='x', color='#E8EBEF', linewidth=.7)
    rows = []
    endpoints = [('cd8_fraction', 'CD8 T cells'), ('treg_fraction', 'Tregs'),
                 ('exhausted_cd8_fraction', 'Exhausted CD8')]
    arms = [('untreated', 'Untreated', GRAY, 'o', .18),
            ('gvax', 'Cy+GVAX', BLUE, 's', 0),
            ('nivo', '+ nivolumab', ORANGE, '^', -.18)]
    for j, (endpoint, label) in enumerate(endpoints):
        y = 2-j
        for arm, _, color, marker, offset in arms:
            record = immune['endpoint_patient_quantiles'][endpoint][arm]['median']
            values = 100*interval([record['posterior_q05'], record['posterior_median'], record['posterior_q95']])
            dot(axes[0], values, y+offset, color, marker)
            rows.append(dict(panel='A', outcome=endpoint, condition=arm, day=21,
                             lower=values[0], median=values[1], upper=values[2]))
    axes[0].set_yticks([2, 1, 0], [label for _, label in endpoints])
    axes[0].set_ylim(-.5, 2.5)
    axes[0].set_xlim(0, 13.5)
    axes[0].set_xticks([0, 5, 10])
    axes[0].set_xlabel('Fraction of cells in tumor tissue (%)', labelpad=5)
    axes[0].legend(handles=[Line2D([], [], marker=marker, color=color, label=label)
                            for _, label, color, marker, _ in arms],
                   ncol=3, frameon=False, loc='upper left', bbox_to_anchor=(0, -.43),
                   fontsize=10.5, handlelength=1.1, columnspacing=1, borderaxespad=0)
    comparisons = [('original:gvax_vs_original:cy_only', 'GVAX added to Cy', BLUE, 's', .13),
                   ('original:nivo_vs_original:gvax', 'Nivolumab added to Cy+GVAX', ORANGE, '^', -.13)]
    for day, y in [(21, 1), (90, 0)]:
        for comparison, _, color, marker, offset in comparisons:
            values = cancer(summary, 1, day, comparison)
            dot(axes[1], values, y+offset, color, marker)
            rows.append(dict(panel='B', outcome='cancer_cells_reduction_pct', condition=comparison,
                             day=day, lower=values[0], median=values[1], upper=values[2]))
    axes[1].set_yticks([1, 0], ['Day 21', 'Day 90'])
    axes[1].set_ylim(-.5, 1.5)
    axes[1].set_xlim(0, 34)
    axes[1].set_xticks([0, 10, 20, 30])
    axes[1].set_xlabel('Paired cancer-cell reduction (%)', labelpad=5)
    axes[1].legend(handles=[Line2D([], [], marker=marker, color=color, label=label)
                            for _, label, color, marker, _ in comparisons],
                   ncol=2, frameon=False, loc='upper left', bbox_to_anchor=(0, -.50),
                   fontsize=10.5, handlelength=1.1, columnspacing=1, borderaxespad=0)
    for case, label, y in [('original', 'Original model', 1),
                           ('kill_replay', 'PD-1 killing inhibition held', 0)]:
        comparison = f'{case}:nivo_vs_{case}:gvax'
        values = cancer(summary, 6, 90, comparison)
        dot(axes[2], values, y, '#222222')
        rows.append(dict(panel='C', outcome='cancer_cells_reduction_pct', condition=comparison,
                         day=90, lower=values[0], median=values[1], upper=values[2]))
    axes[2].set_yticks([1, 0], ['Original model', 'PD-1 killing inhibition held'])
    axes[2].set_ylim(-.6, 1.6)
    axes[2].set_xlim(0, 34)
    axes[2].set_xticks([0, 10, 20, 30])
    axes[2].set_xlabel('Cancer-cell reduction from added nivolumab (%)', labelpad=5)
    for y in (.645, .315):
        fig.add_artist(Line2D([.04, .98], [y, y], transform=fig.transFigure,
                              color='#DCE3E8', linewidth=.65))
    stem = 'treatment_overview'
    for suffix in ('pdf', 'png', 'svg'):
        fig.savefig(args.output_dir/f'{stem}.{suffix}', dpi=200,
                    bbox_inches='tight', pad_inches=.045, facecolor='white')
    pd.DataFrame(rows).to_csv(args.output_dir/f'{stem}_plotted_values.csv', index=False)
    provenance = dict(immune_record_sha256=sha(args.immune_record), summary_sha256=sha(args.summary),
                      script_sha256=sha(Path(__file__)), font_family=family, font_sha256=sha(resolved_font),
                      immune_patient_target=immune['population_size_per_draw'], cancer_patient_target=250,
                      n_posterior_populations=100, display='Percentage reductions are the negated paired cancer effects.')
    (args.output_dir/f'{stem}_provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')
    caption = (
        'Immune remodeling, later cancer control and the contribution of CD8 killing. '
        '(A) Patient-median CD8, Treg and exhausted-CD8 fractions at day 21 under untreated '
        'progression, Cy+GVAX, and added nivolumab. Fractions use all modeled cells in tumor '
        'tissue as the denominator. (B) Paired cancer-cell reductions from adding GVAX to Cy '
        'and nivolumab to Cy+GVAX at days 21 and 90. Day-90 projections leave tumors in place '
        'and retain the original doses and timing. (C) Day-90 cancer-cell reduction from '
        'adding nivolumab in the original model and with PD-1 inhibition of CD8 killing held '
        'at the matched Cy+GVAX level, retaining nivolumab\'s other actions. Points summarize '
        'patient medians across 100 fitted populations; bars span the middle 90% of population '
        'medians. A retains the original immune-analysis cohort with a 500-patient target. '
        'B and C use the final 250-slot confirmation targets with question-specific passing '
        'cohorts; original nivolumab estimates can differ slightly. Cy, cyclophosphamide.'
    )
    (args.output_dir/f'{stem}_caption.txt').write_text(caption+'\n')
    print(args.output_dir/f'{stem}.pdf')


if __name__ == '__main__':
    main()
