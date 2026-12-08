"""Render aligned cancer-effect comparisons from the final paired simulations.

Panel A compares intervention effects under Cy and Cy+GVAX.
Panel B uses the within-patient change in added-GVAX benefit.
Both display reductions or improvements as positive for greater benefit.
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

ROWS = [
    (2, 'production_50pct', 'Reduced collagen production', 9.0),
    (3, 'cxcl12_tenth', 'Reduced CXCL12 production', 8.0),
    (3, 'combined_tenth', 'Collagen + CXCL12', 7.0),
    (4, 'toward_iCAF', 'Toward iCAFs', 5.5),
    (4, 'toward_myCAF', 'Toward myCAFs', 4.5),
    (4, 'CAF_death_4x', 'Increased CAF death', 3.5),
    (5, 'recruitment_tenth', 'Reduced macrophage recruitment', 2.0),
    (5, 'M1_transition_4x', 'M2-to-M1 shift', 1.0),
]
BLUE = '#1769C2'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_effect(frame, question, comparison):
    selected = frame[(frame.question == question) & (frame.comparison == comparison)]
    if len(selected) != 1 or int(selected.iloc[0].n_posterior_draws) != 100:
        raise ValueError(f'Expected one final 100-population summary: {question}, {comparison}')
    row = selected.iloc[0]
    values = np.array([row.q05_population_median, row.median_population_median,
                       row.q95_population_median], dtype=float)
    if not np.isfinite(values).all() or np.any(np.diff(values) < 0):
        raise ValueError('Invalid posterior interval')
    return values


def point(ax, values, y, color, marker='o'):
    lower, median, upper = values
    ax.errorbar(median, y, xerr=[[median-lower], [upper-median]],
                fmt=marker, markersize=4, color=color,
                markeredgewidth=.8, elinewidth=1.2, capsize=0, zorder=3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--summary', type=Path, required=True)
    parser.add_argument('--interactions', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--font-family', default='DejaVu Sans')
    parser.add_argument('--font-file', type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    full = pd.read_csv(args.summary)
    frame = full[(full.day == 90) & (full.nested_patient_target == 250) &
                 (full.measure == 'cancer_cells_change_pct')]
    interactions = pd.read_csv(args.interactions)
    if args.font_file:
        font_manager.fontManager.addfont(args.font_file)
        family = font_manager.FontProperties(fname=args.font_file).get_name()
    else:
        family = args.font_family
    resolved_font = Path(font_manager.findfont(family, fallback_to_default=False))
    plt.rcParams.update({'font.family': family, 'font.size': 12,
                         'axes.titlesize': 12, 'axes.labelsize': 11,
                         'xtick.labelsize': 10.5, 'ytick.labelsize': 11,
                         'axes.linewidth': .7, 'pdf.fonttype': 42,
                         'svg.fonttype': 'none'})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 5.6), sharey=True)
    fig.subplots_adjust(left=.36, right=.985, bottom=.25, top=.84, wspace=.30)
    axes[0].set_yticks([row[3] for row in ROWS], [row[2] for row in ROWS])
    titles = ['Cancer control\nWith vs without intervention',
              'GVAX benefit\nWith vs without intervention']
    for i, ax in enumerate(axes):
        ax.set_ylim(.5, 9.5)
        ax.set_title(titles[i], loc='left', pad=8, fontsize=11)
        ax.text(-.10, 1.09, 'AB'[i], transform=ax.transAxes,
                fontsize=13, fontweight='bold')
        ax.axvline(0, color='#6E7781', lw=.8, ls=(0, (3, 3)))
        ax.spines[['top', 'right', 'left']].set_visible(False)
        ax.tick_params(axis='y', length=0)
        ax.tick_params(axis='x', width=.7)
        ax.set_axisbelow(True)
        ax.grid(axis='x', color='#E8EBEF', lw=.7)
    axes[0].set_xlim(-11, 22)
    axes[0].set_xticks([-10, 0, 10, 20])
    axes[0].set_xlabel('Paired cancer-cell\nreduction (%)', labelpad=5)
    source_rows = []
    for question, case, label, y in ROWS:
        for arm, offset, color, marker in [('cy_only', .12, '#6E7781', 'o'),
                                            ('gvax', -.12, BLUE, 's')]:
            values = load_effect(frame, question, f'{case}:{arm}_vs_original:{arm}')
            reduction = -values[::-1]
            point(axes[0], reduction, y+offset, color, marker)
            source_rows.append(dict(question=question, case=case, panel=arm,
                                    lower=reduction[0], median=reduction[1], upper=reduction[2]))
        selected = interactions[(interactions.question == question) &
                                (interactions.day == 90) & (interactions.case == case) &
                                (interactions.measure == 'cancer_cells_change_pct')]
        if len(selected) != 1 or int(selected.iloc[0].n_populations) != 100:
            raise ValueError('Incomplete paired interaction summary')
        row = selected.iloc[0]
        values = np.array([row.q05_paired_change, row.median_paired_change, row.q95_paired_change])
        if not np.isfinite(values).all() or np.any(np.diff(values)<0):
            raise ValueError('Invalid paired interaction interval')
        improvement = -values[::-1]
        point(axes[1], improvement, y, '#222222')
        source_rows.append(dict(question=question, case=case, panel='paired_vaccine_benefit_change',
                                lower=improvement[0], median=improvement[1], upper=improvement[2]))
    axes[0].legend(handles=[Line2D([], [], marker='o', color='#6E7781', label='Cy alone'),
                           Line2D([], [], marker='s', color=BLUE, label='Cy+GVAX')],
                  loc='upper left', bbox_to_anchor=(0, -.27),
                  frameon=False, fontsize=11, handlelength=1.2, borderaxespad=0,
                  ncol=2, columnspacing=1.2)
    axes[1].set_xlim(-1, 2.1)
    axes[1].set_xticks([-1, 0, 1, 2])
    axes[1].set_xlabel('Paired change in GVAX\nbenefit (percentage points)', labelpad=5)
    stem = 'intervention_matrix'
    for suffix in ('png', 'pdf', 'svg'):
        fig.savefig(args.output_dir/f'{stem}.{suffix}', dpi=200, facecolor='white',
                    bbox_inches='tight', pad_inches=.045)
    pd.DataFrame(source_rows).to_csv(args.output_dir/f'{stem}_plotted_values.csv', index=False)
    provenance = dict(summary_sha256=sha(args.summary), script_sha256=sha(Path(__file__)),
                      font_family=family, font_sha256=sha(resolved_font),
                      second_panel='paired within-patient change in added-GVAX benefit',
                      display_sign='Cancer effects are negated so rightward means greater benefit in both panels.',
                      interactions_sha256=sha(args.interactions))
    (args.output_dir/f'{stem}_provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')
    caption = (
        'Effects of stromal and macrophage interventions on day-90 cancer control '
        'and vaccination. (A) Percentage reduction in live cancer cells from each '
        'intervention compared with the same patients without that intervention, '
        'under Cy alone (gray circles) and Cy+GVAX (blue squares). '
        '(B) Within-patient change in the cancer-cell percentage reduction from '
        'adding GVAX to Cy after each intervention, in percentage points. '
        'Each patient contributes all four conditions: Cy and Cy+GVAX, each '
        'with and without the mechanism intervention. The change in vaccine '
        'benefit is calculated within each patient before taking medians. '
        'Rightward indicates greater reduction from intervention in A and greater '
        'added-GVAX benefit in B. A and B use different contrasts, units and axis '
        'ranges. Dots summarize patient medians across 100 fitted populations; '
        'bars span the middle 90% of population medians. Collagen production was '
        'halved, both CXCL12 sources '
        'reduced 90%, activated-CAF death coefficients quadrupled, macrophage '
        'recruitment reduced 90%, and the M2-to-M1 transition coefficient '
        'quadrupled. CAF shifts use the previously described reciprocal '
        'transition-rate changes. Cy, cyclophosphamide.'
    )
    (args.output_dir/f'{stem}_caption.txt').write_text(caption+'\n')
    print(args.output_dir/f'{stem}.pdf')


if __name__ == '__main__':
    main()
