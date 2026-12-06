"""Render a readable report and figure from the confirmation runner's outputs."""
from __future__ import annotations
import argparse
import json
import hashlib
import os
from pathlib import Path
import numpy as np
import pandas as pd
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[3]/'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(Path(__file__).resolve().parents[3]/'tmp/cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

LABELS = {
    'production_50pct:gvax_vs_original:gvax': 'Collagen production halved',
    'toward_iCAF:gvax_vs_original:gvax': 'Shift toward iCAF',
    'toward_myCAF:gvax_vs_original:gvax': 'Shift toward myCAF',
    'recruitment_tenth:gvax_vs_original:gvax': 'Macrophage recruitment ×0.1',
    'M1_transition_4x:gvax_vs_original:gvax': 'M1 transition rate ×4',
    'original:nivo_vs_original:gvax': 'Added nivolumab, original feedback',
    'space_replay:nivo_vs_space_replay:gvax': 'Added nivolumab, replayed feedback',
    'space_replay:nivo_vs_original:nivo': 'Replay versus original nivolumab arm',
    'cxcl12_tenth:gvax_vs_original:gvax': 'CXCL12 production reduced 90%',
    'combined_tenth:gvax_vs_original:gvax': 'Both production reductions',
    'combined_tenth:gvax_vs_production_50pct:gvax': 'Combination versus collagen reduction',
    'combined_tenth:gvax_vs_cxcl12_tenth:gvax': 'Combination versus CXCL12 reduction',
    'production_50pct:gvax_vs_production_50pct:cy_only': 'Added GVAX with collagen reduction',
    'cxcl12_tenth:gvax_vs_cxcl12_tenth:cy_only': 'Added GVAX with CXCL12 reduction',
    'combined_tenth:gvax_vs_combined_tenth:cy_only': 'Added GVAX with both reductions',
}


def validated_effects(effects,controls):
    bad={(int(r.population_id),int(r.sample_index)) for r in controls[controls.maximum_relative_error>.001].itertuples()}
    mask=[(int(r.population_id),int(r.sample_index)) not in bad for r in effects.itertuples()]
    return effects.loc[mask].copy(),bad


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,required=True)
    p.add_argument('--allow-incomplete',action='store_true',help='Label the report as incomplete and show recorded failures.')
    args=p.parse_args();folder=args.results
    status=json.loads((folder/'status.json').read_text())
    if not status['complete'] and not args.allow_incomplete:raise SystemExit('Incomplete run. Inspect failures, or explicitly use --allow-incomplete.')
    summary=pd.read_csv(folder/'population_summary.csv');endpoints=pd.read_csv(folder/'endpoints.csv')
    controls=pd.read_csv(folder/'numerical_controls.csv');failures=json.loads((folder/'failures.json').read_text())
    selected=json.loads((folder/'design.json').read_text())['patients']
    from paper.analysis.confirmation.reproduce_mechanisms import summarize_effects
    paired=pd.read_csv(folder/'paired_effects.csv')
    validated,bad=validated_effects(paired,controls)
    validated.to_csv(folder/'validated_paired_effects.csv',index=False)
    summary=summarize_effects(validated)
    summary.to_csv(folder/'validated_population_summary.csv',index=False)
    n_validated=validated[['population_id','sample_index']].drop_duplicates().shape[0]
    quality=dict(n_selected=status['n_selected'],n_full_design_complete=status['n_complete'],n_validated=n_validated,
                 numerical_tolerance_failed_patients=[list(k) for k in sorted(bad)],all_requested_controls_pass=status['numerical_controls_pass'],
                 report_generator_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                 source_manifest_sha256=hashlib.sha256((folder/'manifest.json').read_bytes()).hexdigest(),
                 source_table_sha256={name:hashlib.sha256((folder/name).read_bytes()).hexdigest() for name in ('paired_effects.csv','population_summary_diagnostic_complete.csv','numerical_controls.csv','endpoints.csv')})
    (folder/'quality_summary.json').write_text(json.dumps(quality,indent=2)+'\n')
    labels=list(LABELS); lines=['# Posterior mechanism confirmation','',
        f"- Selected {status['n_selected']} patients across {len({p[0] for p in selected})} posterior draws, two per fitting run.",
        f"- {status['n_complete']} patients completed the entire requested design. Recorded branch/patient failures: {status['n_failures']}.",
        f"- {n_validated} patients completed the design and passed every endpoint control. The tables and figure below use these patients.",
        f"- Successful branch exports: {len(endpoints)}. Numerical control comparisons among complete patients: {len(controls)}.",
        f"- Maximum scaled numerical-control error among complete patients: {controls.maximum_relative_error.max():.6g}.",
        '- Each row below gives the range of the separate population medians. It is not a posterior interval.',
        '- Cancer percentages require a comparison burden of at least one cell. Absolute changes and sub-cell flags are retained in the numerical tables.',
        '', '## Day-90 cancer effects under GVAX + Cy', '',
        '| Experiment | Median change across each posterior draw (%) | Patients with defined percentage per draw |',
        '| --- | --- | --- |']
    for comparison in labels:
        g=summary[(summary.day==90)&(summary.comparison==comparison)&(summary.measure=='cancer_cells_change_pct')].sort_values('population_id')
        if g.empty:continue
        values=', '.join(f'{int(r.population_id)}: {r.median:+.2f}' for r in g.itertuples())
        counts=', '.join(f'{int(r.population_id)}: {int(r.n_defined)}/{int(r.n_unique)}' for r in g.itertuples())
        lines.append(f'| {LABELS[comparison]} | {values} | {counts} |')
    lines+=['','## Added nivolumab readouts','','| Day | Feedback | Readout | Range of population medians (%) |','| --- | --- | --- | --- |']
    for day in (21,90):
        for comparison,feedback in [('original:nivo_vs_original:gvax','Original'),('space_replay:nivo_vs_space_replay:gvax','Replayed')]:
            for measure,label in [('cancer_cells_change_pct','Cancer'),('functional_cd8_change_pct','Functional CD8'),('combined_exhausted_change_pct','Exhausted CD8 count'),('exhausted_fraction_change_pct','Exhausted fraction among all cells')]:
                g=summary[(summary.day==day)&(summary.comparison==comparison)&(summary.measure==measure)]
                if len(g):lines.append(f'| {day} | {feedback} | {label} | {g["median"].min():+.3f} to {g["median"].max():+.3f} |')
    if (summary.comparison=='cxcl12_tenth:gvax_vs_original:gvax').any():
        lines+=['','## CXCL12 access and actual CD8 entry','','| Day | Readout | Range of population medians (%) |','| --- | --- | --- |']
        for day in (21,90):
            for measure,label in [('cxcl12_concentration_change_pct','CXCL12 concentration'),('cd8_entry_access_change_pct','Entry-access factor'),('central_cd8_change_pct','Circulating CD8 pool'),('cd8_entry_rate_change_pct','Actual CD8 entry rate')]:
                g=summary[(summary.day==day)&(summary.comparison=='cxcl12_tenth:gvax_vs_original:gvax')&(summary.measure==measure)]
                lines.append(f'| {day} | {label} | {g["median"].min():+.3f} to {g["median"].max():+.3f} |')
    sensitivity_path=folder/'population_summary_diagnostic_complete.csv'
    if sensitivity_path.exists():
        sensitivity=pd.read_csv(sensitivity_path)
        key=['population_id','day','comparison','measure']
        joined=summary.merge(sensitivity,on=key,suffixes=('_primary','_sensitivity'))
        cancer=joined[joined.measure=='cancer_cells_change_pct']
        delta=(cancer.median_primary-cancer.median_sensitivity).abs()
        lines+=['','## Sensitivity retaining completed mechanism runs','',
            f"- All mechanism branches completed for {status.get('n_diagnostic_complete','unreported')} selected patients.",
            f'- Largest change in a population median cancer percentage after retaining original-control failures and tolerance flags: {delta.max():.4g} percentage points.',
            '- `population_summary_diagnostic_complete.csv` gives the full sensitivity results. These patients retain their original-control failure status.']
    lines+=['','## Numerical failures','']
    if failures:
        for f in failures:
            lines.append(f"- Population {f['population_id']}, patient {f['sample_index']}, {f.get('case','patient')}, {f.get('arm','')}, day {f.get('day','')}: {'CVODE corrector convergence failure' if 'corrector convergence test failed' in f['error'] else f['error'].splitlines()[-1]}")

    else:lines+=['- None.']
    for row in controls[controls.maximum_relative_error>.001].itertuples():
        lines.append(f'- Population {row.population_id}, patient {row.sample_index}, {row.case}, {row.arm}, day {row.day}: scaled endpoint discrepancy {row.maximum_relative_error:.6g} exceeds 0.001.')
    lines+=['','`failures.json` retains the full error text. No selected patient was replaced. The primary report additionally excludes patients with numerical-control discrepancies above tolerance. All completed mechanism branches are retained in the separate sensitivity.']
    lines+=['','## Reproduction','','Rerun the runner with the frozen selection and output directory recorded for this design, then:', '', '```bash',
        '.venv/bin/python -m paper.analysis.confirmation.summarize_mechanism_confirmation \\',f'  --results {folder.as_posix()}'+(' --allow-incomplete' if not status['complete'] else ''),'```','',
        'See `paper/analysis/REPRODUCING_MECHANISM_EXPERIMENTS.md` for inputs, revisions, raw-cache provenance and numerical checks.']
    (folder/'REVIEW.md').write_text('\n'.join(lines)+'\n')
    stromal=(summary.comparison=='cxcl12_tenth:gvax_vs_original:gvax').any()
    comparisons=([labels[0],labels[8],labels[9],labels[10],labels[11]] if stromal else labels[:5]+[labels[5],labels[6]])
    fig,axes=plt.subplots(2,3 if stromal else 4,figsize=(12,7) if stromal else (13,6),sharey=False)
    for ax,comparison in zip(axes.flat,comparisons):
        g=summary[(summary.day==90)&(summary.comparison==comparison)&(summary.measure=='cancer_cells_change_pct')].sort_values('population_id')
        x=np.arange(len(g));y=g['median'].to_numpy()
        ax.axhline(0,color='#999999',lw=.7)
        ax.errorbar(x,y,yerr=np.array([y-g.q10,g.q90-y]),fmt='o',ms=4,color='#2166C1',lw=1,capsize=2)
        if len(g) and g.q90.max()-g.q10.min()>200:
            ax.set_yscale('symlog',linthresh=5)
            low,high=ax.get_ylim()
            ticks=[v for v in (-1000,-100,-10,0,10,100,1000,10000) if low<=v<=high]
            ax.set_yticks(ticks,[str(v) for v in ticks])
            ax.text(.02,.98,'Linear within ±5%, log beyond',transform=ax.transAxes,va='top',fontsize=7)
        ax.set_xticks(x,g.population_id.astype(int).astype(str),fontsize=8)
        ax.set_xlabel('Posterior population ID',fontsize=8);ax.set_ylabel('Cancer change (%)',fontsize=8)
        ax.set_title(LABELS[comparison],fontsize=9)
        ax.spines[['top','right']].set_visible(False)
    axes.flat[-1].axis('off')
    axes.flat[-1].text(0,1,'Day 90\nPoints: population medians\nBars: central 80% patient range\n\nPercentages defined when\ncomparison cancer burden ≥1 cell.\n\n'+f"Validated patients: {n_validated}/{status['n_selected']}",va='top',fontsize=10)
    fig.tight_layout();fig.savefig(folder/'confirmation.png',dpi=180);plt.close(fig)
    print(folder/'REVIEW.md')


if __name__=='__main__':main()
