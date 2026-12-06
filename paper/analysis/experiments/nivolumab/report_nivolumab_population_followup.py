"""Make a plain report and scientific figures from the nivolumab follow-up."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[4]/'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(Path(__file__).resolve().parents[4]/'tmp/cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--results',type=Path,required=True)
    args=p.parse_args();folder=args.results
    convergence=pd.read_csv(folder/'nested_patient_convergence.csv')
    mechanisms=pd.read_csv(folder/'population_mechanism_summary.csv')
    patient_metrics=pd.read_csv(folder/'paired_trajectory_metrics.csv')
    status=json.loads((folder/'status.json').read_text())
    c=convergence[(convergence.quality_policy=='current_and_prior_controls')&(convergence.day==90)].copy()
    counts=c[c.n_requested==60].set_index('population_id')
    table=c.pivot(index='population_id',columns='n_requested',values='median')
    m=mechanisms[mechanisms.day==90].set_index('population_id')
    good_ids=patient_metrics.loc[patient_metrics.passes_current_and_prior_controls,'sample_index'].unique()
    effects=pd.read_csv(folder/'paired_effects.csv');effects=effects[effects.sample_index.isin(good_ids)]
    early=effects[effects.day==21].groupby('population_id').cd8_treg_change_pct.median()
    weights=counts.weighted_median
    lines=['# Nivolumab population follow-up','',
      '- Expanded the same eight posterior populations from 20 to 60 unique patients each, retaining the original 20 and fixed-seed random additions.',
      f"- Dense mechanism runs completed for {status['n_diagnostic_complete']}/{status['n_selected']} patients. Original-executable checks completed for {status['n_complete']}.",
      f"- The primary follow-up retains {len(good_ids)} patients after current controls and earlier numerical flags. Failures are not replaced.",
      '- Every percentage below is a median of paired patient contrasts within a posterior population. Ranges across these eight populations are descriptive, not posterior intervals.',
      '', '## Does the response spread persist with more patients?','',
      '| Posterior population | 20 patients | 40 patients | 60 patients | Eligible-assignment weighted, 60 | Defined cancer percentages / primary patients, 60 |',
      '| --- | --- | --- | --- | --- | --- |']
    for pop,row in table.iterrows():
        n=counts.loc[pop]
        lines.append(f'| {int(pop)} | {row[20]:+.2f}% | {row[40]:+.2f}% | {row[60]:+.2f}% | {weights.loc[pop]:+.2f}% | {int(n.n_defined)}/{int(n.n_complete)} |')
    lines+=['',f'The range of day-90 population medians is {table[60].min():+.2f}% to {table[60].max():+.2f}%. Increasing the sample changes individual estimates but preserves the wide response spread.',
            '', '## Early immune counts and later cancer control','',
            '| Population | Day-21 CD8/Treg change | Day-90 cancer change | Mean functional CD8 over days 0–90 | Mean cancer-killing rate per cancer cell over days 0–90 |',
            '| --- | --- | --- | --- | --- |']
    for pop,row in m.iterrows():
        lines.append(f'| {int(pop)} | {early.loc[pop]:+.2f}% | {row.cancer_cells_change_pct:+.2f}% | {row.mean_functional_cd8_change_pct:+.2f}% | {row.mean_cd8_kill_rate_per_cancer_change_pct:+.2f}% |')
    lines+=['',
      'The strongest-response populations do not have more functional CD8 cells on average over the full interval. They do have greater modeled cancer-killing activity. Nivolumab can therefore have a substantial cancer effect while changing the day-21 CD8/Treg ratio little.',
      '', '## What points toward a mechanism?','',
      '| Population | Mean release of PD-1 killing brake, absolute factor change | Baseline progenitor fraction of CD8 | Reinvigoration share of functional-cell inputs with nivolumab |',
      '| --- | --- | --- | --- |']
    for pop,row in m.iterrows():
        lines.append(f'| {int(pop)} | {row.mean_pd1_killing_access_difference:+.3f} | {100*row.baseline_progenitor_exhausted_fraction_of_cd8:.2f}% | {row.nivo_reinvigoration_share_functional_inputs_pct:.2f}% |')
    lines+=['',
      '- Anti-PD-1 occupancy is similar across populations. Differences in drug engagement do not explain the wide response spread in this screen.',
      '- Stronger responses accompany greater release of the modeled PD-1 inhibition of cancer killing. The native killing rule directly contains this factor.',
      '- A larger baseline progenitor fraction is not a simple explanation. Two of the strongest-response populations have low progenitor fractions.',
      '- Cell numbers and killing activity are different readouts. Lower later cell counts can also follow reduced cancer burden and changed stimulation.',
      '- Integrated growth and death terms reconstruct the paired cancer difference. These terms are evolving accounting components, not isolated causal contributions.',
      '', '## What this changes','',
      'The larger sample supports treatment-response heterogeneity across the fitted populations. The existing small day-21 CD8/Treg effect and the new large later cancer effects can coexist. Broad statements that nivolumab has little effect should specify the endpoint and time.',
      '', '## Next mechanism test','',
      'Replay the GVAX-only PD-1 killing-access factor specifically in the cancer-killing term during nivolumab treatment, while retaining drug engagement, progenitor reinvigoration and all other effects. Include original and self-replay controls. This would test how much of the strong cancer response depends on releasing the direct killing brake.',
      '', 'CAF comparisons and progenitor-supply variants remain queued after the nivolumab mechanism work.',
      '', '## Numerical record and reproduction','',
      f"- Original-executable failures: {status['n_failures']} branches. Full errors and patient IDs are in failures.json.",
      '- The current complete-patient endpoint controls pass. Earlier untreated-control flags remain excluded in the conservative primary follow-up.',
      '- The all-dense and current-control-only convergence summaries remain in nested_patient_convergence.csv.',
      '- Cancer percentages with a comparison burden below one cell are undefined. Absolute cell differences remain recorded.',
      '- Commands, frozen selections, input hashes and pinned software are described in paper/analysis/REPRODUCING_MECHANISM_EXPERIMENTS.md.']
    (folder/'FOLLOWUP_REVIEW.md').write_text('\n'.join(lines)+'\n')
    fig,ax=plt.subplots(figsize=(7,4.5));colors=plt.cm.viridis(np.linspace(.05,.95,len(table)))
    for (pop,row),color in zip(table.iterrows(),colors):
        ax.plot([20,40,60],row[[20,40,60]],marker='o',color=color,label=str(int(pop)))
    ax.set_xticks([20,40,60]);ax.set_xlabel('Selected unique patients per posterior population')
    ax.set_ylabel('Median added-nivolumab cancer change (%)');ax.set_title('Day-90 response spread persists with more patients')
    ax.axhline(0,color='#999999',lw=.7);ax.legend(title='Population',ncol=2,fontsize=8)
    ax.spines[['top','right']].set_visible(False);fig.tight_layout();fig.savefig(folder/'patient_convergence.png',dpi=180);plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(12,4))
    panels=[(early,'Day-21 CD8/Treg change (%)'),(m.mean_functional_cd8_change_pct,'Mean functional CD8 change, days 0–90 (%)'),(m.mean_pd1_killing_access_difference,'Mean PD-1 killing-access change, days 0–90')]
    for panel,(ax,(x,label)) in enumerate(zip(axes,panels)):
        ax.scatter(x.loc[m.index],m.cancer_cells_change_pct,color='#2166C1')
        for pop in m.index:
            offset=((-18,8) if int(pop)==63 else (8,-14)) if panel==2 and int(pop) in (28,63) else (4,4)
            ax.annotate(str(int(pop)),(x.loc[pop],m.loc[pop,'cancer_cells_change_pct']),xytext=offset,textcoords='offset points',fontsize=8)
        ax.set_xlabel(label,fontsize=8);ax.set_ylabel('Day-90 median cancer change (%)',fontsize=8)
        ax.axhline(0,color='#999999',lw=.7);ax.spines[['top','right']].set_visible(False)
    fig.suptitle('Early cell counts and later cancer control describe different responses',fontsize=12)
    fig.tight_layout();fig.savefig(folder/'immune_counts_and_killing.png',dpi=180);plt.close(fig)
    manifest=dict(script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  input_sha256={name:hashlib.sha256((folder/name).read_bytes()).hexdigest() for name in ('nested_patient_convergence.csv','population_mechanism_summary.csv','paired_trajectory_metrics.csv','paired_effects.csv','status.json')})
    (folder/'followup_report_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(folder/'FOLLOWUP_REVIEW.md')


if __name__=='__main__':main()
