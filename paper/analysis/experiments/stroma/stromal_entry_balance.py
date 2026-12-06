"""Postprocess question-3 trajectories to factor the CD8 tumor-entry flux.

No new simulations or parameter changes. Verify the native entry expression,
then compare the circulating pool with the CXCL12 access factor per patient.
"""
from __future__ import annotations
import json
import os
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[4];sys.path.insert(0,str(ROOT))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'tmp/cache'))
from paper.analysis.experiments.stroma import stromal_barrier_comparison as experiment
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.native import run_pex_counterfactuals as shared
OUT=shared.ROOT/'paper/analysis'


def entry_ratio_from_factors(volume,central_pool,recruitment,access,vascular):
    return volume*central_pool*recruitment*access*vascular


def main():
    source=OUT/'stromal_barrier_endpoints.csv';summary_path=OUT/'stromal_barrier_summary.json'
    report=json.loads(summary_path.read_text())
    if report['endpoints_sha256']!=shared.sha256(source):raise ValueError('endpoint record hash mismatch')
    frame=pd.read_csv(source)
    theta_path=ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if report['manifest']['theta_sha256']!=shared.sha256(theta_path):raise ValueError('parameter pool changed')
    theta=pd.read_csv(theta_path).set_index('sample_index')
    rows=[];native_errors=[];factor_errors=[]
    for (index,arm,day),group in frame.groupby(['sample_index','arm','day']):
        values={}
        par=lambda key:float(theta.loc[index,key]) if key in theta else float(followup.DEFAULTS[key])
        for _,row in group.iterrows():
            prefix=Path(row.prefix)
            if shared.sha256(prefix.with_suffix('.bin'))!=row.trajectory_sha256:raise ValueError('raw trajectory changed')
            trajectory,header,names,_=followup.read_branch(prefix)
            c=dict(zip(names,trajectory[-1]))
            recruitment=c['C_total']**2/(c['C_total']**2+par('K_C2_recruit'))
            values[row.case]={'volume':c['V_T'],'central_pool':c['V_C.CD8'],
                              'recruitment':recruitment,'access':1-c['H_CXCL12_Texcl'],
                              'vascular':c['H_vasc'],'entry':row.cd8_entry_rate}
            reconstructed=experiment.tumor_entry_rate(par('q_CD8_T_in'),c['V_T'],c['V_C.CD8'],c['C_total'],par('K_C2_recruit'),1-c['H_CXCL12_Texcl'],c['H_vasc'])
            native_errors.append(abs(reconstructed-row.cd8_entry_rate)/max(abs(row.cd8_entry_rate),1e-12))
        original=values['original']
        for case,v in values.items():
            ratios={key:v[key]/original[key] for key in v}
            product=entry_ratio_from_factors(*(ratios[key] for key in ('volume','central_pool','recruitment','access','vascular')))
            factor_errors.append(abs(product-ratios['entry'])/max(abs(ratios['entry']),1e-12))
            rows.append({'sample_index':index,'arm':arm,'day':day,'case':case,
                         **{f'{key}_ratio':value for key,value in ratios.items()},
                         'factorized_entry_ratio':product})
    if max(native_errors)>1e-10 or max(factor_errors)>1e-10:raise ValueError('entry factorization failed')
    paired=pd.DataFrame(rows);paired.to_csv(OUT/'stromal_entry_balance.csv',index=False)
    summaries={}
    for (case,arm,day),g in paired.groupby(['case','arm','day']):
        summaries.setdefault(case,{}).setdefault(arm,{})[str(day)]={key:followup.quantiles(100*(g[key]-1)) for key in g if key.endswith('_ratio')}
    result={'script_sha256':shared.sha256(Path(__file__)),'source_endpoints_sha256':shared.sha256(source),
            'source_summary_sha256':shared.sha256(summary_path),'n_endpoint_factorizations':len(rows),
            'maximum_entry_reconstruction_relative_error':max(native_errors),'maximum_factorization_relative_error':max(factor_errors),
            'equation':'entry = q_per_mL_min * 1440 * tumor_volume_mL * circulating_CD8_count * cancer_recruitment_gate * CXCL12_access_factor * vascular_gate',
            'summaries_change_pct':summaries}
    (OUT/'stromal_entry_balance_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(7.5,4.5),constrained_layout=True)
    g=paired[(paired.case=='cxcl12_tenth')&(paired.arm=='gvax')].groupby('day').median(numeric_only=True)
    for key,label,color in [('access','CXCL12 entry-access factor','#2166C1'),('central_pool','Circulating CD8 pool','#B45F06'),('entry','Actual CD8 entry rate','#444444')]:
        ax.plot(g.index,100*(g[f'{key}_ratio']-1),marker='o',color=color,label=label)
    ax.axhline(0,color='#999999',lw=.8)
    ax.set(title='90% lower CXCL12 production with Cy + GVAX',xlabel='Days after diagnosis',ylabel='Median paired change vs original (%)')
    ax.legend(fontsize=10)
    fig.savefig(OUT/'stromal_entry_balance.png',dpi=180);plt.close(fig)
    lines=['# CD8 entry-flux balance after CXCL12 production reduction','',
           'Postprocessing only: no additional simulations or interventions. All terms are evaluated within matched patients.',
           '', 'Entry depends multiplicatively on tumor volume, the circulating CD8 pool, the cancer-dependent recruitment gate, the CXCL12 access factor, and vascular access. Native coefficients are converted from minutes to days.',
           '', '| CXCL12 production | Arm | Day | Entry-access factor change (%) | Circulating CD8 pool change (%) | Entry-rate change (%) |',
           '| --- | --- | --- | --- | --- | --- |']
    for case in ('cxcl12_half','cxcl12_tenth'):
        for arm in experiment.ARMS:
            for day,g in summaries[case][arm].items():
                lines.append(f"| {experiment.CASES[case][1]} | {arm} | {day} | {g['access_ratio']['median']:+.3f} | {g['central_pool_ratio']['median']:+.3f} | {g['entry_ratio']['median']:+.3f} |")
    g=summaries['cxcl12_tenth']['gvax']['90']
    lines+=['',f"At day 90 under Cy+GVAX, the entry-access factor increased by a median {g['access_ratio']['median']:.1f}%, while the circulating CD8 pool fell {abs(g['central_pool_ratio']['median']):.1f}% and the entry flux changed {g['entry_ratio']['median']:+.2f}%.",
            'The flux identity shows an offsetting pool adjustment accompanying relief of exclusion. The plotted medians need not multiply exactly; the product identity is checked within every patient.',
            'This does not isolate which upstream processes set the circulating pool. Testing priming, supply, and redistribution is deferred to the corresponding later biological questions.',
            '',f'Endpoint factorizations checked: {len(rows)}. Maximum reconstruction error: {max(native_errors):.3g}. Maximum paired product error: {max(factor_errors):.3g}.',
            '', 'Reproduce: .venv/bin/python paper/analysis/stromal_entry_balance.py','']
    (OUT/'STROMAL_ENTRY_BALANCE_REVIEW.md').write_text('\n'.join(lines))
    print(json.dumps({k:result[k] for k in ('n_endpoint_factorizations','maximum_entry_reconstruction_relative_error','maximum_factorization_relative_error')},indent=2))


if __name__=='__main__':main()
