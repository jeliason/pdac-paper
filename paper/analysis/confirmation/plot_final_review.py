"""Standalone scientific overview of the six completed mechanism experiments."""
import argparse
import os
from pathlib import Path
import numpy as np
import pandas as pd
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[3]/'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(Path(__file__).resolve().parents[3]/'tmp/cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--interpretation-dir',type=Path,required=True);p.add_argument('--population-summaries',type=Path,required=True);p.add_argument('--target-patients',type=int,choices=(60,125,250),default=60)
    args=p.parse_args();out=args.interpretation_dir
    frame=pd.read_csv(out/'patient_count_population_changes.csv')
    previous={60:40,125:60,250:125}[args.target_patients]
    frame=frame[(frame.day==90)&(frame.from_patients==previous)&(frame.to_patients==args.target_patients)]
    def effects(q,c):return -frame[(frame.question==q)&(frame.comparison==c)].to_median.to_numpy()
    volume=[]
    for chunk in pd.read_csv(args.population_summaries,usecols=['question','day','comparison','measure','nested_patient_target','median'],chunksize=50000):
        volume.extend(-chunk[(chunk.question==2)&(chunk.day==90)&(chunk.nested_patient_target==args.target_patients)&(chunk.measure=='tumor_volume_ml_change_pct')&(chunk.comparison=='production_50pct:gvax_vs_original:gvax')]['median'].to_numpy())
    panels=[('1. Later cancer control',[('GVAX added to Cy',effects(1,'original:gvax_vs_original:cy_only')),('Nivolumab added to GVAX',effects(1,'original:nivo_vs_original:gvax'))]),
        ('2. Less collagen: volume versus cancer',[('Cancer-cell reduction',effects(2,'production_50pct:gvax_vs_original:gvax')),('Physical-volume reduction',np.array(volume))]),
        ('3. Stromal interventions',[('Less CXCL12',effects(3,'cxcl12_tenth:gvax_vs_original:gvax')),('Less collagen',effects(3,'production_50pct:gvax_vs_original:gvax')),('Both',effects(3,'combined_tenth:gvax_vs_original:gvax'))]),
        ('4. CAF state, loss and growth support',[('Shift toward iCAF',effects(4,'toward_iCAF:gvax_vs_original:gvax')),('Same shift, growth support held',effects(4,'caf_replay:gvax_vs_original:gvax')),('Shift toward myCAF',effects(4,'toward_myCAF:gvax_vs_original:gvax')),('Increase CAF death',effects(4,'CAF_death_4x:gvax_vs_original:gvax'))]),
        ('5. Macrophage removal versus state change',[('Reduce recruitment',effects(5,'recruitment_tenth:gvax_vs_original:gvax')),('Increase M1 transition',effects(5,'M1_transition_4x:gvax_vs_original:gvax'))]),
        ('6. Added nivolumab under different mechanisms',[('Original model',effects(6,'original:nivo_vs_original:gvax')),('Direct killing gate held',effects(6,'kill_replay:nivo_vs_kill_replay:gvax')),('Progenitor-space feedback held',effects(6,'space_replay:nivo_vs_space_replay:gvax')),('Larger capacity + external supply*',effects(6,'cap25_inflow4:nivo_vs_cap25_inflow4:gvax'))])]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(3,2,figsize=(15,11),layout='constrained');rng=np.random.default_rng(42)
    for ax,(title,items) in zip(axes.flat,panels):
        for i,(label,values) in enumerate(items):
            values=values[np.isfinite(values)];q05,median,q95=np.quantile(values,[.05,.5,.95]);color='#B45F06' if '*' in label else '#2166C1'
            ax.scatter(values,i+rng.uniform(-.13,.13,len(values)),s=10,color=color,alpha=.23,linewidths=0)
            ax.hlines(i,q05,q95,color=color,lw=3);ax.plot(median,i,'o',color=color,ms=6)
            ax.annotate(f'{median:.2f}%',(median,i),xytext=(0,12),textcoords='offset points',ha='center',fontsize=9)
        ax.set_yticks(range(len(items)),[label for label,_ in items]);ax.invert_yaxis();ax.margins(y=.35)
        ax.axvline(0,color='#777777',lw=.8,ls='--');ax.set_title(title,loc='left',fontsize=12,pad=12)
        ax.set_xlabel('Reduction at day 90 (%)   ← increase | reduction →')
    fig.suptitle('Six biological questions across 100 fitted posterior populations\nDots: population medians · thick ranges: central 90% · circles: median across populations',fontsize=15)
    fig.supxlabel(f'All effects use matched controls. Panel 2 includes volume. Panel 6 compares nivolumab with its own GVAX control in each setting.\n*Unfitted progenitor-supply sensitivity. Original conservative primary. Numerical-review sensitivity is reported separately. Selected target: {args.target_patients} patients per population.',fontsize=9)
    fig.savefig(out/'six_question_overview.png',dpi=180);fig.savefig(out/'six_question_overview.pdf');plt.close(fig)


if __name__=='__main__':main()
