"""Refresh main Figures 2--4 and 7 from the existing numerical records.

Writes full parameter/baseline displays for the supplement and a table naming
the calibration statistics outside their predictive intervals. No fitting or
simulation is performed by this renderer.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from paper.figures.build_posterior_results import PARAMETER_LABELS, SCENARIOS

BLUE, ORANGE, GRAY, RED = '#1769C2', '#E67E22', '#6E7781', '#C43C39'
BASELINE = [
    ('CD8/Treg balance', 'CD8/Treg balance', 'log'),
    ('Progenitor-exhausted CD8', 'Progenitor-exhausted CD8', 'percent'),
    ('M1/M2 ratio', 'M1/M2 ratio', 'log'),
    ('Collagen volume fraction', 'Collagen volume fraction', 'percent'),
    ('iCAF fraction of CAFs', 'iCAF fraction of CAFs', 'percent'),
    ('Diameter growth (cm/year)', 'Diameter growth (cm/year)', 'linear'),
]
FULL_BASELINE = [BASELINE[0], ('Terminally exhausted CD8', 'Terminally exhausted CD8', 'percent'),
                 BASELINE[1], BASELINE[2], ('Mature cDC fraction', 'Mature cDC fraction', 'percent'),
                 *BASELINE[3:]]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean(ax, grid='x'):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(width=.7)
    ax.set_axisbelow(True)
    ax.grid(axis=grid, color='#E8EBEF', linewidth=.7)


def letter(ax, text, x=-.12):
    ax.text(x, 1.04, text, transform=ax.transAxes, fontsize=13, fontweight='bold')


def save(fig, output):
    for suffix in ('pdf','png','svg'):
        fig.savefig(output.with_suffix('.'+suffix), dpi=200, bbox_inches='tight',
                    pad_inches=.045, facecolor='white')
    plt.close(fig)


def draw_ppc(rows, output):
    fig = plt.figure(figsize=(7.2,4.2))
    ax = fig.add_axes([.14,.17,.47,.59])
    cover = fig.add_axes([.80,.17,.17,.59])
    x = np.arange(1,len(rows)+1)
    values = np.array([r['observed_percentile'] for r in rows])
    covered = np.array([r['covered'] for r in rows])
    ax.axhspan(5,95,color='#DCEBFA',alpha=.62,zorder=0)
    ax.axhline(50,color=GRAY,lw=.7,ls='--')
    ax.scatter(x[covered],values[covered],s=15,color=BLUE,zorder=3)
    ax.scatter(x[~covered],values[~covered],s=20,color=RED,zorder=3)
    ax.set(xlim=(-1,len(rows)+2),ylim=(-2,102),xlabel='Calibration statistic',
           ylabel='Observed percentile (%)')
    ax.set_xticks([1,20,40,60,80,93])
    ax.set_yticks([0,25,50,75,100])
    starts=[]
    for i,(scenario,label) in enumerate(SCENARIOS):
        selected=x[np.array([r['scenario']==scenario for r in rows])]
        starts.append((selected[0],selected[-1]))
        ax.text(selected.mean(),104+11*(i%2),label.replace('GVAX + Cy','Cy+GVAX'),
                ha='center',va='bottom',fontsize=9.5,clip_on=False)
    for (_,end),(start,_) in zip(starts[:-1],starts[1:]):
        ax.axvline((end+start)/2,color='#BBC4CD',lw=.7)
    coverage=[]
    for scenario,label in SCENARIOS:
        flags=[r['covered'] for r in rows if r['scenario']==scenario]
        coverage.append((label.replace('GVAX + Cy','Cy+GVAX'),sum(flags),len(flags)))
    coverage.append(('Overall',sum(covered),len(rows)))
    y=np.arange(len(coverage))[::-1]
    fractions=np.array([a/b for _,a,b in coverage])
    cover.barh(y,fractions,height=.55,color=[BLUE]*4+['#16856B'],zorder=2)
    cover.axvline(.9,color=GRAY,lw=.8,ls='--')
    cover.set_yticks(y,[r[0] for r in coverage])
    cover.tick_params(axis='y',length=0)
    cover.set_xlim(0,1.28)
    cover.set_xticks([0,.5,1])
    cover.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    cover.set_xlabel('Coverage',labelpad=5)
    for yi,fraction,(_,number,total) in zip(y,fractions,coverage):
        cover.text(fraction+.03,yi,f'{number}/{total}',va='center',fontsize=10)
    clean(ax,'y');clean(cover)
    ax.text(-.22,1.20,'A',transform=ax.transAxes,fontsize=13,fontweight='bold')
    cover.text(-.25,1.20,'B',transform=cover.transAxes,fontsize=13,fontweight='bold')
    save(fig,output)


def draw_learning(rows, output, count):
    fig,axes=plt.subplots(2,1,figsize=(7.2,5.7 if count==6 else 7.9),sharex=True)
    for i,(ax,kind,title,color) in enumerate(zip(axes,['center','width'],
            ['Population centers','Between-patient widths'],[BLUE,ORANGE])):
        score=rows[f'{kind}_shift'].abs()+rows[f'{kind}_contraction'].clip(lower=0)
        selected=rows.loc[score.sort_values(ascending=False,kind='stable').head(count).index].iloc[::-1]
        mid=selected[f'{kind}_median'].to_numpy();lo=selected[f'{kind}_q05'].to_numpy();hi=selected[f'{kind}_q95'].to_numpy()
        ax.axvspan(-1.645,1.645,color='#F0F2F4',zorder=0)
        ax.axvline(0,color='#333333',lw=.9,ls='--')
        ax.errorbar(mid,np.arange(count),xerr=[mid-lo,hi-mid],fmt='o',color=color,
                    markersize=4.4,elinewidth=1.3,capsize=0,zorder=3)
        ax.set_yticks(np.arange(count),[PARAMETER_LABELS.get(p,p.replace('_',' ')) for p in selected.parameter])
        ax.tick_params(axis='y',length=0)
        ax.set_title(title,loc='left',pad=8)
        letter(ax,'AB'[i],-.10)
        clean(ax)
    axes[0].set_xlim(-4.15,3.70)
    axes[1].set_xlabel('Difference from prior mean (prior SD)',labelpad=5)
    fig.subplots_adjust(left=.44,right=.985,bottom=.10,top=.94,hspace=.43)
    save(fig,output)


def draw_baseline(record,output,features):
    nrows=len(features)//2
    fig,axes=plt.subplots(nrows,2,figsize=(7.2,5.8 if nrows==3 else 7.7))
    for i,(ax,(key,title,scale)) in enumerate(zip(axes.flat,features)):
        source=record['baseline_patient_quantiles'][key]
        a=np.array([[source[q][field] for q in ['q10','median','q90']]
                    for field in ['posterior_q05','posterior_median','posterior_q95']])
        if not np.isfinite(a).all() or np.any(np.diff(a,axis=0)<0):raise ValueError('Invalid baseline interval')
        ax.errorbar(a[1],[2,1,0],xerr=[a[1]-a[0],a[2]-a[1]],fmt='o',color=BLUE,
                    markersize=4.3,elinewidth=1.3,capsize=0,zorder=3)
        ax.set_yticks([2,1,0],['10th','Median','90th'])
        ax.tick_params(axis='y',length=0)
        ax.set_ylim(-.45,2.45)
        if scale=='log':ax.set_xscale('log')
        if scale=='percent':ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=1 if key=='Progenitor-exhausted CD8' else 0))
        ax.set_title(title,loc='left',pad=7,fontsize=10.5)
        letter(ax,'ABCDEFGH'[i],-.14)
        clean(ax)
        ax.tick_params(axis='x',labelsize=9.5)
    fig.subplots_adjust(left=.12,right=.98,bottom=.065,top=.94,hspace=.80,wspace=.43)
    save(fig,output)


def draw_external(external,output):
    fig=plt.figure(figsize=(7.2,6.5))
    scatter_axes=[fig.add_axes([left,.65,.33,.27]) for left in [.14,.64]]
    observed=external['observed_log'];simulated=np.log10(external['representative_cohort'][:,:2])
    pooled=np.vstack([observed,simulated])
    xlim=np.quantile(pooled[:,0],[.005,.995])+[-.08,.08]
    ylim=np.quantile(pooled[:,1],[.005,.995])+[-.08,.08]
    for i,(ax,points,title,color) in enumerate(zip(scatter_axes,[observed,simulated],
                    ['Observed cohort','Simulated cohort'],[BLUE,ORANGE])):
        ax.scatter(points[:,0],points[:,1],s=8,alpha=.42,color=color)
        ax.set(xlim=xlim,ylim=ylim)
        ax.set_xlabel(r'$\log_{10}$ CD8 cells/mm$^2$',labelpad=4)
        ax.set_ylabel(r'$\log_{10}$ '+('CD163' if i==0 else 'M2')+r' cells/mm$^2$',labelpad=3)
        ax.set_title(title,loc='left',pad=7)
        ax.text(.04,.94,f'r = {np.corrcoef(points.T)[0,1]:.2f}',transform=ax.transAxes,
                va='top',fontsize=10,bbox=dict(facecolor='white',edgecolor='none',pad=1))
        letter(ax,'AB'[i],-.18)
        clean(ax,'both')
    ax=fig.add_axes([.20,.18,.77,.30])
    y=np.arange(6)[::-1]
    density=np.quantile(external['posterior_density'],[.05,.5,.95],axis=0)
    total=np.quantile(external['posterior_total_tam'],[.05,.5,.95],axis=0)
    ax.errorbar(density[1],y,xerr=[density[1]-density[0],density[2]-density[1]],fmt='o',
                color=BLUE,markersize=4.3,elinewidth=1.3,zorder=3)
    ax.errorbar(total[1],y[3:]-.16,xerr=[total[1]-total[0],total[2]-total[1]],fmt='o',
                color=ORANGE,markersize=4.3,elinewidth=1.3,zorder=3)
    ax.plot(external['observed_density'],y+.13,'D',color='#222222',markersize=4,zorder=4)
    ax.set_xscale('log')
    ax.set_yticks(y,['CD8 mean','CD8 SD','CD8 median','CD163 Q1','CD163 median','CD163 Q3'])
    ax.tick_params(axis='y',length=0)
    ax.set_xlabel(r'Cell density (cells/mm$^2$)',labelpad=5)
    ax.set_title('Observed and predicted densities',loc='left',pad=7)
    letter(ax,'C',-.14)
    clean(ax)
    ax.legend(handles=[Line2D([],[],marker='D',color='#222222',ls='none',label='Observed'),
                       Line2D([],[],marker='o',color=BLUE,label='Model CD8/M2'),
                       Line2D([],[],marker='o',color=ORANGE,label='Model total TAM')],
              ncol=3,frameon=False,loc='upper left',bbox_to_anchor=(0,-.35),
              fontsize=10.5,handlelength=1.1,columnspacing=1,borderaxespad=0)
    save(fig,output)


def outlier_table(rows,path):
    names={23:'VEGF concentration',7:'Progenitor-exhausted CD8 fraction',0:'IL-6 concentration',
           16:'CCL2 concentration',8:'CD8/Treg ratio',2:'CD8 density',5:'CD8 fraction',12:'Collagen fraction'}
    studies={'delitto2015_milieu':'Delitto 2015','freed_pastor2021_cd8_tpex':'Freed-Pastor 2021',
             'ghassemzadeh2017':'Ghassemzadeh 2017','golesworthy2022_hrd':'Golesworthy 2022',
             'jansen2021_dog1_neg':'Jansen 2021','li2022_baseline':'Li 2022','xu2017_mpm':'Xu 2017'}
    lines=[r'\begin{table}[htbp]',r'\centering',r'\color{ChaseRevisionBlue}',
           r'\caption{\chaserevision{Calibration statistics outside their 90\% posterior-predictive intervals. The index matches the calibration-statistic axis in the main-text fit assessment. All nine belong to diagnosis-time cohorts. The observed percentile locates the reported statistic in its predictive distribution, rather than describing a patient-level quantile. Values below 5\% indicate model overprediction and values above 95\% indicate model underprediction. SE, standard error; SD, standard deviation; IQR, interquartile range.}}',
           r'\label{tab:calibration-misses}',r'\footnotesize',r'\setlength{\tabcolsep}{4pt}',r'\renewcommand{\arraystretch}{1.2}',
           r'\begin{tabular}{@{}r>{\raggedright\arraybackslash}p{0.19\linewidth}>{\raggedright\arraybackslash}p{0.27\linewidth}>{\raggedright\arraybackslash}p{0.14\linewidth}>{\raggedleft\arraybackslash}p{0.19\linewidth}@{}}',
           r'\toprule',r'Index & Study & Measurement & Statistic & Observed percentile (\%) \\',r'\midrule']
    for index,row in enumerate(rows,1):
        if row['covered']:continue
        stat={'median':'Median','mean':'Mean','se':'SE','sd':'SD','iqr':'IQR'}.get(row['type'])
        if stat is None:stat=f'{100*float(row["q"]):g}th percentile'
        lines.append(f'{index} & {studies[row["cohort_id"]]} & {names[int(row["observable"])]} & {stat} & {row["observed_percentile"]:.2f} '+r'\\')
    lines.extend([r'\bottomrule',r'\end{tabular}',r'\end{table}'])
    path.write_text('\n'.join(lines)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-dir',type=Path,required=True)
    p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--font-family',default='Optima')
    args=p.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True)
    numbers=ROOT/'paper/numbers.json';record=json.loads(numbers.read_text())
    provenance=json.loads((args.data_dir/'provenance.json').read_text())
    if provenance['numbers_sha256']!=sha(numbers) or not provenance['verified']:
        raise ValueError('Plot cache does not match the current recorded result')
    if provenance['source_helpers_sha256']!=sha(ROOT/'paper/figures/build_posterior_results.py'):
        raise ValueError('Plotting-data reconstruction helpers changed')
    font=Path(font_manager.findfont(args.font_family,fallback_to_default=False))
    plt.rcParams.update({'font.family':args.font_family,'font.size':11,'axes.titlesize':11,
                         'axes.labelsize':11,'xtick.labelsize':10,'ytick.labelsize':10.5,
                         'axes.linewidth':.7,'pdf.fonttype':42,'svg.fonttype':'none',
                         'mathtext.fontset':'custom','mathtext.rm':args.font_family,
                         'mathtext.it':args.font_family+':italic','mathtext.bf':args.font_family+':bold'})
    ppc=json.loads((args.data_dir/'ppc_rows.json').read_text())
    if sum(r['covered'] for r in ppc)!=record['posterior_predictive_coverage_90pct']['overall']['covered']:
        raise ValueError('Coverage changed')
    learning_path=ROOT/'paper/tables/posterior_parameter_learning.csv'
    learning=pd.read_csv(learning_path)
    for kind in ['center','width']:
        score=learning[f'{kind}_shift'].abs()+learning[f'{kind}_contraction'].clip(lower=0)
        selected=learning.loc[score.sort_values(ascending=False,kind='stable').head(12).index].parameter.tolist()
        expected=[r['parameter'] for r in record['parameter_learning'][f'top_{kind}_updates']]
        if selected!=expected:raise ValueError('Parameter ranking differs from the recorded result')
    with np.load(args.data_dir/'external_plot_data.npz') as f:external={key:f[key] for key in f.files}
    draw_ppc(ppc,args.output_dir/'posterior_predictive_check')
    outlier_table(ppc,args.output_dir/'calibration_misses.tex')
    draw_learning(learning,args.output_dir/'parameter_learning',6)
    draw_learning(learning,args.output_dir/'parameter_learning_full',10)
    draw_baseline(record,args.output_dir/'baseline_heterogeneity',BASELINE)
    draw_baseline(record,args.output_dir/'baseline_heterogeneity_full',FULL_BASELINE)
    draw_external(external,args.output_dir/'external_sivakumar')
    manifest=dict(numbers_sha256=sha(numbers),learning_sha256=sha(learning_path),
                  ppc_cache_sha256=sha(args.data_dir/'ppc_rows.json'),
                  external_cache_sha256=sha(args.data_dir/'external_plot_data.npz'),
                  script_sha256=sha(Path(__file__)),font_family=args.font_family,font_sha256=sha(font),
                  main_learning_rows=6,full_learning_rows=10,
                  main_baseline_features=[r[0] for r in BASELINE])
    (args.output_dir/'figure_refresh_provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Refreshed main and full supporting figures from unchanged numerical records.')


if __name__=='__main__':main()
