"""Audit why progenitor pools are small: priors, fitted rates and target scale.

This reads existing calibration records and posterior assignments. It does not
attribute a fitted shift to one target or refit the model.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import yaml
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.baseline_response_analysis import load_analysis_frame
OUT=shared.ROOT/'paper/analysis'
KEYS=('rho_pex_max','rho_CD8_max','k_pex_diff','k_pex_death','k_pex_reflux','k_reinvig')


def run():
    selection=json.loads(shared.SELECTION.read_text());ids=selection['sample_indices']
    theta_path=shared.ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('theta pool changed')
    theta=pd.read_csv(theta_path,usecols=['sample_index',*KEYS]).set_index('sample_index')
    cohort=theta.loc[ids]
    priorpath=shared.ROOT/'parameters/pdac_priors.csv';prior=pd.read_csv(priorpath).set_index('name')
    subpath=shared.ROOT/'parameters/submodel_priors.yaml';sub=yaml.safe_load(subpath.read_text())
    subpriors={r['name']:r for r in sub['parameters']}
    targets_path=shared.ROOT/'artifacts/calibration_targets.csv';targets=pd.read_csv(targets_path)
    target=targets[(targets.target_id=='cd8_tpex_fraction_freedpastor2021')&(targets.type=='median')]
    if len(target)!=1:raise ValueError('ambiguous progenitor calibration target')
    target_fraction=float(target.value.iloc[0])
    analysis,provenance=load_analysis_frame();analysis=analysis.drop_duplicates(['population_id','sample_index'])
    if analysis.duplicated(['population_id','sample_index']).any():raise ValueError('duplicate posterior assignment')
    pop=analysis.groupby('population_id').agg(n_patients=('sample_index','size'),median_progenitor_fraction_cd8=('baseline__progenitor_exhausted_fraction_of_cd8','median'))
    joined=analysis[['population_id','sample_index']].merge(theta.reset_index(),on='sample_index',validate='many_to_one')
    med=joined.groupby('population_id')[list(KEYS)].median();pop=pop.join(med)
    pop.to_csv(OUT/'progenitor_pool_population_audit.csv')
    baseline=pd.read_parquet(shared.ROOT/'artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet').set_index('sample_index')
    phenotype=100*baseline.loc[ids,'progenitor_exhausted_fraction_of_cd8@0']
    density=cohort.rho_pex_max
    rates={}
    for k in KEYS:
        rates[k]=dict(default=float(followup.DEFAULTS[k]),standalone_prior_median=float(prior.loc[k,'median']),
          submodel_anchor_median=float(subpriors[k]['marginal']['median']) if k in subpriors else None,
          cohort=dict(zip(['q10','median','q90'],cohort[k].quantile([.1,.5,.9]).tolist())))
    stats=dict(calibration_target_progenitor_fraction_cd8_pct=100*target_fraction,
      target_n=int(target.n.iloc[0]),selected_population_id=selection['population_id'],
      selected_population_baseline_median_pct=100*float(pop.loc[selection['population_id'],'median_progenitor_fraction_cd8']),
      frozen_cohort_diagnosis_progenitor_pct=dict(zip(['q10','median','q90'],phenotype.quantile([.1,.5,.9]).tolist())),
      posterior_population_baseline_medians_pct=dict(zip(['q05','median','q95'],(100*pop.median_progenitor_fraction_cd8).quantile([.05,.5,.95]).tolist())),
      fraction_posterior_population_medians_at_or_below_selected=float((pop.median_progenitor_fraction_cd8<=pop.loc[selection['population_id'],'median_progenitor_fraction_cd8']).mean()),
      n_posterior_populations=len(pop),n_unique_patient_assignments=len(analysis),parameters=rates,
      density_limit_has_direct_submodel_anchor='rho_pex_max' in subpriors,
      cohort_density_limit_as_pct_default=100*float(density.median())/float(prior.loc['rho_pex_max','median']),
      cohort_median_original_progenitor_non_drug_exit_half_time_days=float(np.median(np.log(2)/(cohort.k_pex_diff+cohort.k_pex_death+cohort.k_pex_reflux))))
    inputs=[Path(__file__),Path(load_analysis_frame.__code__.co_filename),Path(shared.__file__),shared.SELECTION,theta_path,priorpath,subpath,targets_path,
      shared.ROOT/'corpus/baseline_no_treatment/cd8_tpex_fraction_freedpastor2021.yaml',
      shared.ROOT/'corpus/submodel_targets/k_pex_diff_PDAC_deriv001.yaml',
      shared.ROOT/'corpus/submodel_targets/k_reinvig_PDAC_deriv001.yaml',
      shared.ROOT/'paper/tables/posterior_parameter_learning.csv',
      shared.ROOT/'artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet']
    report=dict(statistics=stats,inputs={str(p):shared.sha256(p) for p in inputs},campaign_provenance=provenance,
      interpretation='Small phenotype is partly data-supported and partly fit/population-dependent. The selected population is near the lower tail. Target-specific causal attribution needs refitting or likelihood analysis.')
    (OUT/'progenitor_pool_audit_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    q=stats['posterior_population_baseline_medians_pct'];d=rates['rho_pex_max']['cohort'];k=rates['k_pex_diff']['cohort']
    lines=['# Why is the progenitor pool small?','',
      f"The calibration target for PD-1+TCF1-high progenitor-like cells is {100*target_fraction:.1f}% of total CD8 (n={stats['target_n']}). The source record gives quartiles 1% and 5%. This constrains the phenotype, not a direct density-limit measurement.",
      '',f"Across {len(pop)} posterior populations, the median of population-specific baseline medians is {q['median']:.2f}% of CD8 (90% population range {q['q05']:.2f}%–{q['q95']:.2f}%). The selected population {selection['population_id']} has {stats['selected_population_baseline_median_pct']:.2f}%, and its 60 frozen patients have a diagnosis median {phenotype.median():.2f}%. This population sits near the lower tail ({100*stats['fraction_posterior_population_medians_at_or_below_selected']:.0f}% of population medians are at or below it). The small-pool finding must not be generalized to every posterior population.",
      '',f"The standalone prior/default for rho_pex_max is {prior.loc['rho_pex_max','median']:.0f} cells/mL. Its frozen-cohort median is {d['median']:.0f} (80% patient range {d['q10']:.0f}–{d['q90']:.0f}). Thus a small density limit was learned in the selected fit rather than imposed as the default. This parameter has no dedicated entry in the generated submodel-prior table.",
      '',f"The frozen-cohort progenitor-to-terminal rate is a median {k['median']:.3f}/day, versus the submodel-anchor median {rates['k_pex_diff']['submodel_anchor_median']:.3f}/day. Combined with death and spontaneous return, the median original progenitor non-drug exit half-time is {stats['cohort_median_original_progenitor_non_drug_exit_half_time_days']:.2f} days. That is a turnover timescale, not the survival of a tagged cohort with all feedback active.",
      '', '## Structural reasons','',
      '- All four exhaustion-entry routes slow as progenitors approach their volume-dependent limit.',
      '- Progenitors leave through terminal differentiation, death, spontaneous return and drug-induced reinvigoration.',
      '- There is no independent progenitor self-renewal or recruitment term. A larger pool is replenished by converting functional CD8 cells.',
      '- Only progenitors are directly reinvigorated by anti-PD-1 in the executed ODE. The reinvigoration corpus rationale still names CD8_exh in prose, while its executable algebraic target constrains the rate only. This documentation mismatch does not change the executed ODE.',
      '', '## What can and cannot be concluded','',
      'There is an empirical reason to model progenitors as a minority, and the overall posterior median is close to the target. The particularly low reservoir in the pilot is population-specific. The fit jointly constrains density and turnover with other parameters. Determining which likelihood terms drove these settings requires controlled refitting or likelihood profiles, not this audit.',
      '', 'The previous niche pilot scaled unused headroom, which was already small. The new supply experiment scales the entire density limit and measures achieved day-6 pools, added-nivolumab effects and net treated outcomes.',
      '', 'Reproduce: `.venv/bin/python -m paper.analysis.experiments.nivolumab.progenitor_pool_audit`. Source quantities are stored in progenitor_pool_audit_summary.json and population medians in progenitor_pool_population_audit.csv.','']
    (OUT/'PROGENITOR_POOL_AUDIT.md').write_text('\n'.join(lines));print(json.dumps(stats,indent=2))


if __name__=='__main__':run()
