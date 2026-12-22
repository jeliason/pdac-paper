"""Audit immune delivery and killing feedback without new simulations.

Separates exact entry factorization, conditional steady-pool reasoning, and
implemented feedback structure. Never infers a causal bottleneck from an
endpoint pool count or claims that antigen release proves renewed priming.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.experiments.treatment import treatment_followup as followup

KEYS=['population_id','sample_index','day']
FACTORS=('volume','central_pool','recruitment','access','vascular')


def steady_other_loss(death,peripheral_in_per_min,peripheral_out_per_day):
    """Eliminate the peripheral pool at steady state, retaining recycling.

    C' = S + qout P - (death + qin + ktum) C
    P' = qin C - (qout + death) P.
    Thus C_ss = S / (ktum + death*(1+qin/(qout+death))).
    qin is converted from /minute to /day. S is LN effector export, held fixed
    only in this conditional calculation. The dynamic model need not be steady.
    """
    return death*(1+1440*peripheral_in_per_min/(peripheral_out_per_day+death))


def conditional_pool_ratio(original_k,changed_k,other_loss):
    return (other_loss+original_k)/(other_loss+changed_k)


def get_rows(root,name):
    folder=root/f'results_{name}';endpoint=folder/'endpoints.csv';validated=folder/'validated_paired_effects.csv'
    valid=pd.read_csv(validated)[KEYS].drop_duplicates();frame=pd.read_csv(endpoint)
    if frame.duplicated(KEYS+['case','arm']).any():raise ValueError('duplicate endpoints')
    return frame.merge(valid,on=KEYS,validate='many_to_one'),{str(p):shared.sha256(p) for p in (endpoint,validated)}


def summaries(frame,keys,measures):
    rows=[]
    for names,g in frame.groupby(keys):
        if not isinstance(names,tuple):names=(names,)
        row=dict(zip(keys,names));row['n']=len(g)
        for measure in measures:
            a=g[measure].replace([np.inf,-np.inf],np.nan).dropna()
            row.update({measure+'__'+tag:float(a.quantile(q)) for tag,q in [('q10',.1),('median',.5),('q90',.9)]})
        rows.append(row)
    return pd.DataFrame(rows)


def delivery(root,theta,out):
    frame,hashes=get_rows(root,'stromal_v3');frame=frame[frame.case.isin(['original','production_50pct','cxcl12_tenth','combined_tenth'])].copy()
    rows=[];native_errors=[]
    for (pop,index,day,arm),g in frame.groupby(KEYS+['arm']):
        params={**followup.DEFAULTS,**theta.loc[index].to_dict()}
        original=g[g.case=='original']
        if len(original)!=1:raise ValueError('missing original')
        baseline=original.iloc[0];baseline_factors=None;values={}
        for r in g.itertuples():
            factors=dict(volume=r.tumor_volume_ml,central_pool=r.central_cd8,
                recruitment=r.cancer_cells**2/(r.cancer_cells**2+params['K_C2_recruit']),
                access=r.cd8_entry_access,vascular=r.vascular_access)
            predicted=1440*params['q_CD8_T_in']*np.prod(list(factors.values()))
            error=abs(predicted-r.cd8_entry_rate)/max(abs(r.cd8_entry_rate),1e-12);native_errors.append(error)
            if not all(value>0 for value in factors.values()):raise ValueError('positive entry factors required')
            values[r.case]=(r,factors)
            if r.case=='original':baseline_factors=factors
        loss=steady_other_loss(params['k_CD8_death'],params['q_CD8_P_in'],params['q_CD8_P_out'])
        base_k=baseline.cd8_entry_rate/baseline.central_cd8
        for case,(r,factors) in values.items():
            if r.snapshot_sha256!=baseline.snapshot_sha256:raise ValueError('different starting states')
            ratios={k:factors[k]/baseline_factors[k] for k in FACTORS}
            ratio=r.cd8_entry_rate/baseline.cd8_entry_rate
            if not np.isclose(np.prod(list(ratios.values())),ratio,rtol=1e-10,atol=1e-12):raise ValueError('paired entry identity failed')
            changed_k=r.cd8_entry_rate/r.central_cd8
            fixed_supply=conditional_pool_ratio(base_k,changed_k,loss)
            row=dict(population_id=pop,sample_index=index,day=day,arm=arm,case=case,entry_change_pct=100*(ratio-1),
                **{k+'_change_pct':100*(v-1) for k,v in ratios.items()},
                **{'log_'+k:np.log(v) for k,v in ratios.items()},
                log_entry=np.log(ratio),effective_entry_coefficient_day=changed_k,
                conditional_fixed_supply_pool_change_pct=100*(fixed_supply-1),
                conditional_implied_supply_change_pct=100*(ratios['central_pool']/fixed_supply-1),
                opened_without_greater_entry=bool(ratios['access']>1 and ratio<=1))
            if not np.isclose(sum(row['log_'+k] for k in FACTORS),row['log_entry'],rtol=1e-10,atol=1e-10):raise ValueError('log identity failed')
            rows.append(row)
    if max(native_errors)>1e-10:raise ValueError('native entry reconstruction failed')
    pairs=pd.DataFrame(rows);pairs.to_csv(out/'delivery_patient_factors.csv',index=False)
    measures=['entry_change_pct',*[k+'_change_pct' for k in FACTORS],
        'conditional_fixed_supply_pool_change_pct','conditional_implied_supply_change_pct']
    summary=summaries(pairs,['population_id','case','arm','day'],measures)
    fractions=pairs.groupby(['population_id','case','arm','day']).opened_without_greater_entry.mean().rename('fraction_opened_without_greater_entry').reset_index()
    summary=summary.merge(fractions,on=['population_id','case','arm','day']);summary.to_csv(out/'delivery_population_summary.csv',index=False)
    return hashes,dict(n_factorizations=len(rows),maximum_native_relative_error=max(native_errors)),summary


def source_audit(out):
    path=shared.MODEL/'cpp/qsp/ode/ODE_system.cpp';source=path.read_text();lines=source.splitlines()
    start=next(i for i,l in enumerate(lines) if l.startswith('int ODE_system::f('))
    end=next(i for i,l in enumerate(lines[start+1:],start+1) if l.startswith('int ODE_system::jac('))
    body=list(enumerate(lines[start:end],start+1))
    prefixes={name:'realtype '+name+' =' for name in ('AUX_VAR_R_Tcell','AUX_VAR_H_HMGB1','AUX_VAR_H_P1_spread','AUX_VAR_H_P1','AUX_VAR_H_CD4_help','AUX_VAR_N_aT')}
    prefixes.update({f'flux{n}':f'realtype ReactionFlux{n} =' for n in (45,46,48,49,52,53,64,65,66,67,73,74,76,81,86,96,98,99,100,102,105,250,254,257,259,262,263)})
    records={}
    for name,prefix in prefixes.items():
        hits=[(i,l.strip()) for i,l in body if l.strip().startswith(prefix)]
        if len(hits)!=1:raise ValueError('unexpected native pathway expression '+name)
        records[name]=dict(line=hits[0][0],expression=hits[0][1])
    gate=records['AUX_VAR_H_P1_spread']['expression']
    if 'SP_V_ID_P1_GVAX' not in gate or 'SP_V_T_P1' in gate:raise ValueError('vaccine gate implementation changed')
    death=records['AUX_VAR_R_Tcell']['expression']
    if not all(token in death for token in ('P_k_C1_death','AUX_VAR_k_C_Tcell_eff','P_k_M1_phago')):raise ValueError('total death definition changed')
    evidence=dict(source=str(path),source_sha256=shared.sha256(path),expressions=records,
        interpretation={
            'endogenous_loop':'Total cancer death -> tumor P0/P1 antigen release and algebraic HMGB1 response -> antigen processing/presentation and cDC maturation/migration -> LN T-cell activation/expansion -> circulating cells -> tumor entry and killing.',
            'death_signal':'R_Tcell includes natural death, CD8 killing and macrophage killing. It is not a CD8-only flux. HMGB1 is an instantaneous saturating gate rather than an explicit danger-molecule state.',
            'vaccine_gate':'H_P1_spread depends on injection-site P1_GVAX. It multiplies local vaccine-driven CD8 proliferation and clonal activation gain. Tumor death does not directly replenish this injection-site gate.',
            'maturation_limits':'HMGB1 and IL12 combine in an OR-like maturation gate, with IL10/TGFb suppression. Increased antigen input alone does not establish increased mature-DC delivery or priming.',
            'circulation':'Blood CD8 entry is a sink for the circulating pool. Peripheral exchange recycles cells, so peripheral trafficking is not a permanent cell loss. LN export supplies the blood compartment.'})
    (out/'native_pathway_evidence.json').write_text(json.dumps(evidence,indent=2)+'\n')
    return {str(path):shared.sha256(path)}


def feedback(root,theta,out):
    frame,hashes=get_rows(root,'posterior_v2');frame=frame[(frame.case=='original')&frame.arm.isin(['gvax','nivo'])].copy()
    for component in ('natural_death','cd8_killing','macrophage_killing'):
        if (frame['cumulative_'+component]<0).any():raise ValueError('negative death flux')
    frame['cumulative_total_death']=frame[['cumulative_'+k for k in ('natural_death','cd8_killing','macrophage_killing')]].sum(axis=1)
    a=frame[frame.arm=='nivo'].merge(frame[frame.arm=='gvax'],on=KEYS,suffixes=('_nivo','_gvax'),validate='one_to_one')
    rows=[]
    for r in a.itertuples():
        if r.snapshot_sha256_nivo!=r.snapshot_sha256_gvax:raise ValueError('different diagnosis states')
        params={**followup.DEFAULTS,**theta.loc[r.sample_index].to_dict()}
        ratio=r.cumulative_total_death_nivo/r.cumulative_total_death_gvax
        row=dict(population_id=r.population_id,sample_index=r.sample_index,day=r.day,
            tumor_antigen_release_change_pct=100*(ratio-1),
            cumulative_cd8_killing_change_pct=100*(r.cumulative_cd8_killing_nivo/r.cumulative_cd8_killing_gvax-1))
        for arm in ('gvax','nivo'):
            natural=params['k_C1_death']*getattr(r,'cancer_cells_'+arm)
            # A lower bound on H_HMGB1 from natural death alone. Additional
            # nonnegative killing can only raise the actual gate.
            row['danger_gate_natural_death_lower_bound_'+arm]=natural/(natural+params['HMGB1_50'])
        rows.append(row)
    pairs=pd.DataFrame(rows);pairs.to_csv(out/'feedback_patient_summary.csv',index=False)
    summary=summaries(pairs,['population_id','day'],[c for c in pairs if c not in KEYS]);summary.to_csv(out/'feedback_population_summary.csv',index=False)
    return hashes,summary


def write_review(delivery_summary,feedback_summary,checks,out):
    lines=['# Local investigations: immune delivery and killing feedback','',
        'Read-only postprocessing and source audit of the completed eight-population confirmation experiments. No new simulations. All numerical comparisons use validated patient subsets.','',
        '## Opening access and delivering cells','',
        'The entry flux factors exactly into tumor volume, circulating CD8 count, cancer-dependent recruitment, CXCL12 access and vascular access. Factor products and log sums are checked within each patient.','',
        '| Population | Day | Access change % | Circulating CD8 change % | Entry change % | Fraction opened without greater entry |',
        '| --- | --- | ---: | ---: | ---: | ---: |']
    selected=delivery_summary[(delivery_summary.case=='cxcl12_tenth')&(delivery_summary.arm=='gvax')]
    for r in selected.itertuples():lines.append(f'| {r.population_id} | {r.day} | {r.access_change_pct__median:+.2f} | {r.central_pool_change_pct__median:+.2f} | {r.entry_change_pct__median:+.2f} | {r.fraction_opened_without_greater_entry:.2f} |')
    lines+=['','Blood CD8 counts are a stock, while tumor entry is a flow. The model explicitly removes cells from blood when they enter the tumor. A lower blood pool therefore need not mean lower production. Peripheral trafficking recycles cells.','',
        'A conditional steady-state calculation holds LN effector export fixed and balances the blood/peripheral pools. It illustrates how increased uptake can lower the blood pool while entry approaches a supply ceiling. The full trajectories have not been shown to satisfy this steady-state assumption. Its inferred supply is not a measured priming flux.','',
        '## Cancer killing and immune feedback','',
        'The endogenous antigen-release and danger-feedback routes are implemented. R_Tcell includes natural cancer death, CD8 killing and macrophage killing. With fixed antigen yield and clone factors, the percentage change in cumulative tumor antigen release equals the percentage change in cumulative total cancer death.','',
        '| Population | Day | Tumor antigen release change with nivolumab % | Natural-death-only danger-gate lower bound, GVAX |','| --- | --- | ---: | ---: |']
    for r in feedback_summary.itertuples():lines.append(f'| {r.population_id} | {r.day} | {r.tumor_antigen_release_change_pct__median:+.2f} | {r.danger_gate_natural_death_lower_bound_gvax__median:.3f} |')
    lines+=['','The gate named H_P1_spread is driven by vaccine injection-site antigen. Tumor killing does not directly replenish this gate. The separate endogenous antigen-processing, presentation and DC routes can still feed T-cell priming.','',
        'The natural-death calculation is a lower bound on the endpoint danger gate, not an estimate of its full activity or its time average. The exact total-death integrals demonstrate extra antigen input. They do not establish that the downstream loop amplifies or sustains the response.','',
        '## What the current saved outputs cannot answer','',
        '- Whether LN effector export falls or blood/peripheral redistribution explains the pool adjustment along the trajectory.',
        '- Whether mature-DC migration, antigen presentation, CD4 help or IL2 limits additional priming.',
        '- Whether the endogenous feedback loop causes sustained cancer control. That requires the relevant full-state trajectories and, for causality, a targeted feedback interruption.',
        '', 'A later targeted extraction can use the pinned original states and inputs to recover blood/peripheral/LN counts, priming and DC fluxes, presentation gates and IL2. Keep it separate from the running production analyses. Do not change the model or infer loop gain from endpoint ratios.',
        '',f"Entry factorizations checked: {checks['n_factorizations']}. Maximum native reconstruction error: {checks['maximum_native_relative_error']:.3g}.",'']
    (out/'REVIEW.md').write_text('\n'.join(lines))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--confirmation-root',type=Path,default=shared.ROOT/'paper/analysis/confirmation');p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True)
    theta_path=shared.ROOT/'artifacts/exact_treatment_pool/theta.csv';theta=pd.read_csv(theta_path).set_index('sample_index')
    hashes,checks,d=delivery(args.confirmation_root,theta,args.output_dir)
    more,f=feedback(args.confirmation_root,theta,args.output_dir);hashes.update(more);hashes.update(source_audit(args.output_dir))
    hashes[str(theta_path)]=shared.sha256(theta_path)
    hashes[str(Path(__file__))]=shared.sha256(Path(__file__))
    manifest=dict(scope='Completed eight-population read-only pathway audits',input_source_sha256=hashes,entry_checks=checks,
        conditional_steady_state_is_not_causal_or_measured_supply=True,full_DC_priming_loop_not_quantified=True)
    (args.output_dir/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');write_review(d,f,checks,args.output_dir)
    print(json.dumps(checks,indent=2))


if __name__=='__main__':main()
