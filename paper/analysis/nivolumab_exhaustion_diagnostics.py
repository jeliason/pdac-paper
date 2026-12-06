"""Audit nivolumab exhaustion readouts, patient distributions and pathway engagement.

Population summaries reuse the released exact-QSP reductions. Mechanism checks
rerun the frozen 60-patient subset with the pinned binary, preserving the same
initial diagnosis state for both arms through the fused simulator interface.
"""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / 'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME', str(ROOT / 'tmp/cache'))
from paper.analysis.baseline_response_analysis import load_analysis_frame
from paper.figures.exact_treatment_analysis import ARM_SCENARIOS
from paper.analysis.native import run_pex_counterfactuals as shared
from qsp_hpc.cpp.batch_runner import CppBatchRunner, FusedScenarioSpec

OUT = Path(__file__).resolve().parent
DATA = ROOT / 'tmp/nivolumab_exhaustion'
SCENARIOS = {'gvax': shared.MODEL / 'scenarios/gvax_neoadjuvant_zheng2022.yaml',
             'nivo': OUT / 'scenarios/gvax_nivo_exact_day21.yaml'}
FEATURES = {
    'exhausted_fraction_all_cells': 'Combined exhausted / all cells',
    'exhausted_fraction_of_cd8': 'Combined exhausted / CD8',
    'progenitor_fraction_of_cd8': 'Progenitor exhausted / CD8',
    'terminal_fraction_of_cd8': 'Terminal exhausted / CD8',
    'cd8_fraction_all_cells': 'Total CD8 / all cells',
}


def quantiles(x, qs=(.05, .5, .95)):
    x = np.asarray(x, float)
    if not np.isfinite(x).all():
        raise ValueError('nonfinite diagnostic values')
    return dict(zip(('lower', 'median', 'upper'), np.quantile(x, qs).tolist()))


def population_diagnostics(frame):
    frame = frame.copy()
    for arm in SCENARIOS:
        frame[f'exhausted_fraction_all_cells__{arm}'] = frame[f'exhausted_cd8_fraction__{arm}']
        frame[f'progenitor_fraction_of_cd8__{arm}'] = frame[f'progenitor_exhausted_fraction_of_cd8__{arm}']
        frame[f'terminal_fraction_of_cd8__{arm}'] = frame[f'terminally_exhausted_fraction_of_cd8__{arm}']
        frame[f'exhausted_fraction_of_cd8__{arm}'] = frame[f'progenitor_fraction_of_cd8__{arm}'] + frame[f'terminal_fraction_of_cd8__{arm}']
        frame[f'cd8_fraction_all_cells__{arm}'] = frame[f'cd8_fraction__{arm}']
        if not np.allclose(frame[f'exhausted_fraction_of_cd8__{arm}'] * frame[f'cd8_fraction__{arm}'], frame[f'exhausted_cd8_fraction__{arm}'], rtol=1e-8, atol=1e-12):
            raise ValueError('combined exhaustion observable does not equal P + X')
    rows = []
    for deduplicated in (False, True):
        subset = frame.drop_duplicates(['population_id', 'sample_index']) if deduplicated else frame
        for population_id, group in subset.groupby('population_id'):
            for feature in FEATURES:
                a, b = (group[f'{feature}__{arm}'].to_numpy(float) for arm in SCENARIOS)
                if (a <= 0).any() or (b <= 0).any():
                    raise ValueError('positive paired endpoints required')
                ratio = b / a
                rows.append({'population_id': population_id, 'feature': feature,
                             'deduplicated': deduplicated, 'n_patients': len(group),
                             'median_gvax': float(np.median(a)), 'median_nivo': float(np.median(b)),
                             'median_log2_ratio': float(np.median(np.log2(ratio))),
                             'patient_q10_log2_ratio': float(np.quantile(np.log2(ratio), .1)),
                             'patient_q90_log2_ratio': float(np.quantile(np.log2(ratio), .9)),
                             'median_difference': float(np.median(b-a)),
                             'fraction_any_decrease': float(np.mean(ratio < 1)),
                             'fraction_decrease_at_least_10pct': float(np.mean(ratio <= .9)),
                             'fraction_decrease_at_least_20pct': float(np.mean(ratio <= .8)),
                             'fraction_increase_at_least_20pct': float(np.mean(ratio >= 1.2))})
    return pd.DataFrame(rows)


def run_subset(selection, workers):
    theta_path = ROOT / 'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(shared.BINARY) != selection['qsp_sim_sha256'] or shared.sha256(theta_path) != selection['theta_pool_sha256']:
        raise ValueError('binary or parameter pool differs from frozen selection')
    original_scenario = shared.MODEL / 'scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml'
    original_config = yaml.safe_load(original_scenario.read_text())
    diagnostic_config = yaml.safe_load(SCENARIOS['nivo'].read_text())
    original_config['sim_config']['stop_time'] = 21
    if original_config != diagnostic_config:
        raise ValueError('exact-day21 scenario changes more than stop_time')
    manifest = {'original_nivo_scenario_sha256':shared.sha256(original_scenario), 'binary_sha256': shared.sha256(shared.BINARY), 'theta_sha256': shared.sha256(theta_path),
                'selection_sha256': shared.sha256(shared.SELECTION),
                'template_sha256': shared.sha256(shared.TEMPLATE), 'healthy_sha256': shared.sha256(shared.HEALTHY),
                'drugs_sha256': shared.sha256(shared.DRUGS),
                'scenarios': {a: shared.sha256(p) for a,p in SCENARIOS.items()},
                'duration_days': 21, 'cadence_hours': 12}
    DATA.mkdir(parents=True, exist_ok=True)
    manifest_path = DATA / 'run_inputs.json'
    if manifest_path.exists() and json.loads(manifest_path.read_text()) == manifest and all((DATA/f'{arm}.parquet').exists() for arm in SCENARIOS):
        return manifest
    theta = pd.read_csv(theta_path).set_index('sample_index').loc[selection['sample_indices']]
    runner = CppBatchRunner(binary_path=shared.BINARY, template_path=shared.TEMPLATE,
                           healthy_state_yaml=shared.HEALTHY, default_timeout_s=180)
    results = runner.run_fused(theta_matrix=theta.to_numpy(float), param_names=theta.columns.tolist(),
                              t_end_days=21, min_cadence_hours=12,
                              scenarios=[FusedScenarioSpec(name=arm, output_path=DATA/f'{arm}.parquet',
                                         scenario_yaml=path, drug_metadata_yaml=shared.DRUGS) for arm,path in SCENARIOS.items()],
                              sample_indices=theta.index.to_numpy(np.int64), workdir=DATA/'runs',
                              max_workers=workers, per_sim_timeout_s=180)
    if any(result.n_failed for result in results):
        raise ValueError('subset trajectory runs failed')
    manifest_path.write_text(json.dumps(manifest, indent=2)+'\n')
    return manifest


def mechanism_diagnostics(selection):
    from paper.figures.longitudinal_biomarker.build_trajectories import row_endpoints
    frames = {arm: pd.read_parquet(DATA/f'{arm}.parquet').set_index('sample_index') for arm in SCENARIOS}
    rows, baseline_checks, reproduction = [], [], []
    timing_audit = []
    for arm, frame in frames.items():
        if set(frame.index) != set(selection['sample_indices']) or not (frame.status == 0).all():
            raise ValueError('subset identities or completion failed')
        released = pd.read_parquet(ROOT/f'artifacts/exact_treatment_reduced/exact_{ARM_SCENARIOS[arm]}.parquet').set_index('sample_index')
        for sample_index, row in frame.iterrows():
            other = frames['gvax'].loc[sample_index]
            baseline_checks.append(all(np.asarray(row[name])[0] == np.asarray(other[name])[0] for name in shared.observables.STATES))
            t = np.asarray(row.time, float)
            get = lambda key: np.asarray(row[key], float)
            par = lambda key: float(row[f'param:{key}']) if f'param:{key}' in row else float(shared.ParamXMLRenderer(shared.TEMPLATE).defaults[key])
            endpoints = row_endpoints(row)
            nearest = int(np.argmin(abs(t-21)))
            for key, source in [('cd8_fraction', 'cd8_fraction@21'), ('exhausted_fraction', 'exhausted_cd8_fraction@21')]:
                expected = released.loc[sample_index, source]
                error = abs(endpoints[key][nearest]-expected)/max(abs(expected),1e-12)
                timing_audit.append({'sample_index':int(sample_index), 'arm':arm, 'endpoint':key, 'local_day':float(t[nearest]), 'released':float(expected), 'local':float(endpoints[key][nearest]), 'relative_difference':float(error)})
                if arm == 'gvax':
                    reproduction.append(error)
            e,p,x,c,v = (get(key) for key in ('V_T.CD8','V_T.CD8_pex','V_T.CD8_exh','C_total','V_T'))
            h,phi = get('H_PD1_C1'),get('phi_aPD1_C1')
            gate = 1-p/(par('rho_pex_max')*v+1)
            fluxes = {'antigen_inflow':par('k_CD8_basal_exh')*e*c/(c+par('K_C_exh')+1)*(1-h)*gate,
                      'pd1_inflow':par('k_C_CD8_exh')*e*c/(c+e+1)*h*gate,
                      'treg_inflow':par('k_Treg_CD8_exh')*e*get('Tregs_')/(e+get('Tregs_')+1)*gate*get('H_IL10_Treg'),
                      'stiffness_inflow':par('k_stiff_CD8_exh')*e*get('H_stiff_Texh')*gate,
                      'reinvigoration':par('k_reinvig')*p*phi}
            integration_grid = np.r_[6., t[(t > 6) & (t < 21)], 21.]
            day21 = lambda values: float(np.interp(21, t, values))
            integral = lambda values: float(np.trapezoid(np.interp(integration_grid,t,values),integration_grid))
            r = {'sample_index': int(sample_index), 'arm': arm,
                 'occupancy_day21': day21(phi), 'pd1_gate_day21':day21(h),
                 'mean_occupancy_day6_21':integral(phi)/15,
                 'mean_pd1_gate_day6_21':integral(h)/15,
                 'progenitor_share_of_exhausted_day21':day21(p)/day21(p+x),
                 'functional_cd8_day21':day21(e),'progenitor_cd8_day21':day21(p),'terminal_cd8_day21':day21(x)}
            for key,values in fluxes.items():
                r[f'integrated_{key}_cells_day6_21'] = integral(values)
            total_inflow = sum(r[f'integrated_{key}_cells_day6_21'] for key in ('antigen_inflow','pd1_inflow','treg_inflow','stiffness_inflow'))
            for key in ('antigen','pd1','treg','stiffness'):
                r[f'{key}_inflow_share'] = r[f'integrated_{key}_inflow_cells_day6_21']/total_inflow
            rows.append(r)
    if not all(baseline_checks) or max(reproduction) > 1e-3:
        raise ValueError(f'baseline matching or released-endpoint reproduction failed: {max(reproduction)}')
    pd.DataFrame(timing_audit).to_csv(OUT/'nivolumab_exhaustion_timing_audit.csv',index=False)
    return pd.DataFrame(rows), {'identical_baseline_species':True,'maximum_gvax_endpoint_relative_error':max(reproduction),
                                'n_gvax_endpoint_checks':len(reproduction),
                                'nivo_timing_audit':'Exact-day21 versus released nearest-time endpoints reported separately; not required to match pointwise',
                                'maximum_nivo_exact_vs_released_relative_difference':max(r['relative_difference'] for r in timing_audit if r['arm']=='nivo'), 'n_successful_branches':sum(len(f) for f in frames.values()),
                                'flux_integration':'trapezoidal integration of reconstructed native-unit fluxes over saved day 6-21 rows; descriptive approximations'}


def source_audit():
    records = {}
    for arm, folder in [('gvax','gvax_neoadjuvant'),('nivo','gvax_nivo_neoadjuvant')]:
        path = ROOT/f'corpus/{folder}/cd8exh_pct_nonLA_{"gvax" if arm == "gvax" else "gvax_nivo"}_d21_PDAC_deriv001.yaml'
        record = yaml.safe_load(path.read_text())
        records[arm] = {'path':str(path.relative_to(ROOT)), 'sha256':shared.sha256(path),
                        'median':record['empirical_data']['median'][0],
                        'ci95':record['empirical_data']['ci95'][0],
                        'observable_code':record['observable']['code'],
                        'prose_mapping':record['observable']['mapping_rationale']}
    return records


def write_review_and_plot(report, population, subset):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':11,
                         'axes.spines.top':False,'axes.spines.right':False})
    fig, axes = plt.subplots(1,2,figsize=(12,4.5),constrained_layout=True)
    main = {r['feature']:r for r in report['population_summaries'] if not r['deduplicated']}
    for y,feature in enumerate(FEATURES):
        q=main[feature]['median_log2_ratio']
        axes[0].errorbar(q['median'],y,xerr=[[q['median']-q['lower']],[q['upper']-q['median']]],fmt='o',capsize=3,color='#2166C1')
    axes[0].set_yticks(range(len(FEATURES)),list(FEATURES.values()))
    axes[0].invert_yaxis(); axes[0].axvline(0,ls='--',color='#777777',lw=.8)
    axes[0].set_xlabel('Within-population median added-nivolumab log2 contrast\nMedian and 90% range across 100 populations')
    axes[0].set_title('A  Modeled day-21 cell-state changes',loc='left',fontsize=12)
    for offset,(arm,label,color) in zip((-.13,.13),[('gvax','GVAX + Cy','#C46B20'),('nivo','Added nivolumab','#2166C1')]):
        group=subset[subset.arm==arm]
        for y,key in enumerate(('antigen','pd1','treg','stiffness')):
            q=quantiles(group[f'{key}_inflow_share']*100,(.1,.5,.9))
            axes[1].errorbar(q['median'],y+offset,xerr=[[q['median']-q['lower']],[q['upper']-q['median']]],fmt='o',color=color,capsize=3,label=label if y==0 else None)
    axes[1].set_yticks(range(4),['Chronic antigen','PD-1 contact','Treg / IL-10','Stiffness'])
    axes[1].invert_yaxis();axes[1].set_xlim(-2,102)
    axes[1].set_xlabel('Share of integrated progenitor inflow (%)\nMedian and 80% range in the 60-patient subset')
    axes[1].set_title('B  Routes into modeled exhaustion',loc='left',fontsize=12)
    axes[1].legend(frameon=False,fontsize=9,loc='center right')
    fig.savefig(OUT/'nivolumab_exhaustion_diagnostics.png',dpi=200,bbox_inches='tight');plt.close(fig)
    lines=['# Nivolumab exhaustion investigation', '',
           'Addresses Chase comment 17. Diagnostic review only; no calibration,',
           'model parameters, corpus targets, or manuscript text were changed.', '',
           '## Source comparison', '',
           'Primary source: https://pmc.ncbi.nlm.nih.gov/articles/PMC9669212/', '',
           '- Figure 2A reports fewer CD8+PD-1+ cells as a fraction of all cells',
           '  in lymphoid aggregates with added nivolumab.',
           '- The text describing Figures S4A-B reports a decrease specifically in',
           '  CD8+PD-1+EOMES- cells among total CD8 in LA. Panels F-G show the',
           '  same marker-defined decrease in non-LA tumor areas. This is not a general decrease',
           '  in all EOMES-positive or modeled exhausted cells.',
           '- The model has no lymphoid-aggregate spatial compartment or',
           '  PD-1/EOMES marker-resolved observation model.', '',
           'The existing calibration records instead label non-LA CD8+PD-1+',
           'fractions of all nucleated cells, citing S4D. Their stored medians',
           'are 0.57% (GVAX) and 1.095% (added nivolumab), an increase rather than',
           'the decrease described for the LA comparison. These are existing',
           'digitizations, not newly re-extracted patient measurements. Visual review',
           'of the publisher supplement (PDF page 11, caption page 12) confirms',
           'S4D is the post-treatment non-LA CD8+PD-1+ density panel. Thus the',
           'region and denominator match these calibration records. Source URL',
           'and PDF hash are recorded in nivolumab_source_audit.json.', '',
           'Both records execute (progenitor + terminal exhausted)/nucleated cells,',
           'but their prose describes terminal exhaustion alone. This discrepancy',
           'was documented; no target mapping was silently changed.', '',
           '## Population-wide diagnostic', '',
           '26,168 complete assignments in 100 posterior populations. Each',
           'population is summarized separately; ranges below are the central',
           '90% range across population-specific summaries. Duplicate-vector',
           'sensitivity estimates are retained in the CSV and JSON.', '',
           '| Readout | Median relative change, % (90% population range) | Patients with at least 20% decrease, % (90% population range) |',
           '| --- | --- | --- |']
    for feature in FEATURES:
        q=main[feature]['median_log2_ratio']; vals={k:100*(2**v-1) for k,v in q.items()}
        d=main[feature]['fraction_decrease_at_least_20pct']
        lines.append(f"| {FEATURES[feature]} | {vals['median']:+.2f} ({vals['lower']:+.2f}, {vals['upper']:+.2f}) | {100*d['median']:.2f} ({100*d['lower']:.2f}, {100*d['upper']:.2f}) |")
    lines += ['', '## Mechanistic diagnostic in the frozen 60 patients', '',
              'The two treatment arms share identical initial species. The exact-day21',
              'nivolumab diagnostic changes only the scenario stop time from 30 to 21',
              'days, verified by comparing the parsed scenario configurations.',
              'Pathway fluxes are reconstructed in native cell/day units from saved',
              'states, parameters, and exported gates and integrated from day 6 to 21.',
              'These are descriptive flux budgets, not pathway-ablation experiments.', '']
    for arm in SCENARIOS:
        ss=report['subset_summaries'][arm]
        lines += [f"- {arm}: day21 median antibody occupancy {100*ss['occupancy_day21']['median']:.3f}%, PD-1 gate {ss['pd1_gate_day21']['median']:.6g}.",
                  f"  Median inflow shares: antigen {100*ss['antigen_inflow_share']['median']:.2f}%, PD-1 {100*ss['pd1_inflow_share']['median']:.3f}%, stiffness {100*ss['stiffness_inflow_share']['median']:.2f}%.",
                  f"  Median progenitor share of exhausted cells {100*ss['progenitor_share_of_exhausted_day21']['median']:.2f}%."]
    audit=pd.read_csv(OUT/'nivolumab_exhaustion_timing_audit.csv').pivot(index='sample_index',columns=['endpoint','arm'])
    lines += ['', '## Timing audit', '',
              'Released endpoints use the saved solver row nearest day21; the',
              'nivolumab scenario runs to day30 and may lack a boundary at day21.',
              'The diagnostic explicitly ends at day21. Thus exact versus released',
              'nivolumab endpoints are audited, rather than required to match pointwise.',
              f"The maximum difference was {100*report['validation']['maximum_nivo_exact_vs_released_relative_difference']:.2f}%."]
    for endpoint in ('cd8_fraction','exhausted_fraction'):
        local=np.log2(audit['local'][endpoint]['nivo']/audit['local'][endpoint]['gvax'])
        released=np.log2(audit['released'][endpoint]['nivo']/audit['released'][endpoint]['gvax'])
        lines.append(f"- {endpoint}: median log2 effect exact day21 {np.median(local):+.5f}; released nearest-time {np.median(released):+.5f}.")
    lines += ['', '## Interpretation', '',
              'The model produces a small typical exhaustion decrease despite strong',
              'target engagement. Most entry into the progenitor state occurs through',
              'antigen and stiffness routes in this subset, while most exhausted cells',
              'are terminal and have no direct anti-PD1 reinvigoration route.',
              'The antigen term is multiplied by (1-H_PD1), so reducing the PD-1 gate',
              'also shifts antigen-associated influx toward that modeled route.',
              'Mechanistic compensation is an interpretation of these flux budgets,',
              'not an isolated causal contribution established by an intervention.', '',
              'The typical effect is already small within posterior populations;',
              'it is not simply erased by averaging opposing large patient effects.',
              'Some populations have appreciable tails. No prior-versus-posterior',
              'comparison or refit was performed, so this analysis does not establish',
              'whether calibration favors a weaker PD1 response than another fit.', '',
              'Next: clarify the marker/denominator distinction in the manuscript.',
              'A marker-resolved observation model or additional mechanistic tests',
              'would be needed to address the PD-1+EOMES- result directly.', '',
              'Reproduce: make paper-nivolumab-diagnostics', '']
    (OUT/'NIVOLUMAB_EXHAUSTION_REVIEW.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text())
    frame, provenance=load_analysis_frame()
    population=population_diagnostics(frame)
    population.to_csv(OUT/'nivolumab_exhaustion_population_checks.csv',index=False)
    manifest=run_subset(selection,args.workers)
    subset,validation=mechanism_diagnostics(selection)
    subset.to_csv(OUT/'nivolumab_exhaustion_mechanism_subset.csv',index=False)
    summaries=[]
    for (feature,dedup),g in population.groupby(['feature','deduplicated']):
        summaries.append({'feature':feature,'deduplicated':bool(dedup),
                          **{key:quantiles(g[key]) for key in g if key not in ['population_id','feature','deduplicated','n_patients']}})
    report={'source_article':'https://pmc.ncbi.nlm.nih.gov/articles/PMC9669212/',
            'article_comparison':{'figure_2a':'CD8+PD-1+ cells / all cells in lymphoid aggregates, arm B versus A',
                                  'figure_s4a_b':'CD8+PD-1+EOMES- cells / total CD8 in LA',
                                  'figure_s4f_g':'CD8+PD-1+EOMES- cells / total CD8 also decrease in non-LA',
                                  'figure_s4c_i':'pre-treatment and matched post-treatment tumor-area densities and survival associations'},
            'visual_source_audit':json.loads((OUT/'nivolumab_source_audit.json').read_text()),
            'source_audit_sha256':shared.sha256(OUT/'nivolumab_source_audit.json'),
            'calibration_records':source_audit(),'population_summaries':summaries,
            'subset_summaries':{arm:{key:quantiles(g[key],(.1,.5,.9)) for key in g if key not in ['sample_index','arm']} for arm,g in subset.groupby('arm')},
            'validation':validation,'provenance':provenance,'subset_run_inputs':manifest,
            'script_sha256':shared.sha256(Path(__file__)),
            'raw_trajectory_sha256':{a:shared.sha256(DATA/f'{a}.parquet') for a in SCENARIOS}}
    (OUT/'nivolumab_exhaustion_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    write_review_and_plot(report,population,subset)
    print(json.dumps({'validation':validation,'population':summaries,'subset':report['subset_summaries']},indent=2))

if __name__=='__main__':main()
