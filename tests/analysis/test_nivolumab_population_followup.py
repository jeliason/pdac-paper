import numpy as np
import pandas as pd
import pytest
from paper.analysis.experiments.nivolumab.nivolumab_population_followup import nested_summary,pair_metrics,AVERAGES,FLUXES


def test_nested_analysis_preserves_prefix_and_reports_quality_exclusions():
    selection=dict(populations=[dict(population_id=1,patients=[dict(sample_index=i) for i in (5,2,8)])],
                   protocol=dict(nested_patient_counts=[1,3]))
    effects=pd.DataFrame([dict(population_id=1,sample_index=i,day=90,cancer_cells_change_pct=v,assignment_multiplicity=1)
                          for i,v in [(5,-50),(2,0),(8,20)]])
    result=nested_summary(effects,selection,{5,2},{2})
    a=result[(result.n_requested==1)&(result.quality_policy=='diagnostic_complete')].iloc[0]
    assert a['median']==-50
    a=result[(result.n_requested==3)&(result.quality_policy=='current_and_prior_controls')].iloc[0]
    assert a.n_complete==1
    assert a['median']==-50


def test_flux_accounting_has_correct_signs_and_retains_initial_state():
    rows=[]
    for arm,ending,production,kill in [('gvax',150,100,30),('nivo',120,90,50)]:
        row=dict(population_id=1,sample_index=2,day=90,arm=arm,initial_cancer=100,
                 initial_functional_cd8=10,terminal_cancer=ending)
        row.update({'mean_'+key:10. for key in AVERAGES})
        row.update({'integrated_'+key:1. for key in FLUXES})
        row.update(integrated_cancer_proliferation=production,integrated_cd8_killing=kill,
                   integrated_natural_death=10,integrated_macrophage_killing=10)
        rows.append(row)
    result=pair_metrics(pd.DataFrame(rows)).iloc[0]
    assert result.initial_cancer==100
    assert result.extra_cancer_proliferation_pct_initial_cancer==-10
    assert result.extra_cd8_killing_pct_initial_cancer==20
    assert result.net_cancer_difference_pct_initial==-30
    assert result.budget_difference_residual_pct_initial==pytest.approx(0)
