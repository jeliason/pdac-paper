import numpy as np
import pandas as pd
from paper.analysis.confirmation.analyze_final_summaries import stability


def test_small_sign_flip_distinguished_from_large_direction_change():
    rows=[]
    for pop,a,b in [(0,-.01,.01),(1,-2.,2.),(2,-4.,-5.)]:
        for n,v in [(20,a),(40,a),(60,b)]:
            rows.append(dict(question=1,day=90,comparison='test',measure='cancer_cells_change_pct',population_id=pop,nested_patient_target=n,median=v))
    report,_=stability(pd.DataFrame(rows));r=report[(report.from_patients==40)&(report.to_patients==60)].iloc[0]
    assert r.n_sign_flips==2
    assert r.n_sign_flips_both_over_1pct==1
    assert r.n_changes_over_1pp==1


def test_missing_percentage_is_not_zero_effect():
    rows=[]
    for pop,values in [(0,[-1.,-2.,-3.]),(1,[np.nan,np.nan,np.nan])]:
        for n,v in zip((20,40,60),values):rows.append(dict(question=1,day=90,comparison='test',measure='cancer_cells_change_pct',population_id=pop,nested_patient_target=n,median=v))
    report,_=stability(pd.DataFrame(rows))
    assert (report.n_populations==1).all()
    assert (report.to_posterior_median<0).all()


def test_expansion_reports_prespecified_125_to_250_comparison():
    rows=[dict(question=6,day=90,comparison='nivo',measure='cancer_cells_change_pct',population_id=0,nested_patient_target=n,median=v) for n,v in [(60,-5.),(125,-4.),(250,-3.5)]]
    report,_=stability(pd.DataFrame(rows))
    r=report[(report.from_patients==125)&(report.to_patients==250)].iloc[0]
    assert r.median_abs_change_pp==.5
    assert r.n_sign_flips==0
