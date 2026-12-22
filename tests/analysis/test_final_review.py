import numpy as np
import pandas as pd
from paper.analysis.confirmation import final_experiments as final
from paper.analysis.confirmation.run_final_convergence import compare_steps
from paper.analysis.confirmation.review_final_six import categorize


def test_fine_steps_can_agree_when_original_step_does_not():
    rows=[]
    for step,cancer in [(3600,101.),(1800,100.001),(900,100.)]:
        rows.append(dict(case='original',arm='gvax',day=90,step_seconds=step,
            **{k:cancer if k=='cancer_cells' else 1. for k in final.common.MEASURES},
            **{'cumulative_'+k:1000. for k in final.followup.FLUXES}))
    comparisons=compare_steps(pd.DataFrame(rows))
    fine=comparisons[(comparisons.coarse_step==1800)&(comparisons.fine_step==900)].iloc[0]
    coarse=comparisons[(comparisons.coarse_step==3600)&(comparisons.fine_step==900)].iloc[0]
    assert fine.endpoint_relative_error<.001
    assert coarse.endpoint_relative_error>.001


def test_subcell_cancer_comparisons_use_absolute_floor():
    rows=[]
    for step,cancer in [(1800,1e-8),(900,1e-10)]:
        rows.append(dict(case='original',arm='gvax',day=90,step_seconds=step,
            **{k:cancer if k=='cancer_cells' else 1. for k in final.common.MEASURES},
            **{'cumulative_'+k:1. for k in final.followup.FLUXES}))
    assert compare_steps(pd.DataFrame(rows)).iloc[0].cancer_relative_error<1e-7


def test_failure_types_keep_workflow_distinct_from_solver():
    assert categorize('wrong exact endpoint')=='early_termination'
    assert categorize('[Errno 116] Stale file handle')=='filesystem'
    assert categorize('corrector convergence test failed hmin')=='solver_convergence'
    assert categorize('nonpositive progenitor capacity')=='source_capacity_domain'
