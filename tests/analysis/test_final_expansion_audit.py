import numpy as np
import pandas as pd
import pytest
from paper.analysis.confirmation.audit_final_expansion import check_pair_math


def test_paired_audit_preserves_subcell_undefined_percentages():
    endpoints=pd.DataFrame([dict(sample_index=1,day=90,case='original',arm='gvax',cancer_cells=10.),dict(sample_index=1,day=90,case='original',arm='nivo',cancer_cells=8.),dict(sample_index=2,day=90,case='original',arm='gvax',cancer_cells=.5),dict(sample_index=2,day=90,case='original',arm='nivo',cancer_cells=.25)])
    effects=pd.DataFrame([dict(sample_index=1,day=90,comparison='original:nivo_vs_original:gvax',cancer_cells_change_pct=-20.,cancer_cells_difference=-2.),dict(sample_index=2,day=90,comparison='original:nivo_vs_original:gvax',cancer_cells_change_pct=np.nan,cancer_cells_difference=-.25)])
    assert check_pair_math(effects,endpoints)==1
    effects.loc[1,'cancer_cells_change_pct']=0.
    with pytest.raises(ValueError,match='percentage or subcell'):check_pair_math(effects,endpoints)
