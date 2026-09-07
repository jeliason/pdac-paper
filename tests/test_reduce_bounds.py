import numpy as np
import pandas as pd

from reduce.reduce_bounds import first, reduce


def test_first_extracts_diagnostic_values_and_marks_missing_values():
    values = first([[1.2], [], [3.4, 9.9]])
    assert values[:1] == [1.2]
    assert np.isnan(values[1])
    assert values[2:] == [3.4]


def test_reduce_collects_emitted_bounds_and_sorts_samples(monkeypatch):
    chunks = {
        "chunk_b.parquet": pd.DataFrame(
            {
                "sample_index": [4, 2],
                "status": [0, 1],
                "diagnosis_lower_cm": [[1.4], []],
                "diagnosis_upper_cm": [[3.1], []],
            }
        ),
        "chunk_a.parquet": pd.DataFrame(
            {
                "sample_index": [1, 3],
                "status": [0, 0],
                "diagnosis_lower_cm": [[1.1], [1.3]],
                "diagnosis_upper_cm": [[2.1], [2.8]],
            }
        ),
    }

    def fake_read_parquet(path, columns):
        return chunks[path].loc[:, columns]

    monkeypatch.setattr(pd, "read_parquet", fake_read_parquet)
    result = reduce(chunks)

    assert result["sample_index"].tolist() == [1, 2, 3, 4]
    assert result["status"].tolist() == [0, 1, 0, 0]
    assert np.allclose(
        result.loc[result["status"] == 0, "lower_cm"], [1.1, 1.3, 1.4]
    )
    assert np.isnan(result.loc[result["sample_index"] == 2, "lower_cm"]).all()
