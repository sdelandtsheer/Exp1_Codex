import pandas as pd
import pytest
from spaceclones.revisit_grid import partition, METHODS


def example():
    return pd.DataFrame([
        dict(platform="A", scenario=case, null=method, rate=.05, expected=8,
             evaluable=n - (method == "N4"), complete=n == 8 and method != "N4")
        for method in METHODS for n, case in ((8, "base"), (5, "corrupt"))
    ])


def test_separate_feasibility():
    rows, totals = partition(example())
    s = totals.set_index("method")
    assert s.loc["N3", "complete"] == 1
    assert s.loc["N3", "on_all_available"] == 2
    assert s.loc["N4", "extra_incomplete"] == 1
    assert s.loc["N4", "complete"] == 0
    assert s.loc["N4", "within_target"] == 0
    assert rows[rows.null == "N4"].additional_loss.sum() == 2


def test_reject_incomparable_grid():
    data = example()
    data.loc[0, "evaluable"] = 2
    with pytest.raises(ValueError, match="inconsistent"):
        partition(data)
    with pytest.raises(ValueError, match="Duplicated"):
        partition(pd.concat([data, data]))
