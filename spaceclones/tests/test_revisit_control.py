"""Synthetic checks of the exploratory control. No patient data or network access."""
import gzip

import numpy as np
import pandas as pd
import pytest

from spaceclones.revisit_control import (
    CANCER, GENES, SEED, STROMA, analyse, inference, measure, null_check,
    pair_regions, read_counts,
)


def test_counts_grid_matching_pooled_rates_and_losses(tmp_path):
    source = tmp_path / "synthetic.tsv.gz"
    with gzip.open(source, "wt", encoding="utf-8") as handle:
        handle.write("\t".join(["spot", "OTHER", *GENES]) + "\n")
        for spot, total, panel in [("1x1", 10, 5), ("1x2", 90, 5), ("2x1", 20, 1),
                                   ("4x4", 0, 0), ("6x6", 20, 10)]:
            handle.write(f"{spot}\t{total-panel}\t0\t{panel}\t0\t0\t0\n")
    counts = read_counts(source)
    labels = pd.DataFrame(dict(x=[.9, 1, 2, 4, 5, np.nan], y=[1, 2.1, 1, 4, 5, 6],
                               label=[STROMA, STROMA, CANCER, CANCER, CANCER, STROMA]))
    info, (primary, adjacent) = measure("A1", labels, counts)
    assert all(info[k] == 1 for k in ("missing_coordinates", "missing_counts", "unlabelled",
                                      "zero_library", "paired_spots"))
    assert primary["difference"] == pytest.approx(500)
    assert adjacent["difference"] == pytest.approx(4500)
    with pytest.raises(pd.errors.MergeError):
        measure("A1", pd.concat([labels, labels.iloc[:1]]), counts)
    _, rows = measure("A1", labels[labels.label.eq(CANCER)], counts)
    assert [r["status"] for r in rows] == ["missing_region", "no_adjacent_pair"]


def test_panel_requires_unique_symbols(tmp_path):
    for symbols in (GENES[1:], (*GENES, GENES[0])):
        source = tmp_path / "incomplete.tsv.gz"
        with gzip.open(source, "wt", encoding="utf-8") as handle:
            handle.write("\t".join(("spot", *symbols)) + "\n")
        with pytest.raises(ValueError, match="unambiguous"):
            read_counts(source)


def test_match_maximises_cardinality_before_distance():
    # A greedy first unit-distance edge would leave the second row unmatched.
    i, j = pair_regions([[1, 1], [3, 1], [8, 8]], [[2, 1], [0, 0], [10, 10]])
    assert set(zip(i, j)) == {(0, 1), (1, 0)}


@pytest.mark.parametrize("x, p", [([1] * 8, 2 / 256), ([1, 1, -1, 1], 10 / 16),
                                 ([0, 0, 0], 1.), ([1., 1., 1., 0.], .25)])
def test_exact_null_includes_ties_and_is_conservative(x, p):
    null = null_check(x)
    assert len(null) == 2 ** len(x)
    assert null.reject.mean() <= .05
    result = inference(x, null, SEED)
    assert result["two_sided_p"] == pytest.approx(p)
    assert inference(x, null, SEED) == result
    assert inference(np.negative(x), null, SEED)["two_sided_p"] == pytest.approx(p)


def test_analysis_independent_units_and_direction(tmp_path):
    observations = [dict(patient=f"P{i}", endpoint="primary", status="included", difference=-1.,
                         connective_score=1, invasive_score=2, connective_spots=i+1,
                         invasive_spots=1) for i in range(8)]
    output = analyse(observations, tmp_path)
    assert output["primary"]["decision"] == "not_detected"
    assert output["primary"]["patients"] == 8
    assert output["adjacent"]["decision"] == "not_evaluable"
    with pytest.raises(ValueError, match="Repeated patient"):
        analyse(observations + observations[:1], tmp_path)
