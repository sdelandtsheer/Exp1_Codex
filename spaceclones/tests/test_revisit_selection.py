"""Synthetic tests of conditional placement moments without tissue files."""
from itertools import combinations

import numpy as np
import pandas as pd
import pytest

from spaceclones.revisit_selection import (
    _aggregate, _archive, _decisions, _diagnostics, _enumerate, _moments,
    _sources, _standardize, _weights,
)


def test_scattered_null_averaged_over_independent_repetitions():
    exact = _enumerate()
    assert set(exact.test) == {"T1", "T2"}
    assert exact.independent_triples.eq(216).all()
    np.testing.assert_allclose(exact[["M", "V", "B"]], [[1, 1, 0]] * 2, atol=1e-12)
    assert exact.maximum_pair_error.max() < 1e-12


@pytest.mark.parametrize("test", ["T1", "T2"])
def test_finite_population_scale_and_negative_cross_product(test):
    features = np.array([[0, .1], [1, .1], [1, .1], [14, .1]])
    ix = np.array(list(combinations(range(4), 2)))
    z, _ = _standardize(features, ix, test)
    score = np.array([1., 2.5, 2.5, 4.]) if test == "T1" else features[:, 0]
    sums = score[ix].sum(axis=1)
    np.testing.assert_allclose(z[:, 0], (sums - sums.mean()) / sums.std())
    assert np.isnan(z[:, 1]).all()
    # This exhaustive list uses each placement once, without repetition.
    np.testing.assert_allclose(_moments(z[:, :1]), [[1, 1.2, -.2]], atol=1e-12)
    a, b = list(_sources([({}, ["variable", "fixed"], z)]))
    assert a["status"] == "valid" and a["B"] < 0
    assert b["status"] == "constant" and np.isnan(b["B"])


def test_diagnostics_use_all_eligible_cells_and_finite_draws():
    depth = np.array([1, 3, 5, 7])
    ix = np.array([[0, 1], [0, 2]])
    weights = _weights(ix, 4)
    np.testing.assert_allclose(weights, [.5, .25, .25, 0])
    values = _diagnostics(weights, depth)
    assert values["library_ratio"] == pytest.approx(2.5 / 4)
    assert values["effective_fraction"] == pytest.approx(2/3)
    z, unit = _standardize(depth[:, None], ix, "T2")
    np.testing.assert_allclose(ix.shape[1] * (weights @ unit), z.mean(axis=0))
    for bad in ([[0, 1]], [[0, 1], [2, 2]], [[0, 1], [3, 4]]):
        with pytest.raises(ValueError):
            _weights(np.array(bad), 4)


def test_empirical_ties_and_archived_decisions():
    x = np.arange(6)[:, None]
    ix = np.array([[0, 1], [4, 5]])
    z, _ = _standardize(x, ix, "T2")
    bank = np.repeat([[2, 3]], 199, axis=0)
    calls = _decisions(x, ix, "T2", z, bank)
    assert calls[:, 0, :].tolist() == [[True, True, True], [True, True, False]]
    sample = pd.DataFrame(dict(clone=[0, 1], seed=1))
    reference = sample.assign(genes=1, reject=1, strict=1, lower=[1, 0])
    _archive(calls, reference, sample)
    bank[:5] = [0, 1]
    tied = _decisions(x, ix, "T2", z, bank)
    assert not tied[0].any()
    with pytest.raises(ValueError, match="differs"):
        _archive(tied, reference, sample)


def test_equal_source_then_size_then_section_weights():
    data = []
    for section, size, scores, count in (("X", 100, [1., 3., np.nan], 200),
                                         ("X", 400, [2.], 30), ("Y", 100, [4.], 10)):
        ids = dict(platform="A", dataset="test", section_id=section, size=size, masks=count,
                   generator="transplant", test="T1", endpoint="raw", eligible=1000,
                   library_ratio=1., effective_fraction=.2)
        data.append((ids, list(range(len(scores))), np.tile(scores, (count, 1))))
    strata, sections, platforms = _aggregate(pd.DataFrame(_sources(data)))
    assert len(strata) == 3 and len(sections) == 2
    final = platforms.iloc[0]
    assert final.M == pytest.approx(((5 + 4) / 2 + 16) / 2)
    assert final.M == final.B and final.V == 0
    assert final.constant_sources == 1 and final.valid_sources == 4
    assert final.masks == 240
