"""Synthetic tests for the independent directional replay."""
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


_spec = spec_from_file_location("direction_audit", Path(__file__).parents[1] / "direction/audit.py")
audit = module_from_spec(_spec)
_spec.loader.exec_module(audit)


def test_inclusive_tails_at_nominal_boundary():
    for b in (199, 999):
        k = (b+1)//40 - 1
        x = np.array([k-1, k, b-k-1, b-k])
        p, signs, low, high = audit.directed_ranks(x, np.arange(b))
        np.testing.assert_array_equal(signs, [-1, 0, 0, 1])
        np.testing.assert_array_equal(low + high, np.full(4, b+1))
        np.testing.assert_allclose(p, [.05, .05+2/(b+1), .05+2/(b+1), .05])
    with pytest.raises(ValueError):
        audit.directed_ranks(0, [])


def test_randomized_ranks_against_enumeration():
    rng = np.random.default_rng(42)
    for below, above in [(199, 199), (6, 199), (199, 5), (10, 190), (0, 199), (198, 180)]:
        p, expected = audit.randomized_ranks(below, above, 199, rng)
        grid = [min(1, (1+min(j, 199-j))/100) for j in range(199-above, below+1)]
        assert p in grid
        assert expected == np.mean(np.array(grid) <= .05)


def test_repeated_overlap_matches_literal_matrix_update():
    x = np.array([1, 3, 10, 6, 7])
    mask = np.array([2, 0])
    lookup = np.array([1, -1, 0, -1, -1])
    refs = np.array([[0, 1], [1, 4], [2, 0], [1, 2], [2, 1]])
    increments = np.array([[0, 0], [3, 1], [1, 0], [0, 6]])
    actual = audit.overlap_totals(lookup, refs, increments, x[refs].sum(axis=1))
    for j, extra in enumerate(increments):
        y = x.copy()
        y[mask] += extra
        np.testing.assert_array_equal(y[refs].sum(axis=1), actual[:, j])


def test_nonnegative_increments_force_direction_even_with_shared_references():
    # Enumerate asymmetric mixtures of scores; include wholly overlapping draws.
    seen = set()
    for x, delta in product(range(5), range(7)):
        refs = np.repeat([1, 3, 5], [2, 35, 2])
        for overlap in (0, delta//2, delta):
            p, signs, *_ = audit.directed_ranks([x, x+delta], np.stack([refs, refs+overlap]))
            assert signs[1] >= signs[0]
            row = audit.transition(p[:1], p[1:])
            direct = audit.transition(p[:1], p[1:], signs[:1], signs[1:])
            for key, value in row.items():
                assert direct[key] == value
            seen.add(tuple(signs))
    assert {(-1, 0), (0, 1), (-1, 1)} <= seen


def test_normal_tails_and_changes_with_variable_scale():
    p, log10, sign = audit.normal([-40., 0., 40.])
    assert p[0] == p[-1] == 0
    assert np.isfinite(log10).all() and log10[0] < -340
    np.testing.assert_array_equal(sign, [-1, 0, 1])
    row = audit.transition(np.array([.5, .01]), np.array([.01, .5]),
                           np.array([0, 1]), np.array([-1, 0]))
    assert row["gain_lower"] == row["loss_upper"] == 1


def test_floor_must_be_accounted_for():
    fields = {f"{g}_{e}": .1 for g in ("panel", "CD4", "CD8A", "MS4A1") for e in audit.EFFECTS}
    fields.update(method="N0z", split="test", rule="base", generator="compact",
                  randomized=.2, frozen20=.2, tail_underflows=1, panel_40=np.nextafter(0., 1.))
    df = pd.DataFrame([fields])
    summary = audit.check_probabilities(df, np.array([-319.]))
    assert summary.floored.item() == 1 and summary.zeros.item() == 0
    with pytest.raises(AssertionError):
        audit.check_probabilities(df.assign(tail_underflows=0), np.array([-319.]))
    with pytest.raises(AssertionError):
        audit.check_probabilities(df.assign(method="N0"), np.array([-319.]))


def test_roc_tie_interpolation_on_sparse_support():
    for n in (1, 19, 20, 200):
        x = np.ones(n)
        res = audit.boundary(x, x)
        assert res["interpolated"] == 1 and res["weight"] == .05
        assert res["strict"] == 0 and res["through"] == 1
        assert res["matched"] == .05
    x = np.arange(20)/20 + .01
    res = audit.boundary(x, x)
    assert res["interpolated"] == 0 and res["through"] == .05
    with pytest.raises(ValueError):
        audit.boundary([], [])
