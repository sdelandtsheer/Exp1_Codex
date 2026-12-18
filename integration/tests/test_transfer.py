"""Regression tests for the transfer, missing-support and multiplicity rules."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis import adjust, call, ci, estimate, quantile_rule, RES


def test_equal_donor_weight_and_ties():
    train = pd.Series([.01, .01, .01, .06, .02])
    patient = pd.Series(["a", "a", "a", "a", "b"])
    w = 1 / patient.groupby(patient).transform("size")
    rule = quantile_rule(train, w)
    assert np.isclose(rule[1], .05 / .375)
    assert np.isclose(call(train, rule).groupby(patient).mean().mean(), .05)
    assert np.isclose(call(pd.Series([.01]), rule).item(), rule[1])
    # Applying the fitted cutoff to a different sample does not refit the size.
    assert call(pd.Series([.02, .06]), rule).sum() == 0


def test_fractional_crossing():
    v = np.r_[.001, .01, .01, np.ones(37)]
    h = quantile_rule(v)
    np.testing.assert_allclose(h, [.01, .5])
    np.testing.assert_allclose(call(v, h)[:4], [1, .5, .5, 0])
    assert np.isclose(call(v, h).mean(), .05)


def test_no_support_is_unavailable():
    assert np.isnan(call(np.array([.01]), quantile_rule([]))).all()
    assert np.isnan(ci([.2, np.nan, .1])).all()
    out = estimate([np.nan])
    assert out["donors"] == 0 and np.isnan(out["mean"])


def test_step_down_respects_original_order_and_ties():
    np.testing.assert_allclose(adjust([.04, .01, .011, .8]), [.08, .04, .04, .8])
    np.testing.assert_allclose(adjust([.5, .5, .1]), [1., 1., .3])


def test_failed_targets_stay_in_denominator():
    table = pd.read_csv(RES / 'fit.tsv', sep='\t')
    assert len(table) == 780 and table.groupby('donor').size().eq(60).all()
    assert table.unfiltered.notna().all()
    assert table.loc[table.field.notna(), 'focal'].notna().all()
    assert table.focal.notna().equals(table['count'].eq(199))
    primary = pd.read_csv(RES / 'holm.tsv', sep='\t').set_index('method')
    assert primary.qualifies.equals((primary.low >= .03) &
                                    (primary.high <= .07) & (primary.min_coverage >= .9))
    assert primary.loc['Field', 'min_coverage'] == 0
