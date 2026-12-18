import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from scipy.stats import mannwhitneyu, ttest_ind

from integration.regions import contrasts as ct
from integration.regions import d6, fetch, material, replication


def test_conditional_schedules_and_ties():
    blocks = np.repeat(np.arange(4), [3, 3, 3, 4])
    assert len(ct.allocations(blocks, 4)) == 715
    labels = ct.allocations(blocks, 4, [1, 1, 1, 1])
    assert labels.shape == (108, 13)
    blocks = np.repeat(np.arange(4), [4, 4, 3, 6])
    assert len(ct.allocations(blocks, 4, [1, 1, 0, 2])) == 240
    t = np.array([[0., -3], [0., 3], [1., 1], [2., 2]])
    p = ct.exact_tail(t)
    np.testing.assert_array_equal(p[:, 0], [1., 1., .5, .25])
    np.testing.assert_array_equal(p[:, 1], [.5, .5, 1., .75])


def test_wilcoxon_matches_scipy_with_ties():
    x = np.array([3, 3, 4, 2, 0, 1, 2], np.float32)
    groups = np.r_[np.zeros(3, int), np.ones(4, int)]
    allocation = np.array([[1., 0.]])
    z = ct.rank_statistic(x[:, None], groups, np.zeros(len(x)), allocation)
    p = mannwhitneyu(x[:3], x[3:], use_continuity=False, method="asymptotic").pvalue
    assert ct.two_sided_normal(z)[0, 0] == pytest.approx(p)
    tied = ct.rank_statistic(np.ones((7, 2)), groups, np.zeros(len(x)), allocation)
    assert (tied == 0).all()


def test_section_shift_invariance_and_welch():
    blocks = np.repeat([0, 1], 4)
    y = np.array([0, 0, 3, 6, 8, 8, 9, 0], float)[:, None]
    allocation = ct.allocations(blocks, 4)
    z = ct.rank_statistic(y, np.arange(8), blocks, allocation)
    other = ct.rank_statistic(y + 500 * blocks[:, None], np.arange(8), blocks, allocation)
    np.testing.assert_allclose(z, other)
    t, p = ct.blocked(y, allocation, blocks)
    assert np.isnan(p[0, 0]) and np.isnan(p[-1, 0])
    assert np.isfinite(p[1:-1]).all()
    design = np.column_stack([np.ones(len(y)), blocks, allocation[1]])
    beta = np.linalg.lstsq(design, y, rcond=None)[0]
    mse = ((y-design@beta)**2).sum()/5
    assert t[1, 0] == pytest.approx(beta[-1, 0]/np.sqrt(mse*np.linalg.inv(design.T@design)[2, 2]))
    wp = ct.welch(y, allocation)
    assert wp[0, 0] == pytest.approx(ttest_ind(y[:4, 0], y[4:, 0], equal_var=False).pvalue)


def test_weighted_donors_first_average_sections():
    y = np.array([4., 1., 2., 1., 8., 2.])
    section = np.repeat(["1", "2", "3"], 2)
    mouse = np.repeat(["4", "4", "7"], 2)
    d = ct.donor_differences(y, np.array([[1., 0.] * 3]), section, mouse)
    np.testing.assert_allclose(d, [[2., 6.]])
    assert ct.sign_test(d[0]) == (4., .5)


def test_permutation_floor_and_bh():
    p = np.ones((3, 10310))
    p[0, :859] = 1/240
    p[1, :860] = 1/240
    p[2] = np.nan
    np.testing.assert_allclose(ct.bh_count(p), [0, 860, np.nan])


def test_geometry_and_sampling():
    xy = np.array([[0, 0], [100, 0], [50, 50*np.sqrt(3)], [300, 0]])
    np.testing.assert_array_equal(d6.components(xy), [0, 0, 0, 1])
    seed = material.new_seed("kp_support", 1, "KP_1")
    a = material.compact(xy, [1, 2], [1, 2], seed)
    np.testing.assert_array_equal(a, material.compact(xy, [1, 2], [1, 2], seed))
    assert sorted(a) == [-1, 1, 2, 2]
    with pytest.raises(ValueError):
        material.compact(xy, [1, 2], [3, 2], seed)


def test_hvg_rank_does_not_depend_on_storage_format():
    counts = np.random.default_rng(42).poisson(1, (100, 80))
    counts[:, 0] = 1
    a = material.hvg_proxy(sparse.csr_matrix(counts), 30)
    b = material.hvg_proxy(sparse.csc_matrix(counts), 30)
    assert len(np.unique(a)) == 30 and 0 not in a
    np.testing.assert_array_equal(a, b)


def test_equal_budget_requires_same_sections():
    rows = []
    for sid, k, n in [("A", 5, 100), ("A", 20, 25), ("B", 5, 100)]:
        rows.append(dict(dataset="demo", section=sid, platform="spot", unit="cell", effect=.2,
                         n_clones=k, n_cells=n, gene_class="all", draws=300, tests=100,
                         rejections=k, design="group"))
    tab, summary = replication.compare(pd.DataFrame(rows))
    assert tab.shared.sum() == 1
    assert summary.loc[summary.budget == 500, "difference"].item() == pytest.approx(.15)
    assert summary.loc[summary.budget == 2000, "difference"].isna().all()


def test_frozen_geo_manifest_and_missing_cache(tmp_path):
    rows = pd.read_csv(d6.ROOT / "spaceclones/results/DATA/tables/D6_manifest.tsv",
                       sep="\t").to_dict("records")
    fetch.validate(rows)
    with pytest.raises(ValueError):
        fetch.validate(rows[:-1])
    with pytest.raises(ValueError):
        fetch.validate([{**rows[0], "url": "http://example.org/geo/other"}] + rows[1:])
    assert d6.input_directory(tmp_path) == tmp_path / d6.RAW


def test_published_audit_totals():
    out = d6.ROOT / d6.OUT
    replay = pd.read_csv(out / "replay.tsv", sep="\t")
    assert (replay.mismatches == 0).all()
    assert {"BH section_rank", "BH region_welch", "annotation p unrestricted_exact"} <= set(replay.check)
    tab = pd.read_parquet(out / "all_splits.parquet")
    assert not tab.duplicated(["layout", "replicate", "split", "family", "method"]).any()
    raw = tab[(tab.layout == "annotated") & (tab.family == "all")]
    ranks = raw[raw.method == "section_rank"]
    assert len(ranks) == 715 and ranks.balanced.sum() == 108
    assert ranks.discoveries.median() == 1107
    assert (raw.loc[raw.method == "pseudobulk_blocked", "tests"] == 0).sum() == 1
    restricted = pd.read_csv(out / "conditional_assignments.tsv", sep="\t")
    assert restricted.groupby(["method", "family"])["observed"].sum().eq(1).all()
    assert restricted.groupby(["method", "family"]).size().eq(240).all()
