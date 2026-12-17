import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spaceclones import revisit_scores as r2, tests


def test_joint_thinning_includes_residual_and_zero_libraries():
    # Choose two molecules out of A,A,B,other. Exactly one selection out of
    # six has both A molecules and two of six have one A and one B.
    n = 30_000
    scores = np.tile([2, 1], (n, 1))
    args = scores, np.full(n, 4), np.full(n, 2), 327
    x = r2._thin(*args)
    np.testing.assert_array_equal(x, r2._thin(*args))
    assert (x <= scores).all() and (x.sum(1) <= 2).all() and (x.sum(1) >= 1).all()
    assert (x[:, 0] == 2).mean() == pytest.approx(1/6, abs=.01)
    assert (x == [1, 1]).all(1).mean() == pytest.approx(2/6, abs=.01)
    small = np.array([[0, 0], [1, 0], [2, 2]])
    np.testing.assert_array_equal(r2._thin(small, [0, 2, 4], [0, 0, 4], 9),
                                  [[0, 0], [0, 0], [2, 2]])
    np.testing.assert_array_equal(r2._fractions(small, np.array([0, 2, 4])),
                                  [[0., 0.], [.5, 0.], [.5, .5]])
    with pytest.raises(ValueError):
        r2._thin(small, [0, 0, 4], [0, 0, 1], 9)


def test_nested_count_check_is_at_gene_level():
    latent = sparse.csr_matrix([[1, 2], [1, 0]])
    r2._verify_counts(latent, sparse.csr_matrix([[0, 1], [1, 0]]))
    # Equal row totals can conceal a non-nested measurement.
    with pytest.raises(ValueError, match="nested"):
        r2._verify_counts(latent, sparse.csr_matrix([[2, 1], [1, 0]]))
    with pytest.raises(ValueError, match="integers"):
        r2._verify_counts(sparse.csr_matrix([[1.1, 2.]]))


def test_overlap_uses_membership_permutation_invariance():
    ix = np.array([[0, 1, 2], [2, 1, 0], [1, 3, 4]])
    info = r2._overlap(ix, 7)
    assert info["duplicate_sets"] == 1
    assert info["maximum_uses"] == 3 and info["distinct_cells"] == 5
    assert info["mean_fraction_shared"] == pytest.approx((3 + 1 + 1) / 9)
    with pytest.raises(ValueError, match="repeated"):
        r2._overlap(np.array([[0, 1, 1]]), 7)


def test_e3_statistics_and_direction_match_dense_tests():
    rng = np.random.default_rng(42)
    n, size = 300, 30
    x = rng.poisson(.7, size=(n, 6)).astype(float)
    x[:, 1] = 0
    x[:size, 0] = 0
    x[:size, 3] = 10
    targets = np.array([np.arange(size), np.arange(size, size * 2)])
    ref = np.array([rng.choice(n, size, replace=False) for _ in range(199)])
    comparison = r2.Comparison(targets, n, ref)
    for method, p in [("T1", tests.t1(x, tests.membership(targets, n), size)),
                      ("T2", tests.mc(x[targets].sum(1), x[ref].sum(1)))]:
        calls = comparison.evaluate(x, method)
        np.testing.assert_array_equal(calls[:, :, 0], p <= .05)
        np.testing.assert_array_equal(calls[:, :, 1], p <= .01)
        assert calls[0, 0, 2] and calls[0, 3, 0] and not calls[0, 3, 2]
        assert not calls[:, 1].any()


def test_equal_source_weights_and_empty_source():
    calls = np.array([[[True, False, False], [False, False, False], [False, False, False]]])
    groups = [np.array([0]), np.array([], int), np.array([1, 2])]
    balanced = r2._source_mean(calls, groups)
    assert balanced.shape == (1, 2, 3)
    assert r2._rates(balanced)["rate"] == .5
    assert r2._rates(calls)["rate"] == pytest.approx(1/3)


def test_verification_rejects_offsetting_mask_errors():
    calls = np.array([[[True, False, False]], [[False, False, False]]])
    archived = pd.DataFrame(dict(clone=[0, 1], genes=1, seed=3, reject=[1, 0], strict=0, lower=0))
    assert r2._archive(calls, archived, [0, 1], 3)["mismatches"] == 0
    with pytest.raises(ValueError, match="Archived counts"):
        r2._archive(calls, archived.assign(reject=[0, 1]), [0, 1], 3)


def test_coverage_separates_failed_placements_from_unmatched_controls():
    schedule = pd.DataFrame(dict(platform="mock", dataset="A", section_id="B",
                                 generator=r2.GEOMETRIES * 2, size=[100, 100, 400, 400],
                                 planned=200, placed=[24, 200, 0, 200]))
    overlap = schedule.iloc[:2].rename(columns={"placed": "masks"})
    cov = r2._coverage(schedule, overlap)
    assert cov.failed.sum() == 376 and cov.unmatched.sum() == 200 and cov.masks.sum() == 224
    assert cov.included.sum() == 2
    with pytest.raises(ValueError, match="coverage"):
        r2._coverage(schedule, overlap.assign(masks=1))


def test_balancing_across_sizes_then_sections_and_omissions():
    config = dict(seed=11, bootstrap_draws=100)
    rows = []
    for section, size, tests_count, hits in [("A", 100, 100, 10), ("A", 400, 10, 4),
                                             ("B", 100, 200, 30), ("C", 100, 10, 5)]:
        for gen in r2.GEOMETRIES:
            count = hits if gen == "transplant" else 0
            rows.append(dict(policy="primary", dataset="D2", platform="mock", size=size,
                             section_id=section, generator=gen, endpoint="raw", masks=tests_count,
                             tests=tests_count, reject=count, rate=count/tests_count, lower=0, lower_rate=0))
    df = pd.DataFrame(rows)
    platform = pd.DataFrame(r2._summary(df, config, "platform"))
    main = platform[platform.generator == "transplant"].iloc[0]
    assert main.rate == pytest.approx((.25 + .15 + .50) / 3)
    assert main.pooled_rate == pytest.approx(49 / 320)
    comparison, = r2._contrasts(df, config)
    assert comparison["difference"] == pytest.approx(main.rate)
    section = pd.DataFrame(r2._summary(df, config, "section"))
    omitted = pd.DataFrame(r2._omissions(section))
    without_c = omitted[(omitted.generator == "transplant") & (omitted.omitted_section == "C")].iloc[0]
    assert without_c.rate == pytest.approx(.2)
    assert without_c.pooled_rate == pytest.approx(44 / 310)


def test_thinning_variation_does_not_count_sections_as_simulations():
    data = pd.DataFrame([dict(policy="primary", platform="mock", generator="scattered",
                              dataset="D", section_id=sid, replicate=k, raw_rate=.5,
                              nuclear_rate=.1, rate=rate + .2 * k)
                         for sid, rate in [("a", .2), ("b", .3)] for k in (0, 1)])
    summary = pd.DataFrame(r2._depth(data))
    row = summary[summary.scope == "platform"].iloc[0]
    assert row.replicates == 2 and row.thinned == pytest.approx(.35)
    assert row.thinning_sd == pytest.approx(np.std([.25, .45], ddof=1))
