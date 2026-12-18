import sys
from pathlib import Path
import numpy as np
from itertools import product
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bank import rank_many, rank
from moves import grid, move, mirror, closest, grow
from compare import score_bank


def test_inclusive():
    refs = np.array(list(product(range(3), repeat=4)), float)
    for r in [refs, refs[:9], refs[:1]]:
        fast, rand, tie = rank_many(refs, r, np.random.default_rng(16))
        direct = np.stack([rank(row, r) for row in refs])
        np.testing.assert_array_equal(fast, direct)
        assert np.all(rand <= fast) and np.all(rand > 0)
        np.testing.assert_allclose(tie, (refs[:, None] == r).mean(1))
    assert rank(0, np.zeros(199)) == 1
    assert rank(8, np.zeros(199)) == 0.01


def test_discrete_null_superuniform():
    for m in range(1, 8):
        for v in product((0.0, 1.0), repeat=m):
            p = np.array([rank(x, np.delete(v, i)) for i, x in enumerate(v)])
            for a in np.unique(p):
                assert np.mean(p <= a) <= a + 1e-12


def test_grid_exhaustive():
    r = np.random.default_rng(123)
    xy = r.integers(0, 20, (45, 2)).astype(float)
    g = grid(xy)
    for x, y in r.uniform(-5, 25, (80, 2)):
        used = r.random(len(xy)) < 0.5
        d = ((xy - [x, y]) ** 2).sum(1)
        d[used] = np.inf
        for limit in [4.0, 36.0, np.inf]:
            q, res = closest(x, y, g, used, limit)
            assert q == (d.argmin() if min(d) <= limit else -1)
            assert abs(res - min(limit, min(d))) < 1e-9


def test_field_identity_and_hole():
    xy = np.array([[0.0, 0.0], [1, 1], [9, 9], [10, 10], [20, 20]])
    for method in range(5):
        a, b, c = move(grid(xy), xy.max(0), xy[:4], np.array([0]), np.zeros(1), method, 2, 1)
        assert sorted(a[0]) == [0, 1, 2, 3] and not c[0]
    bad = xy[:4].copy()
    bad[0] = [0, 15]
    a, b, c = move(grid(xy), xy.max(0), bad, np.array([0, 0]), np.zeros(2), 2, 2, 1)
    assert not len(a) and np.all(c == 2)
    assert mirror(-21.0, 10.0) == 1


def test_disconnected():
    xy = np.r_[np.arange(8), 50 + np.arange(8)].astype(float)
    d, q = cKDTree(xy[:, None]).query(xy[:, None], 7)
    a = grow(q[:, 1:].astype("i4"), d[:, 1:], 0, 10, 3)
    assert len(a) == 8


def test_overlap_updates():
    y = np.arange(20.0).reshape(5, 4)
    refs = np.array([[0, 1], [1, 2], [3, 4]])
    add = np.broadcast_to(np.arange(5)[:, None, None], (5, 2, 4)).copy()
    got, k = score_bank(y, refs, np.array([0, -1, 1, -1, -1]), add)
    assert k == 2
    for e in range(5):
        x = y.copy()
        x[[0, 2]] += add[e]
        np.testing.assert_array_equal(got[:, e], x[refs].sum(1))
