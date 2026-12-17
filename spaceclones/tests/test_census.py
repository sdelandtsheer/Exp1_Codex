"""Check graph denominators, random-labelling moments and label filtering."""
from itertools import combinations
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from spaceclones.census import Joins, descriptors, section
from spaceclones.graph import build


def test_join_moments_against_every_labelling():
    edges = [(0, 2), (1, 2), (2, 3), (2, 4), (3, 5), (4, 5)]
    universe = range(7)  # one isolated vertex
    d = [sum(i in edge for edge in edges) for i in universe]
    null = Joins.from_degrees(d)
    for n in range(2, 7):
        counts = np.array([sum(i in c and j in c for i, j in edges)
                           for c in combinations(universe, n)])
        np.testing.assert_allclose([null.zscore(n, count) for count in counts],
                                   (counts - counts.mean()) / counts.std(), atol=1e-12)
    assert np.isnan(null.zscore(7, len(edges)))


def test_fraction_includes_ineligible_cells_but_excludes_isolates():
    obs = pd.DataFrame(dict(eligible=[1, 1, 0, 1], cell_type=["A", "A", "B", "A"]))
    graph = csr_matrix([[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 0]])
    data = SimpleNamespace(obs=obs, obsm={"spatial": np.array([[0, 0], [1, 0], [2, 0], [0, 2]])},
                           obsp={"spatial_connectivities": graph})
    result = descriptors(data, [1, 1, 0, 1])
    assert result["same_clone_frac"] == .75
    assert result["hetero_frac"] == .25
    assert result["isolates"] == 1
    assert result["n_components"] == 2
    assert np.isnan(result["join_count_z"])


def test_sensitivity_masks_without_graph_edits():
    xy = np.indices((6, 6)).reshape(2, -1).T
    obs = pd.DataFrame(dict(eligible=True, section_id="s", sample_id="animal",
                            clone_id=["x"] * 26 + [None] * 10, cell_type="A",
                            clone_conf=[4] * 15 + [3] * 21), index=list(map(str, range(len(xy)))))
    data = SimpleNamespace(obs=obs, obsm={"spatial": xy}, uns={"platform": "seqFISH"},
                           obsp={"spatial_connectivities": build(xy)})
    rows = list(section(data, "D1"))
    assert [row["n_cells"] for row, _ in rows] == [26, 15, 26, 15]
    assert sum(row["primary"] for row, _ in rows) == 1
    assert [len(t["xy"]) for _, t in rows if t is not None] == [26]
    assert data.obs.clone_id.notna().sum() == 26
