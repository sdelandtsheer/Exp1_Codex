import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from spaceclones.spill import _bootstrap, _contact, _describe, _select, foreign


def test_reference_strict_cutoffs_and_tie():
    profile = (np.array([5, 6, 8, 10]),
               np.array([[0, .1, 0, 0], [1, 10, 0, 1], [1, 5, 1, 3]]),
               np.array([0, .01, .02, 0]), np.array(["B", "C"]))
    result = _select(profile, .01, .02)
    assert result["B"].tolist() == [5]
    assert result["C"].tolist() == [10]


def test_interior_and_detection_with_reversed_gene_order(tmp_path):
    import anndata as ad

    graph = csr_matrix(np.eye(8, k=1) + np.eye(8, k=-1))
    types = np.array(["A"] * 4 + ["B"] * 4)
    contact, interior = _contact(graph, types)
    assert np.flatnonzero(interior).tolist() == [0, 1, 6, 7]
    counts = csr_matrix([[1, 0], [1, 0], [1, 0], [1, 1], [1, 2], [1, 2], [1, 2], [1, 2]])
    data = ad.AnnData(counts, obs=pd.DataFrame(dict(cell_type=types, eligible=types == "A"),
                      index=[str(i) for i in range(8)]), var=pd.DataFrame(index=["a", "b"]))
    data.obsp["spatial_connectivities"] = graph
    result = foreign(data, tmp_path / "section.h5ad")
    assert result["b"].tolist() == [1]
    ref = data[interior, ::-1].copy()
    ref.write_h5ad(tmp_path / "reference.h5ad")
    data.uns["reference"] = "reference.h5ad"
    assert foreign(data, tmp_path / "section.h5ad")["b"].tolist() == [1]
    metrics, x, y, _, _ = _describe(counts, graph, types == "A", contact, [1])
    assert np.isclose(metrics["foreign_share"], .2)
    assert np.isclose(metrics["slope"], 1.)
    np.testing.assert_allclose(x, [0, 0, 1, 2])
    np.testing.assert_allclose(y, [0, 0, 0, 1])
    assert np.isclose(metrics["effective_rho"], np.polyfit(x, y, 1)[0])


def test_bootstrap_seed_and_degenerate_cases():
    x = np.arange(30, dtype=float)
    np.testing.assert_allclose(_bootstrap(x, x * 2 + 5, 200, seed=7), [2., 2.])
    assert np.isnan(_bootstrap(x * 0, x, 100, seed=42)).all()
