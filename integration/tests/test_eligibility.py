import io
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from integration.eligibility import audit


def example():
    # EPCAM, KRT8, CD4, CD8A, MS4A1
    counts = sparse.csr_matrix([[1, 0, 0, 1, 0], [1, 1, 1, 0, 2],
                                [0, 0, 0, 0, 1], [0, 1, 0, 0, 0]])
    labels = pd.Series(["B_Cells", "DCIS_1", "T_Cell_&_Tumor_Hybrid"], index=["c", "a", "b"])
    return counts, pd.Index(["a", "b", "c", "d"]), audit.FEATURES, labels


def test_gate_by_barcode_and_stratum_denominators():
    x = audit.cells(*example())
    assert x.broad.tolist() == ["malignant", "unassigned", "immune", "unassigned"]
    t = audit.tabulate(x, "sample").set_index(["level", "label", "stratum"])
    a = t.loc["aggregate", "all", "one"]
    assert (a.cells, a.panel) == (2, 1)
    assert a.fraction_of_gate_cells == pytest.approx(2/3)
    assert a.fraction_of_gate_panel == .25
    b = t.loc["broad", "malignant", "one"]
    assert b.fraction_of_stratum_cells == .5
    assert b.fraction_of_stratum_panel == 1
    assert b.fraction_of_class_cells == 1
    assert np.isnan(t.loc["cluster", audit.MISSING, "positive"].fraction_of_class_panel)
    assert np.isnan(t.loc["aggregate", "all", "zero"].fraction_of_gate_cells)


def test_empty_gate_and_missing_panel():
    c, ids, genes, labels = example()
    empty = sparse.csr_matrix(c.shape, dtype=np.int64)
    tab = audit.tabulate(audit.cells(empty, ids, genes, labels), "demo")
    assert tab.fraction_of_gate_cells.isna().all()
    assert tab.fraction_of_stratum_panel.isna().all()
    with pytest.raises(ValueError):
        audit.cells(c, ids, genes[:-1], labels)
    with pytest.raises(ValueError):
        audit.cells(c, ids, genes, pd.concat([labels, labels]))


def test_scientific_notation_only_for_unique_exact_matches():
    ids = pd.Index(["200", "100", "3"])
    labels = pd.Series(["x", "y", "z"], index=["2e+02", "100", "3.1e+00"])
    resolved, n = audit.canonical_labels(ids, labels)
    assert n == 1 and resolved.index.tolist() == ["200", "100", "3.1e+00"]
    labels.loc["200"] = "y"
    with pytest.raises(ValueError):
        audit.canonical_labels(ids, labels)


def test_member_never_extracts_a_path():
    content = b"\x89HDF\r\n\x1a\n" + bytes(range(20))
    for path in ["outs/cell_feature_matrix.h5", "../cell_feature_matrix.h5"]:
        data = io.BytesIO()
        with ZipFile(data, "w", compression=ZIP_DEFLATED) as z:
            z.writestr(path, content)
        if path.startswith("outs"):
            assert audit.h5_member(data.getvalue()).read() == content
        else:
            with pytest.raises(ValueError):
                audit.h5_member(data.getvalue())
