"""Admission checks independent of deposited datasets and the network."""
import io
import zipfile

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spaceclones import xenium
from spaceclones.admission import AdmissionError


def test_centroid_transfer_aligns_genes_and_abstains():
    ref = ad.AnnData(
        sparse.csr_matrix([[2, 0, 0], [3, 0, 0], [0, 10, 0]]),
        obs=pd.DataFrame({"cell_type": ["immune", "immune", "malignant"]}, index=list("abc")),
        var=pd.DataFrame(index=list("ABC")),
    )
    x = sparse.csr_matrix([[42, 0, 0, 3], [0, 1, 0, 0], [50, 0, 0, 0]])
    config = {"admission": {"transfer_log1p_shared_library": 10000,
                            "transfer_min_correlation": 0.2}}
    labels, r = xenium.transfer(x, pd.Index(list("DBCA")), ref, config)
    assert labels.tolist() == ["immune", "malignant", "unassigned"]
    np.testing.assert_allclose(r, [1, 1, 0], atol=1e-5)
    assert xenium._broad("Invasive_Tumor") == "malignant"
    assert xenium._broad("T_Cell_&_Tumor_Hybrid") == "unassigned"


def test_alignment_preserves_matrix_order_and_requires_coordinates():
    x = sparse.eye(2)
    cells = pd.DataFrame({"x_centroid": [0., 1.], "y_centroid": [8., 7.]}, index=["a", "b"])
    args = (x, pd.Index(["b", "a"]), pd.Index(["A", "B"]))
    *_, xy = xenium._aligned(*args, cells)
    np.testing.assert_array_equal(xy, [[1., 7.], [0., 8.]])
    with pytest.raises(AdmissionError):
        xenium._aligned(*args, cells.iloc[:1])
    with pytest.raises(ValueError):
        xenium._validate(sparse.csr_matrix([[0., 1.5]]))


def test_zip_range_extraction_retains_original_member_bytes(tmp_path, monkeypatch):
    source = io.BytesIO()
    with zipfile.ZipFile(source, "w") as archive:
        archive.writestr("ignore.bin", bytes(145000))
        archive.writestr("dataset/data.csv", b"x,y\n1,2\n", compress_type=zipfile.ZIP_DEFLATED)
    payload = source.getvalue()

    def fetch(root, config, dataset, entry):
        start, end = map(int, entry["range"].split("=")[1].split("-"))
        p = root / entry["name"]
        p.write_bytes(payload[start:end+1])
        return p

    monkeypatch.setattr(xenium, "download", fetch)
    spec = {"name": "archive.zip", "size": len(payload), "version": "v1"}
    member = xenium._member(tmp_path, {}, "S2", spec, "data.csv")
    assert member.read() == b"x,y\n1,2\n"
    with pytest.raises(AdmissionError):
        xenium._member(tmp_path, {}, "S2", spec, "missing.csv")


def test_nuclear_subset_uses_quality_and_assignment():
    section = ad.AnnData(sparse.csr_matrix([[2, 0], [1, 0]]),
                         obs=pd.DataFrame(index=["a", "b"]), var=pd.DataFrame(index=["A", "B"]))
    source = io.BytesIO()
    pd.DataFrame(dict(cell_id=[b"a", b"a", b"b", b"b", b"unassigned"],
                      feature_name=[b"A"]*5, qv=[20, 19, 30, 30, 30],
                      overlaps_nucleus=[1, 1, 1, 0, 1])).to_parquet(source)
    cfg = {"admission": {"xenium_transcript_min_qv": 20}}
    nuclear = xenium._nucleus_counts(source, section, cfg)
    np.testing.assert_array_equal(nuclear.toarray(), [[1, 0], [1, 0]])
    section.X = sparse.csr_matrix(section.shape, dtype=np.int32)
    with pytest.raises(ValueError):
        xenium._nucleus_counts(source, section, cfg)
