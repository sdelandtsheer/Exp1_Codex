"""Synthetic-only source population, edge and analytic-tail checks."""
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
from scipy import sparse, stats
from scipy.spatial.distance import cdist

from spaceclones import source_sensitivity as audit


def test_pooled_radius_and_analytic_moran():
    # Deliberately put some cells from different sections next to each other.
    # Points exactly on the radius qualify, the distant last point is isolated.
    xy = np.array([[0, 0], [100, 0], [5, 5], [145, 5], [190, 0], [999, 0]], float)
    sample = np.array(["a", "b", "a", "a", "b", "b"])
    counts = np.array([[0, 3], [3, 0], [1, 2], [6, 3], [3, 4], [500, 300]], float)
    upper, degree, cross = audit._graph(xy, sample)
    w = (cdist(xy, xy) <= 100).astype(float)
    np.fill_diagonal(w, 0)
    np.testing.assert_array_equal((upper + upper.T).toarray(), w)
    assert cross == (w * (sample[:, None] != sample[None, :])).sum()/2 > 0
    result = audit._moran(sparse.csr_matrix(counts), upper, degree)
    w = w[:-1, :-1]
    z = counts[:-1] - counts[:-1].mean(axis=0)
    n = len(z)
    s0 = w.sum()
    s1 = ((w + w.T)**2).sum()/2
    s2 = ((w.sum(0)+w.sum(1))**2).sum()
    expected = n*np.diag(z.T @ w @ z)/(s0*(z*z).sum(0))
    variance = (n*n*s1 - n*s2 + 3*s0*s0)/((n*n-1)*s0*s0) - 1/(n-1)**2
    p = stats.norm.sf(np.abs((expected + 1/(n-1))/np.sqrt(variance)))
    np.testing.assert_allclose(result.source_spatial_i, expected)
    np.testing.assert_allclose(result.source_p, p)
    np.testing.assert_allclose(result.source_q, stats.false_discovery_control(p))
    np.testing.assert_allclose(result.source_log10_q, np.log10(result.source_q))


def test_ranking_and_missing_target():
    frame = pd.DataFrame(dict(gene=audit.TARGETS, lineage_i=[.4, .2, .1],
                              protocol_spatial_i=[.2, .1, .05], source_spatial_i=[.1, .2, .3]))
    audit._ranking(frame)
    assert frame.lineage_rank_pass.all() and frame.spatial_rank_pass.all()
    assert not frame.protocol_spatial_rank_pass.any()
    frame.loc[2, "source_spatial_i"] = np.nan
    audit._ranking(frame)
    assert frame.spatial_rank_pass.isna().all()


def _fixture(root):
    raw = root / "data/raw/D2"
    processed = root / "data/processed/D2"
    out = root / "results/E5/tables"
    for path in (raw, processed, out):
        path.mkdir(parents=True)
    (root / "results/admission.tsv").write_text("dataset\tstatus\nD2\tadmitted\n")
    # Sections are interleaved. The primary table and all input matrices must
    # have identical gene order even though cells are split into section files.
    sample = np.tile(["M3-1", "M3-2", "M3-3", "M3-4"], 3)
    xy = np.column_stack([np.tile([0, 45, 600, 255], 3), np.repeat([0, 65, 130], 4)])
    subtype = np.where(np.arange(len(sample)) % 3, "Malignant", "Other")
    counts = sparse.csr_matrix(np.arange(len(sample)*3).reshape(-1, 3) % 7)
    obs = pd.DataFrame(dict(eligible=subtype == "Malignant", section_id=sample),
                       index=[f"cell{i}" for i in range(len(sample))])
    var = pd.DataFrame(index=pd.Index(audit.TARGETS))
    with h5py.File(raw / "M3_tumor_tracing.h5td", "w") as f:
        for key, value in {
            "obs/_index":obs.index.to_numpy(dtype=object), "var/_index":var.index.to_numpy(dtype=object),
            "obs/sample":pd.Categorical(sample), "obs/tumor":pd.Categorical(["1"]*len(sample)),
            "obs/cell_subtype":pd.Categorical(subtype), "layers/counts":counts,
            "obsm/spatial":xy, "obsm/spatial_grid":xy,
        }.items():
            group, name = key.split("/")
            ad.io.write_elem(f.require_group(group), name, value)
    with ad.settings.override(allow_write_nullable_strings=True):
        for sid in audit.SECTIONS:
            ix = sample == sid
            a = ad.AnnData(counts[ix], obs=obs.loc[ix].copy(), var=var.copy(), obsm={"spatial":xy[ix]})
            a.write_h5ad(processed / (sid + ".h5ad"))
    calls = out / "calls.parquet"
    pd.DataFrame(dict(study="D2", primary=True, gene=audit.TARGETS,
                      reproduced_statistic=[.4, .2, .1], spatial_statistic=[.2, .1, .05])).to_parquet(calls)
    return calls


def test_source_population_and_primary_immutability(tmp_path):
    calls = _fixture(tmp_path)
    frozen = calls.read_bytes()
    assert audit.run(tmp_path, {})[0] == "done"
    assert frozen == calls.read_bytes()
    result = pd.read_csv(calls.with_name("source_sensitivity.tsv"), sep="\t")
    assert result.population.eq(9).all() and result.sections.eq(3).all()
    assert result.spatial_cells.eq(9).all() and result.malignant_cells.eq(6).all()
    assert result.cross_section_edges.gt(0).all()
    assert result.gene.to_list() == list(audit.TARGETS)
    assert not result.exact_reproduction.any()
    assert result.lineage_rank_pass.all() and not result.protocol_spatial_rank_pass.any()


def test_reject_panel_reordering(tmp_path):
    calls = _fixture(tmp_path)
    pd.read_parquet(calls).iloc[::-1].to_parquet(calls)
    with pytest.raises(ValueError, match="panel names or order"):
        audit.run(tmp_path, {})
