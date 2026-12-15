import gzip

import anndata as ad
import numpy as np
import pytest

from spaceclones import admission, io, reanalysis


def test_no_script_formats_or_unsafe_names(tmp_path):
    with pytest.raises(admission.AdmissionError):
        admission.download(tmp_path, {}, "D2", {"name":"../elsewhere","url":"https://invalid/"})
    with pytest.raises(admission.AdmissionError):
        admission.download(tmp_path, {}, "D2", {"name":"test.tsv","url":"file:///not-public"})
    with pytest.raises(admission.AdmissionError):
        io.counts(np.array([[.15]]))


@pytest.mark.parametrize("axis",[0,1])
def test_grouped_market_joins_identifiers(tmp_path, axis):
    def write(suffix, text):
        path = tmp_path / ("GSM123_ABC-" + suffix + ".gz")
        with gzip.open(path,"wt") as f:
            f.write(text)
        return path
    write("barcodes.tsv", "a\nb\nc\nd\n")
    write("barcodes_pos.tsv", "b\t1\t1\na\t1\t0\nc\t0\t1\nd\t0\t0\n")
    write("features.tsv", "1\tA\n2\tB\n3\tC\n")
    triples = [(1,2,2), (3,2,4), (1,4,5), (3,4,7)]
    triples.sort(reverse=True,key=lambda v:v[axis])
    triples = "".join("%d\t%d\t%d\n"%v for v in triples)
    m = write("matrix.mtx", "%%MatrixMarket matrix coordinate real general\n%\n3 4 4\n"+triples)
    io.darlin_section(tmp_path,m)
    a = ad.read_h5ad(tmp_path / "data/processed/D7/GSM123.h5ad")
    z = a[list("abcd"),list("ABC")]
    np.testing.assert_array_equal(z.X.toarray(),[[0,0,0],[2,0,4],[0,0,0],[5,0,7]])
    np.testing.assert_allclose(z.obsm["spatial"][1],[.34,.34])


def test_moran_clique_sums_and_matching():
    groups = np.repeat(np.arange(4),4)
    numerator,degree = reanalysis._members(groups)
    x = np.arange(32,dtype=float).reshape(16,2)
    x -= x.mean(0)
    adjacency = groups[:,None]==groups[None,:]
    np.fill_diagonal(adjacency,False)
    np.testing.assert_array_equal(degree,adjacency.sum(1))
    np.testing.assert_allclose(numerator(x),(x*(adjacency@x)).sum(0))
    section = np.repeat([0,1],8)
    pairs = reanalysis._pairs(x,section,groups,np.zeros_like(x),seed=12)
    i,j = pairs.T
    assert len(set(pairs.ravel())) == 16
    assert np.all(groups[i]!=groups[j])
    assert np.all(section[i]==section[j])
    score,p,q,_ = reanalysis._moran(x,numerator,degree,seed=12,pairs=pairs,draws=199)
    assert np.all((q>=p) & (p>=.005) & (p<=1))
    np.testing.assert_allclose(score,(x*(adjacency@x)).sum(0) / (x*x).sum(0)/3)


def test_spatial_graph_does_not_cross_sections():
    coords = np.array([[0,0],[0,100],[0,0],[0,101]],float)
    graph, degree = reanalysis._spatial(coords,np.repeat([0,1],2))
    assert graph.nnz == 1
    assert graph[0,1] == 1
    np.testing.assert_array_equal(degree,[1,1,0,0])
