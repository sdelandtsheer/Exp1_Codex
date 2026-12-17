from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from spaceclones import graph, benchmark, tests


def synthetic(tmp_path,seed=20):
    rng = np.random.default_rng(seed)
    n = 1200
    a = ad.AnnData(sparse.csr_matrix(rng.poisson(1.2,size=(n,9))))
    a.obsm['spatial'] = xy = rng.random((n,2))
    a.obsp['spatial_connectivities'] = graph.build(xy)
    a.obs['eligible'] = True
    a.obs['cell_type'] = 'a'
    a.uns['platform'] = 'fixture'
    path = tmp_path/'s.h5ad'
    a.write_h5ad(path)
    return benchmark.Section(path,seed)


def test_methods(tmp_path):
    section = synthetic(tmp_path)
    seed = section.seed
    check = list(section.instrument())
    assert len(check)==6
    assert all(0<=item['rate']<=.15 for item in check)
    for gen in ['fpp','fpp25','fpp50','scattered']:
        idx = section.place(None,25,gen,10,seed)
        assert all(len(set(row))==25 for row in idx)
    xy = section.s.xy[idx[0]]
    assert len(set(section.s.transplant(xy,np.random.default_rng(seed))))==25
    assert benchmark._run_section(section,'L1',pd.DataFrame(),['T1','T2','T5'],[],tmp_path)
    benchmark.outputs(pd.read_parquet(tmp_path/'clone_metrics.parquet'),tmp_path,seed)
    assert len(pd.read_parquet(tmp_path/'fpr.parquet'))>0


def test_ties():
    assert tests.mc(np.array([[0.]]),np.zeros((199,1)))[0,0]==1
    assert tests.mc(np.array([[1.]]),np.zeros((199,1)))[0,0]==.01


def test_e0():
    path = Path(__file__).resolve().parents[1]/'results/E0/tables/checks.tsv'
    comparison = pd.read_csv(path,sep='\t')
    assert len(comparison)==24 and comparison['pass'].all()
    assert (comparison.max_error_pp<=comparison.tolerance_pp).all()

def test_sparse_parity():
    rng = np.random.default_rng(42)
    x = rng.poisson(.7,(500,25)).astype(float)
    z = rng.poisson(.3,(500,25)).astype(float)
    s = sparse.csr_matrix(x)
    mask = tests.membership(np.array([rng.choice(500,25,replace=False) for _ in range(20)]),500)
    basis = np.linalg.qr(rng.normal(size=(500,6)))[0]
    np.testing.assert_allclose(tests.sparse_rank(s,mask,25),tests.t1(x,mask,25),atol=1e-10)
    np.testing.assert_allclose(tests.sparse_model(s,mask,basis,sparse.csr_matrix(z),25,mask@x),
                               tests.t6(x,mask,basis,z,25),atol=1e-9)
