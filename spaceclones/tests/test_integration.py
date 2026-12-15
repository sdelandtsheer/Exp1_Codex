from pathlib import Path
import json
import shutil
import numpy as np
import pandas as pd
import yaml
import anndata as ad
from scipy import sparse
from spaceclones import controller,graph


def test_synthetic_run(tmp_path,monkeypatch):
    """Smoke test through the instrument and gates with a small synthetic cohort only."""
    from spaceclones import benchmark
    root = Path(__file__).resolve().parents[1]
    for f in ('reports/ENVIRONMENT.md','requirements.txt','config.yaml','results/E0/tables/summary.tsv',
              'results/E0/tables/checks.tsv','results/E0/tables/map.tsv','results/E0/tables/reference_local.json',
              'results/EL/bibliography.tsv','results/EL/screen.json'):
        (tmp_path/f).parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(root/f,tmp_path/f)
    rng = np.random.default_rng(900)
    n=1600
    xy = rng.uniform(size=(n,2))*40
    types = np.where(xy[:,0]<32,'a','b')
    x = rng.poisson(1.7,(n,25))
    x[:,0]=np.where(types=='b',rng.poisson(9,n),0)
    a=ad.AnnData(sparse.csr_matrix(x))
    a.obs['eligible']=types=='a'
    a.obs['cell_type']=types
    a.obs['section_id']='synthetic'
    a.obs['sample_id']='one'
    a.obs['clone_id']=pd.Categorical(np.where(xy[:,0]<5,'group','rest'))
    a.uns['platform']='simulation'
    a.obsm['spatial']=xy
    a.obsp['spatial_connectivities']=graph.build(xy)
    (tmp_path/'data/processed/S1').mkdir(parents=True)
    a.write_h5ad(tmp_path/'data/processed/S1/synthetic.h5ad')
    meta=tmp_path/'results/DATA/tables'
    meta.mkdir(parents=True)
    (meta/'S1.json').write_text(json.dumps(dict(dataset='S1',status='admitted',clones=0,
        cells=n,eligible=int((types=='a').sum()),flags='',sections=1,source='synthetic')))
    s=controller.initialize()
    s['steps']={k:dict(status='done') for k in ['SETUP','E0','DATA']}
    controller.save(tmp_path,s)
    monkeypatch.setitem(benchmark.LEVELS,'L3',([100],['scattered','fpp'],8,1))
    result=controller.run(root=tmp_path)
    assert result['outcome']!='F_INTERNAL',result['steps']
    assert result['steps']['E3']['status']=='done',result['steps']
    assert result['steps']['FINALISE']['status']=='done'
    assert not list((tmp_path/'results/FINALISE/logs').glob('*.txt'))
    assert (tmp_path/'reports/MANUSCRIPT.pdf').exists()
    assert result['route']=='NO_CLONES'
