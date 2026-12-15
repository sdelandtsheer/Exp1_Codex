"""T7. Restrict the comparison to a mask and its immediate non-eligible neighbours."""
import warnings

import numpy as np
import pandas as pd
from scipy import sparse


def interactions(section, indices, seed, state='released'):
    import anndata as ad
    import liana as li
    s,a = section.s,section.adata
    ids = s.ids[indices]
    adj = a.obsp['spatial_connectivities']
    other = np.unique(adj[ids].indices)
    other = other[~a.obs.eligible.to_numpy(bool)[other]]
    labels = a.obs.cell_type.astype('string').fillna('unassigned').to_numpy(str)[other]
    counts = pd.Series(labels).value_counts()
    groups = counts[counts>=5].index.difference(['unassigned','unknown',''])
    if len(groups)==0:
        return [dict(target='',tested=0,calls=0,status='no_adjacent_group')]
    keep = np.isin(labels,groups)
    ix = np.r_[ids,other[keep]]
    raw = section.raw if state=='released' else sparse.csr_matrix(a.layers[state])
    x = raw[ix].astype(np.float32)
    y = sparse.diags(10000/np.maximum(np.asarray(x.sum(1)).ravel(),1))@x
    y.data = np.log1p(y.data)
    obj = ad.AnnData(y.tocsr(),var=a.var[[]].copy())
    obj.obs['group'] = pd.Categorical(['clone']*len(ids)+labels[keep].tolist())
    resource = 'mouseconsensus' if section.dataset in ['D2','D3','D4','D6','D7'] else 'consensus'
    pairs = pd.DataFrame(dict(source=['clone']*len(groups),target=groups.tolist()))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FutureWarning)
        result = li.mt.cellphonedb(obj,groupby='group',groupby_pairs=pairs,resource_name=resource,
                                  seed=seed,inplace=False,verbose=False)
    return [dict(target=t,tested=int((result.target==t).sum()),
            calls=int(((result.target==t)&(result.cellphone_pvals<=.05)).sum()),status='ok')
            for t in groups]
