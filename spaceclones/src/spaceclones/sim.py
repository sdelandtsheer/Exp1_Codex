"""Index-based replication. Share the lattice primitives, replace the test loops.
Store one row per independent tissue and endpoint for uncertainty estimation.
"""
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from . import sim_reference as ref


def test(idx, x, eligible):
    y = x[eligible]
    n = idx.shape[1]
    d = x[idx].mean(1) - y.mean()
    se = np.sqrt(y.var(ddof=1) / n * (len(y)-n)/(len(y)-1))
    p = 2*ndtr(-abs(d)/se) if se else np.ones(len(d))
    rank = 2 * min(np.sum(d <= d[0]), np.sum(d >= d[0]))/len(d)
    return p, min(rank, 1.), d


def run(root, seed):
    t = time.process_time()
    out = root/'results/E0/tables'
    ref.rng = rng = np.random.default_rng(seed+1)
    results, shapes = [], []
    nb = np.stack(ref.NB, axis=-1)
    for arch in ref.ARCH:
        for i in range(ref.R):
            while True:
                s = ref.make_tissue(arch)
                order = ref.grow_orders(s, ref.M)
                if order is not None:
                    break
            keys = rng.random((ref.M, ref.N))
            keys[:, s] = 3
            # Keep Appendix A's size-100 draw. Other sizes use the same priorities.
            controls = {n: np.argpartition(keys, n-1, axis=1)[:, :n] for n in ref.SIZES}
            for n in ref.SIZES:
                for gen, cells in [('fpp',order[:,:n]),('scattered',controls[n])]:
                    mask = np.zeros_like(keys, bool)
                    np.put_along_axis(mask,cells,True,axis=1)
                    same = mask[np.arange(ref.M)[:,None,None],nb[cells]].mean((1,2))
                    shapes.append(pd.DataFrame(dict(arch=arch, tissue=i, n_cells=n,
                                                    generator=gen, same_clone_frac=same)))
            for g, kind in ref.GENES:
                baseline = 2*g if kind=='10x' else 0
                x = np.where(s,rng.poisson(20*g,ref.N),
                             rng.poisson(baseline,ref.N) if baseline else 0)
                for rho in ref.RHOS:
                    y = ref.spill(x,rho)
                    if arch=='regional' and i==0 and g==5 and kind=='marker' and rho==.1:
                        cells = np.arange(ref.N)
                        pd.DataFrame(dict(x=cells%ref.W, y=cells//ref.W, stroma=s,
                            compact=np.isin(cells,order[0,:100]), scattered=np.isin(cells,controls[100][0]),
                            counts=y)).to_csv(out/'map.tsv',sep='\t',index=False)
                    for n in ref.SIZES:
                        p, q, d = test(order[:,:n],y,~s)
                        pc = test(controls[n],y,~s)[0]
                        results.append((arch,i,g,kind,rho,n,0.,np.mean(p<=.05),p[0]<=.05,
                                        q<=.05,np.mean(pc<=.05),pc[0]<=.05,np.mean((p<=.05)&(d<0))))
                if (g,kind)==(5,'10x'):
                    for effect in ref.EFFECTS:
                        y = x.copy()
                        y[np.sort(order[0,:100])] += rng.poisson(effect*baseline,100)
                        p,q,_ = test(order[:,:100],ref.spill(y,.1),~s)
                        results.append((arch,i,g,kind,.1,100,effect,np.nan,p[0]<=.05,q<=.05,
                                        np.nan,np.nan,np.nan))
        print(arch,time.process_time()-t,flush=True)
    pd.concat(shapes,ignore_index=True).to_parquet(out/'geometry.parquet',index=False)
    df = pd.DataFrame(results,columns='arch tissue genes kind rho size effect naive first geometry scattered scattered_first lower'.split())
    df.to_parquet(out/'tissues.parquet',index=False)
    (out/'port.json').write_text(json.dumps(dict(seed=seed+1,cpu_seconds=time.process_time()-t)))


if __name__=='__main__':
    run(Path.cwd(),ref.SEED)
