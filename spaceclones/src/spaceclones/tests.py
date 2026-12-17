"""Tests for a single synthetic clone. All matrices have eligible cells in rows.

Use identical reference draws for all masks of the same size within section.
The candidate masks are independent of these draws. Keep discrete ties.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryFile

from numba import njit
import numpy as np
from scipy import stats, sparse
from scipy.special import ndtr, stdtr


def membership(ix, total):
    rows,n = ix.shape
    return sparse.csr_matrix((np.ones(rows*n),ix.ravel(),np.arange(rows+1)*n),
                             shape=(rows,total))


def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def mc(obs, reference, two=True):
    """Finite-sample ranks including the observed draw, inclusive on ties."""
    out = np.empty_like(obs,dtype=float)
    b = len(reference)
    for j in range(obs.shape[1]):
        a = np.sort(reference[:,j])
        lo = 1+np.searchsorted(a,obs[:,j],side='right')
        hi = b+1-np.searchsorted(a,obs[:,j],side='left')
        out[:,j] = (2*np.minimum(lo,hi) if two else hi)/(b+1)
    return np.minimum(1,out)


def t1(x, mask, n):
    ranks = stats.rankdata(x,axis=0)
    # Finite-population variance includes the exact tie adjustment.
    scale = np.sqrt(n*(1-n/len(x))*ranks.var(axis=0,ddof=1))
    u = mask@ranks - n*(len(x)+1)/2
    return 2*ndtr(-np.abs(u)/np.where(scale>0,scale,np.inf))


def t6(x, mask, basis, z, n):
    """Partial out a quadratic spatial trend and gene-specific neighbour count."""
    z = z - basis@(basis.T@z)
    z /= np.maximum(1e-10,np.linalg.norm(z,axis=0))
    y = x-basis@(basis.T@x)
    y -= z*(y*z).sum(0)
    d2 = n-((mask@basis)**2).sum(1)[:,None]-(mask@z)**2
    df = len(y)-basis.shape[1]-2
    dy = mask@y
    denom = d2*(y*y).sum(0)-dy**2
    t = np.divide(abs(dy)*np.sqrt(df),np.sqrt(np.maximum(0,denom)),
                  out=np.zeros_like(dy),where=denom>1e-10)
    return 2*stdtr(df,-t)


def bulk_controls(ix,total,seed,*,indices=False):
    """Random disjoint background pools for a predictive t contrast."""
    rng = np.random.default_rng(seed)
    m,n = ix.shape
    k = min(5,(total-n)//n)
    if k<2:
        return None
    bg = np.empty((m,k,n),np.int32)
    for i,clone in enumerate(ix):
        order = rng.choice(total,(k+1)*n,replace=False)
        bg[i] = order[~np.isin(order,clone)][:k*n].reshape(k,n)
    bg = bg.reshape(-1,n)
    return bg if indices else membership(bg,total)


def sparse_rank(block,mask,n):
    """Midrank scores relative to the zero tie, without densifying zeros."""
    x = block.tocsc(copy=True)
    total = x.shape[0]
    x.eliminate_zeros()
    for j in range(x.shape[1]):
        start,stop = x.indptr[j:j+2]
        zeros = total-(stop-start)
        x.data[start:stop] = stats.rankdata(x.data[start:stop])+(zeros-1)*.5
    mu = np.asarray(x.sum(0)).ravel()/total
    ss = np.asarray(x.power(2).sum(0)).ravel()-total*mu**2
    scale = np.sqrt(n*(1-n/total)*np.maximum(0,ss)/(total-1))
    u = dense(mask@x)-n*mu
    return 2*ndtr(-abs(u)/np.where(scale>0,scale,np.inf))


def sparse_model(block,mask,basis,z,n,obs):
    """Frisch–Waugh–Lovell with a separate nuisance vector for every outcome."""
    h = mask@basis
    beta = (block.T@basis).T
    dz = (z.T@basis).T
    def colprod(x,y):
        return np.asarray(x.multiply(y).sum(0)).ravel()
    norm2 = colprod(z,z)-(dz*dz).sum(0)
    denom = np.sqrt(np.where(norm2>1e-8,norm2,np.inf))
    yz = (colprod(block,z)-(beta*dz).sum(0))/denom
    hz = (dense(mask@z)-h@dz)/denom
    dy = obs-h@beta-hz*yz
    d2 = n-(h*h).sum(1)[:,None]-hz**2
    y2 = colprod(block,block)-(beta*beta).sum(0)-yz**2
    df = block.shape[0]-basis.shape[1]-1-(norm2>1e-8).astype(int)
    resid = d2*y2-dy**2
    t = np.divide(abs(dy)*np.sqrt(df),np.sqrt(np.maximum(0,resid)),
                  out=np.zeros_like(dy),where=resid>1e-10)
    return 2*stdtr(df,-t)


@njit(nogil=True)
def _gather(cols, ptr, values, rows, out):
    """Direct sparse row sums avoid allocating a dense product in CSR first."""
    for r in range(len(rows)):
        for i in rows[r]:
            for k in range(ptr[i], ptr[i + 1]):
                out[r, cols[k]] += values[k]


def _totals(block, indices, pool):
    out = np.zeros((len(indices), block.shape[1]), dtype=np.float64)
    args = block.indices, block.indptr, block.data
    if indices.size < 300_000:
        _gather(*args, indices, out)
    else:
        # Disjoint result rows and unchanged order within every resample.
        jobs = [pool.submit(_gather, *args, part, dest)
                for part, dest in zip(np.array_split(indices, 4), np.array_split(out, 4))]
        for job in jobs:
            job.result()
    return out


def _buffer(shape, disk):
    if not disk:
        return np.empty(shape, dtype=np.float64)
    # The OS releases the temporary backing file once the last view closes.
    work = Path(__file__).resolve().parents[2] / "data/processed/.work"
    work.mkdir(parents=True, exist_ok=True)
    with TemporaryFile(dir=work) as f:
        return np.memmap(f, mode="w+", shape=shape, dtype=np.float64)


class Design:
    def __init__(self, sampler, n, seed, tests, b=199):
        self.n = n
        self.s = sampler
        self.tests = tests
        self.b = b
        draws = 12000 if 'T3' in tests else b
        self._indices = sampler.draw(n,draws,seed).astype(np.int32,copy=False)
        xy = sampler.xy
        x,y = ((xy-xy.mean(0))/np.maximum(xy.std(0),1e-9)).T
        self.basis = np.linalg.qr(np.column_stack([np.ones(len(x)),x,y,x*x,x*y,y*y]))[0]

    @property
    def ref(self):
        """Sparse reference membership for callers that request it."""
        return membership(self._indices,self.s.n)

    def evaluate(self,ix,features,hetero,seed):
        with ThreadPoolExecutor(max_workers=4) as pool:
            return self._evaluate(ix,features,hetero,seed,pool)

    def _evaluate(self,ix,features,hetero,seed,pool):
        s,n,tests,b = self.s,self.n,self.tests,self.b
        mask = membership(ix,s.n)
        controls = bulk_controls(ix,s.n,seed,indices=True) if 'T5' in tests else None
        names = [t for t in tests if t in ('T1','T2','T3','T4','T6')
                 or (t=='T5' and controls is not None)]
        if 'T3' in tests:
            names.append('score')
        # Allocate each matrix once. Wide panels can require several GiB
        # for the outputs alone, before BH adjustment and state changes.
        shape = len(ix),features.shape[1]
        disk = (len(names)+1)*shape[0]*shape[1]*8 > 384*2**20
        values = {t:_buffer(shape,disk) for t in names}
        diffs = _buffer(shape,disk)
        need_ref = any(t in tests for t in ('T2','T3','T4'))
        width = 128
        for start in range(0,features.shape[1],width):
            cols = slice(start,start+width)
            full = features[:,cols].tocsr()
            block = full[s.ids,:].astype(float)
            mu = np.asarray(block.sum(0)).ravel()/s.n
            obs = dense(mask@block)
            if need_ref:
                ref = _totals(block,self._indices,pool)
            diff = (obs/n-mu)*s.n/(s.n-n)
            diffs[:,cols] = diff
            if 'T1' in tests:
                values['T1'][:,cols] = sparse_rank(block,mask,n)
            if 'T2' in tests:
                values['T2'][:,cols] = mc(obs,ref[:b])
            if 'T3' in tests:
                # The two-group range is |clone mean - complement mean|.
                ref_range = abs(ref/n-mu)*s.n/(s.n-n)
                values['T3'][:,cols] = mc(abs(diff),ref_range,False)
                values['score'][:,cols] = abs(diff)/np.maximum(1e-15,ref_range.mean(0))
            if 'T4' in tests:
                # Unnormalised Moran numerator on the clone clique (no loops).
                # Denominator, edge count and population variance are permutation invariant.
                square = block.multiply(block)
                def cross(sums,sq):
                    return (sums-n*mu)**2-(sq-2*mu*sums+n*mu**2)
                values['T4'][:,cols] = mc(cross(obs,dense(mask@square)),
                                          cross(ref[:b],_totals(square,self._indices[:b],pool)),False)
            if controls is not None:
                bg = _totals(block,controls,pool).reshape(len(ix),-1,block.shape[1])
                k = bg.shape[1]
                err = bg.std(1,ddof=1)*np.sqrt(1+1/k)
                t = (obs-bg.mean(1))/np.where(err>0,err,np.inf)
                values['T5'][:,cols] = 2*stdtr(k-1,-abs(t))
            if 'T6' in tests:
                values['T6'][:,cols] = sparse_model(block,mask,self.basis,(hetero@full).astype(float),n,obs)
        return diffs,values
