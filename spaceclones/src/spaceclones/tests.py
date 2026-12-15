"""Tests for a single synthetic clone. All matrices have eligible cells in rows.

Use identical reference draws for all masks of the same size within section.
The candidate masks are independent of these draws. Keep discrete ties.
"""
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


def bulk_controls(ix,total,seed):
    """Random disjoint background pools for a predictive t contrast."""
    rng = np.random.default_rng(seed)
    m,n = ix.shape
    k = min(5,(total-n)//n)
    if k<2:
        return None
    bg = np.empty((m,k,n),int)
    for i,clone in enumerate(ix):
        order = rng.choice(total,(k+1)*n,replace=False)
        bg[i] = order[~np.isin(order,clone)][:k*n].reshape(k,n)
    return membership(bg.reshape(-1,n),total)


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


class Design:
    def __init__(self, sampler, n, seed, tests, b=199):
        self.n = n
        self.s = sampler
        self.tests = tests
        self.b = b
        draws = 12000 if 'T3' in tests else b
        self.ref = membership(sampler.draw(n,draws,seed),sampler.n)
        xy = sampler.xy
        x,y = ((xy-xy.mean(0))/np.maximum(xy.std(0),1e-9)).T
        self.basis = np.linalg.qr(np.column_stack([np.ones(len(x)),x,y,x*x,x*y,y*y]))[0]

    def evaluate(self,ix,features,hetero,seed):
        s,n,tests,b = self.s,self.n,self.tests,self.b
        mask = membership(ix,s.n)
        controls = bulk_controls(ix,s.n,seed) if 'T5' in tests else None
        values = {t:[] for t in tests}
        diffs = []
        # Bound dense block size. Matrix products with the reference bank stay sparse.
        width = 128
        for start in range(0,features.shape[1],width):
            cols = slice(start,start+width)
            full = features[:,cols].tocsr()
            block = full[s.ids,:].astype(float)
            mu = np.asarray(block.sum(0)).ravel()/s.n
            obs = dense(mask@block)
            ref = dense(self.ref@block)
            diff = (obs/n-mu)*s.n/(s.n-n)
            diffs.append(diff)
            if 'T1' in tests:
                values['T1'].append(sparse_rank(block,mask,n))
            if 'T2' in tests:
                values['T2'].append(mc(obs,ref[:b]))
            if 'T3' in tests:
                # The two-group range is |clone mean - complement mean|.
                ref_range = abs(ref/n-mu)*s.n/(s.n-n)
                values['T3'].append(mc(abs(diff),ref_range,False))
                values.setdefault('score',[]).append(abs(diff)/np.maximum(1e-15,ref_range.mean(0)))
            if 'T4' in tests:
                # Unnormalised Moran numerator on the clone clique (no loops).
                # Denominator, edge count and population variance are permutation invariant.
                square = block.multiply(block)
                def cross(sums,sq):
                    return (sums-n*mu)**2-(sq-2*mu*sums+n*mu**2)
                values['T4'].append(mc(cross(obs,dense(mask@square)),
                                       cross(ref[:b],dense(self.ref[:b]@square)),False))
            if controls is not None:
                bg = dense(controls@block).reshape(len(ix),-1,block.shape[1])
                k = bg.shape[1]
                err = bg.std(1,ddof=1)*np.sqrt(1+1/k)
                t = (obs-bg.mean(1))/np.where(err>0,err,np.inf)
                values['T5'].append(2*stdtr(k-1,-abs(t)))
            if 'T6' in tests:
                values['T6'].append(sparse_model(block,mask,self.basis,(hetero@full).astype(float),n,obs))
        return np.hstack(diffs),{k:np.hstack(v) for k,v in values.items() if v}
