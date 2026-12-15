"""Expression-blind mask sampling. Use integer positions internally."""
import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from heapq import heappop, heappush


class PlacementError(ValueError):
    """The requested sample is not geometrically feasible."""


class Sampler:
    def __init__(self, adata, eligible):
        self.ids = np.flatnonzero(eligible)
        self.xy = np.asarray(adata.obsm['spatial'],float)[self.ids]
        self.tree = cKDTree(self.xy)
        self.pitch = np.median(self.tree.query(self.xy,2)[0][:,1])
        self.graph = adata.obsp['spatial_connectivities'][self.ids][:,self.ids].tocsr()
        self.graph.eliminate_zeros()
        _, comp = connected_components(self.graph,directed=False)
        self.capacity = np.bincount(comp)[comp]
        self.n = len(self.ids)
        self.low,self.high = self.xy.min(0),self.xy.max(0)

    def growth(self, n, founders, rng):
        # Reveal one independent exponential crossing time when the first
        # endpoint settles. A reverse edge can never improve a settled time.
        queue = [(0.,int(rng.choice(founders)))]
        visited = set()
        order = []
        ind, ptr = self.graph.indices,self.graph.indptr
        while len(order)<n:
            t,i = heappop(queue)
            if i in visited:
                continue
            visited.add(i)
            order.append(i)
            for j in ind[ptr[i]:ptr[i+1]]:
                if j not in visited:
                    heappush(queue,(t+rng.exponential(),int(j)))
        return np.array(order)

    def transplant(self, template, rng, reflect=False):
        xy = np.asarray(template,float)
        center = xy.mean(axis=0)
        low,high = self.low,self.high
        for _ in range(200):
            target = self.xy[rng.integers(self.n)]
            if reflect:
                width = np.maximum(high-low,1e-10)
                pts = high-abs((xy-center+target-low)%(2*width)-width)
            else:
                theta = rng.uniform(0,2*np.pi)
                c,s = np.cos(theta),np.sin(theta)
                pts = (xy-center) @ [[c,s],[-s,c]] + target
            d,ix = self.tree.query(pts,k=min(self.n,8))
            if not reflect and np.mean(d[:,0]>2*self.pitch)>.1:
                continue
            used = set()
            output = []
            far = 0
            for point,choices,ds in zip(pts,ix,d):
                j = next((j for j in choices if j not in used),None)
                if j is None:
                    _,more = self.tree.query(point,k=min(len(used)+1,self.n))
                    j = next(j for j in np.atleast_1d(more) if j not in used)
                used.add(j)
                output.append(j)
                far += np.sum((self.xy[j]-point)**2)>4*self.pitch**2
                if not reflect and far>.1*len(pts):
                    break
            if reflect or far<=.1*len(pts):
                return np.array(output)
        raise PlacementError('No acceptable template location in 200 attempts')

    def draw(self,n,m,seed,method='scattered',delta=0.,template=None):
        rng = np.random.default_rng(seed)
        if n>=self.n:
            raise PlacementError('Insufficient controls')
        founders = np.flatnonzero(self.capacity>=n)
        if method.startswith('fpp') and not len(founders):
            raise PlacementError('No connected component large enough')
        rows = []
        for i in range(m):
            if method=='scattered':
                cells = rng.choice(self.n,n,replace=False)
            elif method in ('transplant','field_shift'):
                cells = self.transplant(template,rng,method=='field_shift')
            elif method.startswith('fpp'):
                cells = self.growth(n,founders,rng)
                if delta:
                    used = set(cells)
                    for k in np.flatnonzero(rng.random(n)<delta):
                        cand = sorted(set(self.tree.query_ball_point(self.xy[cells[k]],10*self.pitch))-used)
                        if cand:
                            used.remove(cells[k])
                            cells[k] = rng.choice(cand)
                            used.add(cells[k])
            else:
                raise ValueError(method)
            rows.append(cells)
        return np.array(rows)


def masks(adata,eligible,n_cells,n_clones,seed,method,**kwargs):
    s = Sampler(adata,eligible)
    ix = s.draw(n_cells,n_clones,seed,method,**kwargs)
    m = np.zeros((n_clones,adata.n_obs),bool)
    np.put_along_axis(m,s.ids[ix],True,axis=1)
    return m


def fpp(*args,**kwargs):
    return masks(*args,method='fpp',**kwargs)


def fpp_dispersed(*args,delta=.25,**kwargs):
    return masks(*args,method='fpp_dispersed',delta=delta,**kwargs)


def transplant(*args,template,**kwargs):
    return masks(*args,method='transplant',template=template,**kwargs)


def field_shift(*args,template,**kwargs):
    return masks(*args,method='field_shift',template=template,**kwargs)
