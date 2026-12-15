"""Spatial connectivity in micrometres. Keep isolated cells in the graph."""
import numpy as np
from scipy.spatial import Delaunay, cKDTree
from scipy.sparse import csr_matrix


def build(xy, k=None):
    xy = np.asarray(xy, float)
    n = len(xy)
    if xy.shape != (n, 2) or not np.isfinite(xy).all() or n < 3:
        raise ValueError("Expected finite planar coordinates")
    tree = cKDTree(xy)
    if k is None:
        cutoff = 3 * np.median(tree.query(xy, k=2)[0][:, 1])
        faces = Delaunay(xy).simplices
        i, j = faces.ravel(), np.roll(faces, -1, axis=1).ravel()
        keep = np.linalg.norm(xy[i] - xy[j], axis=1) <= cutoff
        i, j = i[keep], j[keep]
    else:
        k = min(k, n-1)
        i = np.repeat(np.arange(n), k)
        j = tree.query(xy, k=k+1)[1][:, 1:].ravel()
    adj = csr_matrix((np.ones(len(i), np.float32), (i, j)), shape=(n, n))
    adj.setdiag(0)
    adj.eliminate_zeros()
    adj.data.fill(1)
    return adj.maximum(adj.T).tocsr()
