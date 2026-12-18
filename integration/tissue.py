"""Read tiny panels from the historical caches or public Xenium files."""

from pathlib import Path
import gzip
import io
import hashlib
import numpy as np
import h5py
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import rankdata

I = Path(__file__).resolve().parent
OLD = I.parent / "spaceclones"
RAW = I / "local/geo"
PANEL = ["CD4", "CD8A", "MS4A1", "CLDN4", "EPCAM", "KRT8"]
FEATURES = [
    "panel",
    *PANEL[:3],
    "epithelial",
    "depth",
    "normalized",
    "log",
    "shuffled",
    "nuclear",
    "ranks",
]


def seed(*keys):
    s = "|".join(map(str, (20261218, *keys)))
    return int.from_bytes(hashlib.sha256(s.encode()).digest()[:8], "big")


def rng(*keys):
    return np.random.default_rng(seed(*keys))


def digest(arr):
    return hashlib.sha256(np.ascontiguousarray(arr).tobytes()).hexdigest()


def vector(a):
    if isinstance(a, h5py.Dataset):
        return a.asstr()[:]
    if "codes" in a:
        return vector(a["categories"])[a["codes"][:]]
    return a["values"].asstr()[:]


def select(m, genes, keep=None):
    """Stream CSR rows so the large bead and bin matrices need not fit in RAM."""
    names = [str(g).upper() for g in genes]
    idx = np.array([names.index(g) if g in names else -1 for g in PANEL])
    ptr = m["indptr"][:].astype(np.int64)
    x = np.zeros((len(ptr) - 1, len(PANEL) + 1), np.float64)
    for i in range(0, len(x), 8000):
        j = min(i + 8000, len(x))
        part = slice(ptr[i], ptr[j])
        a = sparse.csr_matrix(
            (m["data"][part], m["indices"][part], ptr[i : j + 1] - ptr[i]),
            shape=(j - i, len(names)),
        )
        x[i:j, :-1] = a[:, np.maximum(idx, 0)].toarray() * (idx >= 0)
        x[i:j, -1] = np.asarray((a if keep is None else a[:, keep]).sum(axis=1)).ravel()
    assert np.all(x >= 0) and np.all(x == x.astype(int))
    return x, idx


def read(key):
    d, s = key.split("/")
    nuclear = None
    if d == "B":
        p = next(RAW.glob(s + "*.h5"))
        with h5py.File(p) as f:
            a = f["matrix"]
            x, idx = select(
                a,
                vector(a["features/name"]),
                vector(a["features/feature_type"]) == "Gene Expression",
            )
            ids = vector(a["barcodes"])
        with gzip.open(next(RAW.glob(s + "*.gz")), "rb") as g:
            t = pd.read_parquet(
                io.BytesIO(g.read()), columns=["cell_id", "x_centroid", "y_centroid"]
            )
        t.index = t.cell_id.astype(str)
        assert t.index.is_unique and pd.Index(ids).is_unique
        xy = t.loc[ids, ["x_centroid", "y_centroid"]].to_numpy(float)
        eligible = x[:, 4:6].sum(1) > 0
        types = np.zeros(len(x), int)
    else:
        p = OLD / "data/processed" / d / (s + ".h5ad")
        with h5py.File(p) as f:
            a = f["var"]
            genes = vector(a[a.attrs["_index"]])
            x, idx = select(f["X"], genes)
            xy = f["obsm/spatial"][:].astype(float)
            eligible = f["obs/eligible"][:].astype(bool)
            types = pd.factorize(vector(f["obs/cell_type"]))[0]
            if "layers/nuclear" in f:
                nuclear = select(f["layers/nuclear"], genes)[0][:, :3].sum(1)
    assert np.isfinite(xy).all()
    return xy, x, eligible, types, nuclear, idx


def templates():
    """Use the smallest of the size-qualified outlines in each source animal."""
    a = pd.read_parquet(OLD / "results/E1/tables/shape_templates.parquet")
    b = pd.read_parquet(
        I / "archive/Exp1_Claude/spaceclones/results/E1/tables/shape_templates.parquet"
    )
    out = {}
    for n in [25, 100, 400]:
        for src in ["M2", "M3"]:
            z = a[
                (a.sample_id == src) & a.label.str.startswith("clade") & (a.n_cells >= n)
            ].sort_values(["n_cells", "clone_id"])
            row = z.iloc[0]
            with h5py.File(OLD / f"data/processed/D2/{row.section_id}.h5ad") as f:
                xy = f["obsm/spatial"][:][f["obs/eligible"][:].astype(bool)]
            pitch = np.median(cKDTree(xy).query(xy, 2)[0][:, 1])
            out[src, n] = np.stack(row.xy) / pitch
        z = b[(b.dataset == "D6") & (b.n_cells >= n)]
        for j, (_, sub) in enumerate(
            sorted(z.groupby("template_id"), key=lambda kv: (len(kv[1]), kv[0]))[:2]
        ):
            out["KP" + str(j), n] = sub[["x", "y"]].to_numpy(float)
    return out


class Tissue:
    def __init__(self, key, data, rule="base"):
        xy, x, eligible, types, nuclear, idx = data
        self.key = key
        self.rule = rule
        self.missing = ",".join(np.array(PANEL)[idx < 0])
        if rule == "expanded":
            eligible = np.ones(len(x), bool)
        if rule == "epithelial":
            eligible = x[:, 4:6].sum(1) > 0
        self.ids = np.flatnonzero(eligible)
        self.n = len(self.ids)
        self.total = len(eligible)
        self.has_nucleus = nuclear is not None
        self.control = "CLDN4" if idx[3] >= 0 else "EPCAM"
        if self.n < 1000 or np.any(idx[:3] < 0):
            return
        pos = xy[eligible]
        self.pitch = float(np.median(cKDTree(pos).query(pos, 2)[0][:, 1]))
        assert self.pitch > 0
        self.xy = np.ascontiguousarray((pos - pos.min(0)) / self.pitch)
        self.span = self.xy.max(0)
        self.tree = cKDTree(self.xy)
        dist, near = self.tree.query(self.xy, 7)
        self.near = near[:, 1:].astype("i4")
        self.dist = dist[:, 1:]
        self.bound = np.minimum(self.xy, self.span - self.xy).min(1)
        self.edge = np.min(self.dist, axis=1)
        self.x = x = x[eligible]
        self.raw = x[:, :3].copy()
        depth = x[:, -1]
        self.depth_bin = np.searchsorted(
            np.quantile(depth, np.arange(0.1, 1, 0.1)), depth, side="left"
        )
        bins = self.depth_bin + types[eligible] * 10
        panel = self.raw.sum(1)
        shuffled = panel.copy()
        mix = rng(key, rule, "shuffle")
        for k in np.unique(bins):
            ix = np.flatnonzero(bins == k)
            shuffled[ix] = mix.permutation(panel[ix])
        norm = panel / np.maximum(depth, 1)
        log = np.log1p(self.raw * np.median(depth[depth > 0]) / np.maximum(1, depth[:, None])).sum(
            1
        )
        self.y = np.ascontiguousarray(
            np.column_stack(
                [
                    panel,
                    self.raw,
                    x[:, 3 if idx[3] >= 0 else 4],
                    depth,
                    norm,
                    log,
                    shuffled,
                    nuclear[eligible] if self.has_nucleus else np.zeros(len(x)),
                    rankdata(panel),
                ]
            )
        )
        self.sha = digest(np.column_stack([self.ids, self.xy, self.y]))
        self.smooth = (self.raw + self.raw[self.near].sum(1)) / 7
        self.weights = np.minimum(1, 3 / np.maximum(self.dist, 1e-10))
