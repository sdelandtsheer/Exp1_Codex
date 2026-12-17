"""E1. Clone-level summaries on the full section graph, with label sensitivity.

The fraction denominator includes neighbours outside the eligible population.
Only the random-labelling reference is restricted to eligible cells. Confidence
filtering masks labels without deleting cells or changing the graph.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from . import graph

KEY = ["dataset", "platform", "sample_id", "section_id", "label", "clone_id"]
METRICS = ["n_cells", "same_clone_frac", "hetero_frac", "n_components",
           "gyration_ratio", "join_count_z", "isolates", "local_density"]


@dataclass(frozen=True)
class Joins:
    """Exact random-labelling moments for an undirected, simple graph."""

    population: int
    edges: int
    adjacent_pairs: int

    @classmethod
    def from_degrees(cls, degrees):
        d = np.asarray(degrees, dtype=np.int64)
        return cls(len(d), int(d.sum()) // 2, int(d @ (d - 1)) // 2)

    def zscore(self, n, observed):
        N, m, shared = self.population, self.edges, self.adjacent_pairs
        if not 0 <= n <= N:
            raise ValueError("Invalid clone size for the eligible population")
        if n < 2 or n == N or not m:
            return np.nan
        # Two unordered edges have either three or four distinct endpoints.
        p2 = (n / N) * ((n - 1) / (N - 1))
        p3 = p2 * (n - 2) / (N - 2) if n >= 3 else 0
        p4 = p3 * (n - 3) / (N - 3) if n >= 4 else 0
        disjoint = m * (m - 1) // 2 - shared
        second = m * p2 + 2 * (shared * p3 + disjoint * p4)
        variance = second - (m * p2) ** 2
        if variance <= 32 * np.finfo(float).eps * second:
            return np.nan
        return (observed - m * p2) / np.sqrt(variance)


def _ratio(num, den):
    return np.divide(num, den, out=np.full(len(num), np.nan), where=den > 0)


def _average(values):
    finite = values[np.isfinite(values)]
    return finite.mean() if len(finite) else np.nan


def local_density(xy, k):
    """Planar Poisson density estimator using the kth other centroid."""
    k = min(len(xy) - 1, k)
    if k < 2:
        raise ValueError("Density requires at least two neighbours")
    d = cKDTree(xy).query(xy, k=[k + 1])[0].ravel()
    return _ratio(np.full(len(d), k - 1), np.pi * d**2)


def measure(xy, graph_matrix, cell_type, eligible, density, labels, min_size=10):
    """Yield (label, member indices, metrics) for one disjoint partition."""
    a = csr_matrix(graph_matrix, copy=True)
    a.setdiag(0)
    a.eliminate_zeros()
    a = a.maximum(a.T).tocsr()
    i, j = a.nonzero()
    size = len(xy)
    eligible = np.asarray(eligible, bool)
    lab, names = pd.factorize(pd.Series(labels).where(eligible))
    degree = np.diff(a.indptr)
    mask = (lab[i] >= 0) & (lab[i] == lab[j])
    within = csr_matrix((np.ones(mask.sum(), bool), (i[mask], j[mask])), shape=a.shape)
    same = np.diff(within.indptr)
    components = connected_components(within, directed=False)[1]
    same_frac = _ratio(same, degree)
    types = pd.Series(cell_type).astype("string")
    known = ~types.str.lower().isin(["unknown", "unassigned", ""])
    type_id = pd.factorize(types.where(known))[0]
    typed = (type_id[i] >= 0) & (type_id[j] >= 0)
    other = typed & (type_id[i] != type_id[j])
    hetero = _ratio(np.bincount(i[other], minlength=size),
                    np.bincount(i[typed], minlength=size))
    induced_degrees = np.bincount(i[eligible[j]], minlength=size)[eligible]
    ref = Joins.from_degrees(induced_degrees)
    order = np.argsort(lab, kind="stable")
    bounds = np.searchsorted(lab[order], np.arange(len(names) + 1))
    for label, lo, hi in zip(names, bounds[:-1], bounds[1:]):
        if hi - lo < min_size:
            continue
        members = order[lo:hi]
        n = len(members)
        points = xy[members]
        radius = np.sqrt(np.square(points - points.mean(axis=0)).sum() / n)
        rho = _average(density[members])
        # A uniform disc has mean squared distance to its centre R² / 2.
        disc_gyration = np.sqrt(n / (2 * np.pi * rho))
        yield str(label), members, dict(
            n_cells=n,
            same_clone_frac=_average(same_frac[members]),
            hetero_frac=_average(hetero[members]),
            n_components=len(np.unique(components[members])),
            gyration_ratio=radius / disc_gyration,
            join_count_z=ref.zscore(n, int(same[members].sum()) // 2),
            isolates=int((degree[members] == 0).sum()),
            local_density=rho,
        )


def descriptors(adata, mask, eligible=None, k=6):
    """Evaluate one nonempty clone mask on the supplied section."""
    xy = np.asarray(adata.obsm["spatial"], float)
    eligible = np.asarray(adata.obs["eligible"] if eligible is None else eligible, bool)
    mask = np.asarray(mask, bool)
    if mask.shape != eligible.shape or not mask.any() or (mask & ~eligible).any():
        raise ValueError("Expected a nonempty subset of eligible cells")
    result = measure(xy, adata.obsp["spatial_connectivities"], adata.obs["cell_type"],
                     eligible, local_density(xy, k), pd.Series(mask).where(mask), min_size=1)
    return next(result)[2]


def _one(obs, key):
    if obs[key].isna().any() or obs[key].nunique() != 1:
        raise ValueError(f"Expected one {key} per processed section")
    return str(obs[key].iloc[0])


def section(adata, dataset, k=6):
    """Compute full and confidence-filtered measurements for each graph."""
    obs = adata.obs
    xy = np.asarray(adata.obsm["spatial"], float)
    eligible = obs["eligible"].to_numpy(bool)
    density = local_density(xy, k)
    identity = dict(dataset=dataset, platform=str(adata.uns["platform"]),
                    sample_id=_one(obs, "sample_id"), section_id=_one(obs, "section_id"))
    label_keys = ["clone_id"]
    if dataset == "D2":
        label_keys += [f"clade_{n}" for n in (25, 100, 400) if f"clade_{n}" in obs]
    for graph_name in ("released", f"knn{k}"):
        seen = set()
        a = (adata.obsp["spatial_connectivities"] if graph_name == "released"
             else graph.build(xy, k=k))
        for label in label_keys:
            original = obs[label].where(eligible)
            if not original.notna().any():
                continue
            labels = [("all", original, np.nan)]
            confidence_key = ("n_barcodes" if dataset == "D1" and "n_barcodes" in obs
                              else "clone_conf")
            if confidence_key in obs:
                score = pd.to_numeric(obs[confidence_key], errors="coerce").where(original.notna())
                if score.notna().any():
                    cut = 4 if dataset == "D1" else score.median()
                    labels.append(("high", original.where(score >= cut), cut))
            for mode, ids, cut in labels:
                primary = graph_name == "released" and mode == "all"
                for clone, members, metrics in measure(xy, a, obs["cell_type"], eligible, density, ids):
                    key = dict(**identity, label=label, clone_id=clone)
                    signature = (mode, members.tobytes())
                    duplicate = signature in seen
                    seen.add(signature)
                    row = dict(**key, graph=graph_name, confidence=mode, threshold=cut,
                               primary=primary and not duplicate, duplicate=duplicate, **metrics)
                    template = None
                    if row["primary"] and len(members) >= 25:
                        template = dict(**key, n_cells=len(members), xy=xy[members].tolist())
                    yield row, template


def run(root: Path, config: dict, rows: list[dict]):
    """Read admitted sections only. Return the number of primary clones."""
    import anndata as ad

    out = root / "results/E1/tables"
    out.mkdir(parents=True, exist_ok=True)
    metrics, templates = [], []
    for row in rows:
        dataset = row["dataset"]
        if (row["status"] not in ("admitted", "admitted_with_flags")
                or not dataset.startswith("D") or "no_clone_labels" in row["flags"]):
            continue
        files = sorted((root / "data/processed" / dataset).glob("*.h5ad"))
        if not files:
            raise FileNotFoundError(f"No processed sections for {dataset}")
        for path in files:
            data = ad.read_h5ad(path, backed="r")
            try:
                for result, template in section(data, dataset, config["analysis"]["knn"]):
                    metrics.append(result)
                    if template is not None:
                        templates.append(template)
            finally:
                data.file.close()
    columns = KEY + ["graph", "confidence", "threshold", "primary", "duplicate"] + METRICS
    frame = pd.DataFrame(metrics, columns=columns)
    frame.to_parquet(out / "clone_geometry.parquet", index=False)
    pd.DataFrame(templates, columns=KEY + ["n_cells", "xy"]).to_parquet(
        out / "shape_templates.parquet", index=False)
    primary = frame.loc[frame.primary.astype(bool)]
    if not primary.empty:
        counts = primary.groupby(["dataset", "label", "n_cells"]).size().rename("clones")
        counts.to_csv(out / "size_counts.tsv", sep="\t")
        try:
            _distributions(root, primary)
        except Exception:
            # A plotting failure must never determine H1.
            import traceback
            logs = out.parent / "logs"
            logs.mkdir(exist_ok=True)
            (logs / "distribution_plot.txt").write_text(traceback.format_exc(), encoding="utf-8")
    return len(primary)


def _distributions(root, primary):
    """Descriptive empirical distributions, without independent-clone intervals."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    directory = root / "results/E1"
    (directory / "figures").mkdir(exist_ok=True)
    reference = root / "results/E0/tables/geometry.parquet"
    toy = pd.read_parquet(reference) if reference.exists() else None
    curves = []
    for dataset, frame in primary.groupby("dataset"):
        fig = Figure(figsize=(10.8, 4.8), layout="constrained")
        left, right = fig.subplots(1, 2)
        fig.suptitle(f"{dataset}    |    Clone size and local clustering", fontsize=15)
        def ecdf(axis, values, unit, count, label, style, colour):
            x, freq = np.unique(values.dropna(), return_counts=True)
            if not len(x):
                return
            y = freq.cumsum() / freq.sum()
            axis.step(x, y, where="post", label=f"{label} · {count:,} {unit}",
                      lw=2, ls=style, color=colour)
            curves.append(pd.DataFrame(dict(dataset=dataset, metric=values.name, group=label,
                                            n=count, unit=unit, x=x, cumulative=y, frequency=freq)))

        measured = frame[frame.n_cells >= 25]
        ecdf(left, frame.n_cells, "clones", len(frame), "Observed", "-", "#30485a")
        ecdf(right, measured.same_clone_frac, "clones", measured.same_clone_frac.count(),
             "Observed", "-", "#30485a")
        if toy is not None:
            for name, line, colour in [("scattered", ":", "#bd5700"), ("fpp", "--", "#106a99")]:
                part = toy[toy.generator == name]
                count = part[["arch", "tissue"]].drop_duplicates().shape[0]
                ecdf(right, part.same_clone_frac, "tissues", count,
                     f"Toy {name.upper() if name == 'fpp' else name}", line, colour)
        left.set(xscale="log", xlabel="Members per clone (minimum 10)", title="A   Size")
        right.set(xlim=(0, 1), xlabel="Mean within-clone neighbour fraction (≥25 members)",
                  title="B   Clustering")
        for ax in (left, right):
            ax.set(ylim=(0, 1.02), ylabel="Cumulative fraction of clones")
            ax.spines[["top", "right"]].set_visible(False)
            ax.yaxis.set_major_formatter(PercentFormatter(1))
            ax.grid(axis="y", alpha=.2)
            if ax.lines:
                ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.11))
            else:
                ax.text(.5, .5, "No qualifying clones", ha="center")
        fig.savefig(directory / f"figures/geometry_{dataset}.png", dpi=210)
    pd.concat(curves, ignore_index=True).to_csv(directory / "tables/geometry_ecdf.tsv",
                                               sep="\t", index=False)
