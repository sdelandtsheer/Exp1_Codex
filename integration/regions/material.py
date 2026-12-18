"""Use deposited counts and labels to construct study panels and synthetic regions."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib

import numpy as np
import pandas as pd
from scipy import sparse

from .d6 import ARCHIVE, SAMPLES, load_section
from .contrasts import index_matrix, residuals

PANEL = ("Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum")
SEED = 20261218


def new_seed(support, layout, section):
    key = f"{SEED}|M4|{support}|{layout}|{section}"
    return int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], "big")


def unique_names(names):
    """Keep the first original symbol, skip suffixes already used in the feature list."""
    seen = set()
    reserved = set(names)
    result = []
    for symbol in names:
        candidate, i = str(symbol), 0
        if candidate in seen:
            while candidate in reserved:
                i += 1
                candidate = f"{symbol}-{i}"
            reserved.add(candidate)
        seen.add(candidate)
        result.append(candidate)
    return np.asarray(result)


def hvg_proxy(x, k):
    """Approximate VST with local quadratic fits on a fixed grid of predictor quantiles.

    The historical per-section feature vectors were not deposited. This ranking
    provides a sensitivity analysis and cannot restore independent group labels.
    """
    x = x.astype(float).tocsc()
    n = x.shape[0]
    mu = np.asarray(x.sum(axis=0)).ravel()/n
    var = (np.asarray(x.power(2).sum(axis=0)).ravel() - n*mu**2)/(n-1)
    ids = np.flatnonzero((mu > 0) & (var > 0))
    a, b = np.log10(mu[ids]), np.log10(var[ids])
    grid = np.unique(np.quantile(a, np.linspace(0, 1, 256)))
    fit = np.empty(len(grid))
    for j, anchor in enumerate(grid):
        diff = a - anchor
        d = np.abs(diff)
        h = np.partition(d, int(.3 * len(a)))[int(.3 * len(a))]
        if h <= 0:
            fit[j] = np.mean(b[d == 0])
            continue
        inside = d < h
        u = diff[inside] / h
        w = (1 - np.abs(u)**3)**1.5
        design = np.column_stack([w, w*u, w*u*u])
        fit[j] = np.linalg.lstsq(design, w*b[inside], rcond=None)[0][0]
    sd = np.sqrt(10**np.interp(a, grid, fit))
    nonzero = x[:, ids].tocoo()
    resid = np.minimum((nonzero.data - mu[ids][nonzero.col]) / sd[nonzero.col], np.sqrt(n))
    zeros = n - np.bincount(nonzero.col, minlength=len(ids))
    residuals_at_zero = -mu[ids]/sd
    first = np.bincount(nonzero.col, weights=resid, minlength=len(ids)) + zeros*residuals_at_zero
    second = np.bincount(nonzero.col, weights=resid**2, minlength=len(ids)) + zeros*residuals_at_zero**2
    score = (second - first**2/n)/(n-1)
    return ids[np.argsort(-score, kind="stable")[:k]]


@dataclass
class Tissue:
    regions: pd.DataFrame
    ids: np.ndarray
    counts: sparse.csr_matrix
    library: np.ndarray
    scales: np.ndarray
    panel_total: np.ndarray
    coordinates: np.ndarray
    section: np.ndarray
    genes: np.ndarray
    proxy: np.ndarray
    hvg_summary: pd.DataFrame


def read(root):
    regions = pd.read_csv(root / ARCHIVE / "E6/tables/lesions.tsv", sep="\t")
    regions = regions.loc[regions.knockout.isin(["KP", "Tgfbr2"]) & (regions.n_spots >= 10),
                          ["section", "lesion", "knockout", "n_spots"]].reset_index(drop=True)
    regions["mouse"] = regions.section.map({s: m.split(".")[0] for s, (_, m) in SAMPLES.items()})
    data = []
    first_genes = None
    hvgs = []
    for section in SAMPLES:
        obs, matrix, names = load_section(root, section)
        genes = unique_names(names)
        if first_genes is None:
            first_genes = genes
            keep = np.ones(len(genes), bool)
            exclude = genes == "WPRE"
        elif not np.array_equal(genes, first_genes):
            raise ValueError("Gene panel changed between sections")
        code = obs.region.map(dict(zip(regions.lesion, regions.index)))
        code = code.fillna(-1).to_numpy(int)
        ctrl = np.isin(code, regions.index[regions.knockout.eq("KP")])
        keep &= np.asarray((matrix[ctrl] > 0).mean(axis=0)).ravel() >= .10
        lib = np.asarray(matrix.sum(axis=1)).ravel()
        scale = np.median(lib[(code >= 0) & (lib > 0)]) / np.maximum(lib, 1)
        wpre = matrix[:, genes == "WPRE"].toarray().ravel() >= 4
        for label, block, count in (("tissue", matrix, 8000), ("WPRE_ge4", matrix[wpre], 5000)):
            indices = hvg_proxy(block, count)
            exclude[indices] = True
            hvgs.append((section, label, block.shape[0], indices))
        use_panel = np.isin(genes, PANEL)
        if use_panel.sum() != len(PANEL):
            raise ValueError("Incomplete external stromal panel")
        score = np.asarray(matrix[:, use_panel].sum(axis=1)).ravel()
        data.append((code, matrix, lib, scale, score, obs[["x_um", "y_um"]].to_numpy(),
                     obs.section_id.to_numpy()))
    summaries = []
    for section, label, n, indices in hvgs:
        summaries.append(dict(section=section, stage=label, spots=n, selected=len(indices),
                              overlapping_tested=int(keep[indices].sum()),
                              index_sha256=hashlib.sha256(indices.astype("<i4").tobytes()).hexdigest()))
    combined = [np.concatenate(arrays) if j != 1 else sparse.vstack([x[:, keep] for x in arrays], format="csr")
                for j, arrays in enumerate(zip(*data))]
    result = Tissue(regions, *combined, genes[keep], ~exclude[keep], pd.DataFrame(summaries))
    if not np.array_equal(np.bincount(result.ids[result.ids >= 0]), regions.n_spots):
        raise ValueError("Membership inconsistent with archived E6 labels")
    return result


def compact(points, group_ids, sizes, seed):
    """Expression-blind, nonoverlapping nearest-neighbour patches of prespecified sizes."""
    sizes = np.asarray(sizes)
    if sizes.sum() > len(points) or np.any(sizes <= 0):
        raise ValueError("Impossible region sizes")
    assigned = np.full(len(points), -1, int)
    rng = np.random.default_rng(seed)
    for i in rng.permutation(len(group_ids)):
        candidates = np.flatnonzero(assigned < 0)
        anchor = rng.choice(candidates)
        dist = ((points[candidates] - points[anchor])**2).sum(axis=1)
        take = candidates[np.argsort(dist, kind="stable")[:sizes[i]]]
        assigned[take] = group_ids[i]
    return assigned


def layouts(tissue):
    ids, sections = tissue.ids, tissue.section
    kp = tissue.regions.index[tissue.regions.knockout.eq("KP")].to_numpy()
    is_kp = np.isin(ids, kp)
    ref = np.where(is_kp, ids, -1)
    yield "annotated", 0, ref, {}
    rng = np.random.default_rng(5)
    for j in range(5):
        shuf = ref.copy()
        for sid in SAMPLES:
            rows = np.flatnonzero(is_kp & (sections == sid))
            shuf[rows] = ref[rng.permutation(rows)]
        yield "shuffle", j, shuf, {"sequential": 5}
    for support in ("tissue", "kp_support"):
        for j in range(5):
            assignment, seeds = np.full(len(ids), -1, int), {}
            for sid in SAMPLES:
                seed = new_seed(support, j, sid)
                seeds[sid] = seed
                mask = sections == sid
                if support == "kp_support":
                    mask &= is_kp
                groups, counts = np.unique(ref[mask & is_kp], return_counts=True)
                assignment[mask] = compact(tissue.coordinates[mask], groups, counts, seed)
            yield support, j, assignment, seeds


@dataclass
class Study:
    y: np.ndarray
    spot_regions: np.ndarray
    spot_sections: np.ndarray
    region_sections: np.ndarray
    region_mice: np.ndarray
    names: np.ndarray
    sizes: np.ndarray
    pbulk: np.ndarray
    means: np.ndarray
    panel: np.ndarray


def study(tissue, ids):
    spots = ids >= 0
    rows, code = np.unique(ids[spots], return_inverse=True)
    meta = tissue.regions.loc[rows]
    sections = tissue.section[spots]
    if not np.array_equal(meta.section.to_numpy()[code], sections):
        raise ValueError("A region spans sections")
    x = tissue.counts[spots]
    y = np.log1p(x.toarray() * tissue.scales[spots, None]).astype(np.float32)
    y = residuals(y, sections)
    index = index_matrix(code, len(meta))
    sizes = np.bincount(code)
    means = (index @ y).astype(float) / sizes[:, None]
    index = index.astype(float)
    total = index @ tissue.library[spots]
    if np.any(total <= 0):
        raise ValueError("No counts in a region")
    pbulk = np.log1p((index @ x).toarray() * (10000 / total[:, None]))
    panel = np.log1p((index @ tissue.panel_total[spots]) * (10000 / total))
    return Study(y, code, sections, meta.section.to_numpy(), meta.mouse.to_numpy(),
                 meta.lesion.to_numpy(), sizes, pbulk, means, panel)
