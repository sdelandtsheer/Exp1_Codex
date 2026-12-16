"""Post hoc PEtracer spatial population sensitivity. Never used by a gate.

The source rows in results/E5/tables/source_audit.tsv document the choices.
The source selects by tumour ID, whereas the protocol selects malignant cells.
Rebuild only the former spatial comparison. Keep E5's lineage coefficients
and malignant-only spatial coefficients as fixed comparators.
"""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.special import log_ndtr


RADIUS = 100.0
SECTIONS = ("M3-1", "M3-2", "M3-4")
EXCLUDED = "M3-3"
TARGETS = ("Cldn4", "Fgf1", "Fgfbp1")
SOURCE = ("https://github.com/jweissmanlab/PEtracer-2025/blob/"
          "3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing/plot.py#L173-L189")


def _read_population(root: Path, genes: pd.Index):
    """Verify the source layers against the processed matrices used by E5."""
    raw = root / "data/raw/D2/M3_tumor_tracing.h5td"
    with h5py.File(raw, "r") as f:
        names = pd.Index(ad.io.read_elem(f["obs/_index"]))
        panel = pd.Index(ad.io.read_elem(f["var/_index"]))
        sample = np.asarray(ad.io.read_elem(f["obs/sample"]), dtype=str)
        tumor = np.asarray(ad.io.read_elem(f["obs/tumor"]), dtype=str)
        subtype = np.asarray(ad.io.read_elem(f["obs/cell_subtype"]), dtype=str)
        xy = np.asarray(f["obsm/spatial"], dtype=float)
        if not np.array_equal(xy, f["obsm/spatial_grid"][:]):
            raise ValueError("M3 coordinates differ from the source section grid")
        x = sparse.csr_matrix(ad.io.read_elem(f["layers/counts"]))
    if not names.is_unique or names.hasnans or not panel.is_unique or panel.hasnans:
        raise ValueError("M3 requires unique cell and gene names")
    if not panel.equals(genes):
        raise ValueError("M3 panel names or order differ from E5")
    if set(sample) != {*SECTIONS, EXCLUDED} or set(tumor) != {"1"}:
        raise ValueError("Unexpected M3 sections or tumour assignments")
    if xy.shape != (len(names), 2) or not np.isfinite(xy).all():
        raise ValueError("Missing or non-finite M3 coordinates")
    if x.shape != (len(names), len(panel)) or any(len(v) != len(names) for v in (sample, tumor, subtype)):
        raise ValueError("M3 counts, cell annotations and panel lengths differ")
    if (not np.isfinite(x.data).all() or (x.data < 0).any() or
            not np.equal(x.data, np.floor(x.data)).all()):
        raise ValueError("M3 counts must be finite nonnegative integers")

    # Check row order, including unlabeled cells, instead of assuming that
    # concatenating processed sections reconstitutes the original row order.
    for sid in SECTIONS:
        ix = sample == sid
        path = root / "data/processed/D2" / f"{sid}.h5ad"
        with h5py.File(path, "r") as f:
            obs = ad.io.read_elem(f["obs"])
            var = ad.io.read_elem(f["var"])
            if not (obs.index.equals(names[ix]) and var.index.equals(panel) and
                    obs["section_id"].eq(sid).all() and obs["section_id"].notna().all()):
                raise ValueError(f"{sid} cell or gene order differs from the original deposit")
            if not np.array_equal(obs["eligible"].to_numpy(), subtype[ix] == "Malignant"):
                raise ValueError(f"{sid} malignant population differs from the protocol")
            if not np.array_equal(f["obsm/spatial"][:], xy[ix]):
                raise ValueError(f"{sid} coordinates differ from the original deposit")
            if (ad.io.read_elem(f["X"]) != x[ix]).nnz:
                raise ValueError(f"{sid} counts differ from the original deposit")
    take = (sample != EXCLUDED) & (tumor == "1")
    return x[take], xy[take], sample[take], subtype[take]


def _graph(xy, sample):
    """Pooled Euclidean radius query, no section restriction and no self-loops."""
    pairs = cKDTree(xy).query_pairs(RADIUS, output_type="ndarray")
    labels = pd.factorize(sample)[0]
    cross = 0
    for start in range(0, len(pairs), 500_000):
        i, j = pairs[start:start + 500_000].T
        cross += np.count_nonzero(labels[i] != labels[j])
    # Each edge is stored once. The Moran numerator counts both directions.
    upper = sparse.csr_matrix((np.ones(len(pairs), dtype=float), pairs.T),
                              shape=(len(xy), len(xy)))
    degree = np.asarray(upper.sum(0)).ravel() + np.asarray(upper.sum(1)).ravel()
    return upper, degree, int(cross)


def _moran(x, upper, degree):
    """Binary symmetric weights, no row normalization. Drop isolates before centring."""
    keep = degree > 0
    n = int(keep.sum())
    d = degree[keep].astype(float)
    if n < 3 or not upper.nnz:
        raise ValueError("Insufficient connected cells to estimate spatial autocorrelation")
    s0 = d.sum()
    # Pycea's normal approximation has s1=2*s0 and s2=4*sum(d**2).
    variance = ((2*n*n*s0 - 4*n*(d @ d) + 3*s0**2) /
                ((n-1)*(n+1)*s0**2) - 1/(n-1)**2)
    if variance <= 0:
        raise ValueError("Degenerate Moran variance for the source graph")
    if not keep.all():
        upper = upper[keep][:, keep]
    x = x[keep].tocsc()
    scores = np.full(x.shape[1], np.nan)
    for start in range(0, x.shape[1], 32):
        sl = slice(start, start + 32)
        z = x[:, sl].astype(float).toarray(order="C")
        z -= z.mean(axis=0)
        ss = np.einsum("ij,ij->j", z, z)
        num = 2*np.einsum("ij,ij->j", z, upper @ z)
        np.divide(n*num, s0*ss, out=scores[sl], where=ss > 0)
    # The source uses the smaller normal tail, without doubling it. Log
    # arithmetic retains extreme tails that round to zero in floating point.
    logp = log_ndtr(-np.abs(scores + 1/(n-1)) / np.sqrt(variance))
    order = np.flatnonzero(np.isfinite(logp))
    order = order[np.argsort(logp[order])]
    logq = np.full_like(logp, np.nan)
    if len(order):
        adjusted = logp[order] + np.log(len(order)/np.arange(1, len(order)+1))
        logq[order] = np.minimum(0., np.minimum.accumulate(adjusted[::-1])[::-1])
    return pd.DataFrame(dict(source_spatial_i=scores, source_p=np.exp(logp), source_q=np.exp(logq),
                             source_log10_p=logp/np.log(10), source_log10_q=logq/np.log(10)))


def _ranking(frame):
    """Use exactly the original target directions. Undefined estimates stay missing."""
    target = frame.set_index("gene").reindex(TARGETS)
    for column, flag, direction in [
        ("lineage_i", "lineage_rank_pass", np.greater),
        ("protocol_spatial_i", "protocol_spatial_rank_pass", np.less),
        ("source_spatial_i", "spatial_rank_pass", np.less),
    ]:
        x = target[column].to_numpy(dtype=float)
        frame[flag] = bool(direction(x[0], x[1:]).all()) if np.isfinite(x).all() else pd.NA
    frame["target"] = frame.gene.isin(TARGETS)


def run(root: Path, config: dict):
    """Run after E5. Return the controller status without changing its decisions."""
    out = root / "results/E5/tables"
    calls = out / "calls.parquet"
    if not calls.exists():
        return "skipped", "No E5 calls available for the source population audit"
    admission = pd.read_csv(root / "results/admission.tsv", sep="\t")
    if not ((admission.dataset == "D2") & admission.status.str.startswith("admitted")).any():
        return "skipped", "PEtracer was not admitted"
    previous = pd.read_parquet(calls)
    primary = previous[(previous.study == "D2") & previous.primary]
    if primary.empty:
        return "skipped", "No primary PEtracer estimates"
    genes = pd.Index(primary.gene)
    x, xy, sample, subtype = _read_population(root, genes)
    upper, degree, cross = _graph(xy, sample)
    frame = _moran(x, upper, degree)
    frame.insert(0, "gene", genes)
    frame["lineage_i"] = primary.reproduced_statistic.to_numpy()
    frame["protocol_spatial_i"] = primary.spatial_statistic.to_numpy()
    _ranking(frame)
    known = degree > 0
    result = frame.assign(
        study="D2", population=len(sample), spatial_cells=int(known.sum()),
        malignant_cells=int((subtype[known] == "Malignant").sum()),
        sections=len(set(sample)), section_ids=",".join(SECTIONS),
        edges=upper.nnz, cross_section_edges=cross, isolates=int((~known).sum()),
        radius_um=RADIUS, coordinate_key="obsm/spatial", expression_layer="counts",
        source=SOURCE, exact_reproduction=False,
        limitations=("Post hoc spatial sensitivity on all M3-T1 cell types except M3-3. "
                     "Lineage I retained from E5. Original dependency versions and numerical "
                     "agreement with the published plot are unverified. "
                     "Analytic smaller normal tail, BH over finite genes. See log10 columns for underflow."))
    result.to_csv(out / "source_sensitivity.tsv", sep="\t", index=False, na_rep="NA")
    return "done", f"Post hoc PEtracer population check on {known.sum()} cells. No gate changed."
