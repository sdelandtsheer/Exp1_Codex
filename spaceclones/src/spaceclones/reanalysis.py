"""E5: PEtracer lineage and spatial autocorrelation in the expanded tumour."""
from __future__ import annotations

import json
import h5py
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import false_discovery_control, norm

from . import spill

SOURCE = ("https://github.com/jweissmanlab/PEtracer-2025/blob/"
          "3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing/plot.py")


def _families(path):
    """Use the collapsed tree as in the repository. Crossing a time cut defines a family."""
    with h5py.File(path) as f:
        tree = json.loads(f["obst"][()])["1_collapsed"]
        characters = ad.io.read_elem(f["obsm/characters"])
    nodes, edges = tree["nodes"], tree["edges"]
    parents = {v: u for u, children in edges.items() for v in children}
    leaves = [node for node, children in edges.items() if not children]
    end = np.median([nodes[l]["time"] for l in leaves])
    if not all(abs(nodes[l]["time"] - end) < .0001 for l in leaves):
        raise ValueError("Inconsistent terminal times prevent a common day cut")
    result = {}
    for leaf in leaves:
        node = leaf
        while node in parents and nodes[parents[node]]["time"] >= end-10:
            node = parents[node]
        result[leaf] = node
    return pd.Series(result), (characters.loc[leaves] >= 0).sum(axis=1)


def _members(families):
    """Clique adjacency multiplication in O(cells x genes), ignoring self-pairs."""
    groups = pd.factorize(families)[0]
    if (groups < 0).any():
        raise ValueError("Missing family labels in graph")
    n = len(groups)
    sizes = np.bincount(groups)
    incidence = sparse.csr_matrix((np.ones(n), (groups, np.arange(n))))
    degree = sizes[groups] - 1
    def numerator(x):
        sums = incidence @ x
        return np.einsum("ij,ij->j", sums,sums) - np.einsum("ij,ij->j", x,x)
    return numerator, degree


def _spatial(xy, sections):
    matrices = []
    for sid in pd.unique(sections):
        i = np.flatnonzero(sections == sid)
        if not np.all(np.diff(i)==1):
            raise ValueError("Section rows must form contiguous blocks")
        pairs = cKDTree(xy[i]).query_pairs(100, output_type="ndarray")
        half = sparse.csr_matrix((np.ones(len(pairs),np.float32), pairs.T),
                                 shape=(len(i),len(i)))
        matrices.append(half)
    upper = sparse.block_diag(matrices,format="csr",dtype=np.float32)
    degree = np.asarray(upper.sum(0)).ravel()+np.asarray(upper.sum(1)).ravel()
    return upper, degree.astype(float)


def _pairs(xy, section, families, covariates, seed):
    """One-to-one matches of different families without replacement in the same section."""
    rng = np.random.default_rng(seed)
    used = np.zeros(len(xy), bool)
    covariates = np.nan_to_num(covariates)
    sd = covariates.std(0)
    z = covariates / np.where(sd > 0, sd, 1)
    pairs = []
    for sid in pd.unique(section):
        ids = np.flatnonzero(section==sid)
        tree = cKDTree(xy[ids])
        for i in rng.permutation(ids):
            if used[i]:
                continue
            idx = ids[tree.query_ball_point(xy[i],100)]
            idx = idx[~used[idx] & (families[idx]!=families[i])]
            if not len(idx):
                continue
            dist = ((xy[idx]-xy[i])**2).sum(axis=1)/100**2
            j = idx[np.argmin(dist + ((z[idx]-z[i])**2).sum(axis=1))]
            pairs.append((i,j))
            used[[i,j]] = True
    return np.asarray(pairs,dtype=int).reshape(-1,2)


def _moran(x, numerator, degree, seed, pairs=None, draws=1000):
    """Global and conditional permutation p-values, with analytic p as source audit."""
    if degree.min() <= 0:
        raise ValueError("Drop isolated nodes before computing Moran's I")
    n = len(x)
    s0 = degree.sum()
    # For symmetric binary weights s1=2*s0, s2=4*sum(degree**2).
    variance = ((2*n*n*s0 - 4*n*(degree @ degree) + 3*s0*s0)
                / ((n-1)*(n+1)*s0*s0)) - 1/(n-1)**2
    centered = x - x.mean(axis=0,dtype=np.float64)
    denom = np.einsum("ij,ij->j", centered,centered)
    scale = n / (s0 * np.where(denom>0,denom,1))
    obs = numerator(centered)
    score = obs*scale
    pnorm = norm.sf(np.abs(score + 1/(n-1))/np.sqrt(variance))
    pnorm[denom==0] = 1.
    rng = np.random.default_rng(seed)
    hit = np.ones(len(score), dtype=int)
    for _ in range(draws):
        if pairs is None:
            ix = rng.permutation(n)
        else:
            ix = np.arange(n)
            i,j = pairs[rng.random(len(pairs)) < .5].T
            ix[i],ix[j] = j,i
        hit += numerator(centered[ix]) >= obs - 1e-10
    p = hit/(draws+1)
    return score, p, false_discovery_control(p), pnorm


def _read_m3(root):
    labels, confidence = _families(root / "data/raw/D2/M3_tumor_tracing.h5td")
    xy, x, obs, matches = [], [], [], []
    for path in sorted((root / "data/processed/D2").glob("M3-*.h5ad")):
        if path.stem == "M3-3":
            continue  # omitted by the published code, no lineage leaves
        a = ad.read_h5ad(path)
        keep = a.obs.eligible.values.astype(bool)
        xy.append(a.obsm["spatial"][keep])
        genes = a.var_names
        x.append(a.X[keep])
        obs.append(a.obs.loc[keep, ["section_id"]])
        graph = a.obsp["spatial_connectivities"]
        contact, _ = spill._contact(graph,spill._types(a))
        cols = [int(g) for group in spill.foreign(a,path).values() for g in group]
        foreign = np.asarray(a.X[:,cols].sum(axis=1)).ravel()
        matches.append(np.column_stack([contact,graph @ foreign])[keep])
    frame = pd.concat(obs)
    frame["family"] = labels.reindex(frame.index)
    frame["observed_sites"] = confidence.reindex(frame.index)
    return sparse.vstack(x).tocsr(), genes, frame, np.vstack(xy), np.vstack(matches)


def petracer(root, config, selected):
    x, genes, frame, xy, covariates = _read_m3(root)
    seed = int(config["seed"])
    ids = frame.section_id.to_numpy()
    upper, degree = _spatial(xy, ids)
    keep = degree > 0
    graph = upper[keep][:,keep]
    def numerator(data):
        z = np.ascontiguousarray(data,dtype=np.float32)
        return 2 * np.einsum("ij,ij->j",z,graph@z,dtype=np.float64)
    spatial_i, spatial_p, spatial_q, _ = _moran(x[keep].toarray(),numerator,degree[keep],seed)
    results, fidelity = [], []
    for i, label in enumerate(["released","upper_site_coverage"]):
        use = frame.family.notna()
        if i:
            use &= frame.observed_sites >= frame.observed_sites.median()
        counts = frame.loc[use,"family"].value_counts()
        use &= frame.family.isin(counts[counts>1].index)
        mask = use.to_numpy(bool)
        families = frame.family[use].to_numpy()
        obs = x[mask].toarray()
        lineage, degrees = _members(families)
        pairs = _pairs(xy[mask], ids[mask], families, covariates[mask], seed+10+i)
        score, p, q, pnorm = _moran(obs, lineage,degrees,seed+20+i)
        _, local_p, local_q, _ = _moran(obs, lineage,degrees,seed+30+i,pairs)
        h = pd.Series(score,index=genes)
        s = pd.Series(spatial_i,index=genes)
        passed = all(h.get("Cldn4",np.nan)>h.get(g,np.nan) and
                     s.get("Cldn4",np.nan)<s.get(g,np.nan) for g in ("Fgf1","Fgfbp1"))
        results.append(pd.DataFrame(dict(
            study="D2", gene=genes, primary=(i==0), confidence=label,
            original_statistic=np.nan, reproduced_statistic=score, spatial_statistic=spatial_i,
            spatial_p=spatial_p, spatial_q=spatial_q, original_p=p, original_q=q,
            original_call=q<config["alpha"], selected_p=local_p, selected_q=local_q,
            selected_call=local_q<config["alpha"], analytic_p=pnorm,
            analytic_q=false_discovery_control(pnorm), method="N4 paired local permutation",
            orthogonal_validation="not established here", exploratory=not selected or not passed,
            original_seed=seed+20+i, matching_seed=seed+10+i, local_seed=seed+30+i)))
        fidelity.append(dict(study="D2", fidelity="ok" if passed else "failed",
                             confidence=label, lineage_cells=len(families), spatial_cells=int(keep.sum()),
                             n_families=len(pd.unique(families)), matched_pairs=len(pairs),
                             sections=len(pd.unique(ids)), draws=1000, spatial_seed=seed,
                             threshold=config["alpha"], target="Cldn4 higher lineage I and lower spatial I than Fgf1 and Fgfbp1",
                             source=SOURCE, source_p="analytic normal-tail; protocol uses upper-tail empirical p, BH across genes",
                             protocol_null=selected or "none", study_null="N4", orthogonal_validation="not assessed"))
    return pd.concat(results,ignore_index=True),pd.DataFrame(fidelity)


def run(root, config, rows, selected_null):
    out = root / "results/E5/tables"
    out.mkdir(parents=True,exist_ok=True)
    admitted = {r["dataset"] for r in rows if r["status"].startswith("admitted")}
    if "D2" not in admitted:
        return "skipped","No PEtracer matrix admitted"
    calls,fidelity = petracer(root,config,selected_null)
    calls.to_parquet(out/"calls.parquet",index=False)
    fidelity.iloc[:1].to_csv(out/"fidelity.tsv",sep="\t",index=False)
    fidelity.to_csv(out/"sensitivity.tsv",sep="\t",index=False)
    return "done", "PEtracer M3-T1, test and paired local sensitivity"

