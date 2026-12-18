"""Reconstruct the archived S2 marker selection from cached counts and labels.

No imported study code, mask draws or new tests. The two selection rules are
replayed separately. No pairing by row order across the historical studies.
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import Delaunay, cKDTree


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
X = ROOT / "spaceclones"
C = ROOT / "integration/archive/Exp1_Claude/spaceclones"


def graph(xy):
    pitch = np.median(cKDTree(xy).query(xy,k=2)[0][:,1])
    tri = Delaunay(xy)
    ptr, idx = tri.vertex_neighbor_vertices
    src = np.repeat(np.arange(len(xy)), np.diff(ptr))
    ok = np.linalg.norm(xy[src]-xy[idx], axis=1) <= 3*pitch
    return sparse.csr_matrix((np.ones(ok.sum()), (src[ok],idx[ok])), shape=(len(xy),)*2)


def interior(graph, labels):
    """Keep non-isolated vertices with a known, homogeneous two-hop vicinity."""
    i,j = graph.nonzero()
    bad = (labels[i]!=labels[j]) | (labels[i]=="") | (labels[j]=="")
    edge = np.bincount(i[bad], minlength=len(labels)) > 0
    observed = np.bincount(i,minlength=len(labels)) > 0
    return (~edge) & observed & ((graph @ edge.astype(float))==0)


def label_table(study, sid, data, eligible):
    if study=="Codex":
        names = data.obs["cell_type"].astype("string").fillna("").str.strip().str.lower()
        names = names.mask(names.isin(["unknown","unassigned"]), "").to_numpy(str)
        if np.unique(names[eligible]).tolist() != ["malignant"]:
            raise ValueError("Unexpected Codex recipient type")
    else:
        path, = (X/"data/raw/S2").glob(sid+"*_supervised.csv.gz")
        annotation = pd.read_csv(path)
        barcodes = annotation.Barcode.astype("int64").astype(str)
        names = annotation.set_index(barcodes).Cluster.reindex(data.obs_names).fillna("Unlabeled").to_numpy(str)
    return np.where(eligible, "__target__", names)


def markers(x, labs, eligible, inside, study):
    ref = inside & eligible
    others = sorted(set(labs[inside & (~eligible)])-{""})
    normalized = study=="Claude"
    if normalized:
        others = [name for name in others if (labs==name).sum()>=200 and (inside & (labs==name)).sum()>=50]
        if ref.sum()<50:
            raise ValueError("No target reference")
        depth = np.asarray(x.sum(axis=1)).ravel().astype(float)
        factors = np.divide(np.median(depth[depth>0]),depth,out=np.zeros_like(depth),where=depth>0)
        values = sparse.diags(factors) @ x
    else:
        values = x
    means = np.vstack([np.asarray(values[inside & (labs==name)].mean(axis=0)).ravel()
                       for name in ["__target__", *others]])
    freq = np.asarray((x[ref]>0).mean(axis=0)).ravel()
    maximum = means[1:].max(axis=0)
    source = np.asarray(others)[means[1:].argmax(axis=0)]
    keep = (means[0] < .01*maximum) & (freq < .02)
    detected = np.asarray((x[eligible]>0).sum(axis=0)).ravel()
    if normalized:
        order = np.argsort(-detected, kind="stable")
        genes = order[(keep & (detected >= max(20,.002*eligible.sum())))[order]][:100]
        used = np.isin(np.arange(len(freq)), genes)
        scores = used & np.isin(source,[n for n in others if (used & (source==n)).sum()>=2])
    else:
        sub = x[eligible].astype(float)
        variance = np.asarray(sub.power(2).mean(axis=0)).ravel()-np.asarray(sub.mean(axis=0)).ravel()**2
        used = keep & (detected>=20) & (variance>1e-10)
        scores = keep
    return pd.DataFrame(dict(col=np.flatnonzero(keep), neighbour_type=source[keep],
                             mean_eligible_interior=means[0][keep], max_other_interior=maximum[keep],
                             detect_eligible_interior=freq[keep], detected=detected[keep],
                             individual=used[keep], in_sum=scores[keep]))


def audit(sid, native):
    data = ad.read_h5ad(X / f"data/processed/S2/{sid}.h5ad")
    x = data.X.tocsr().astype(float)
    if not data.var_names.is_unique:
        raise ValueError("Unresolved gene names")
    eligible = data.obs.eligible.to_numpy(bool)
    panels = []
    for study, directory in [("Codex",X), ("Claude",C)]:
        graph_all = graph(np.asarray(data.obsm["spatial"],float)) if study=="Claude" else (
            data.obsp["spatial_connectivities"].tocsr())
        labels = label_table(study,sid,data,eligible)
        ref = interior(graph_all,labels)
        genes = markers(x,labels,eligible,ref,study)
        genes["gene"] = data.var_names[genes.col]
        genes["section_id"] = sid
        genes["study"] = study
        genes["eligible_interior"] = int((ref & eligible).sum())
        ledger = pd.read_csv(directory/"results/E2/tables/foreign_genes.tsv",sep="\t")
        if study=="Codex":
            expected = ledger[(ledger.section_id==sid)&(ledger.ratio==.01)].rename(columns={"source":"neighbour_type"})
            summary = pd.read_csv(HERE/"codex_primary.tsv",sep="\t")
            summary = summary[(summary.section_id==sid)&(summary["size"]==100)].set_index("gene_class")
            n = summary.tests/summary.masks
        else:
            expected = ledger[ledger.section==native]
            summary = pd.read_csv(HERE/"claude_primary.tsv",sep="\t")
            n = summary[summary.section==native].set_index("gene_class").n_genes.rename({"foreign_score":"score"})
        keys = ["gene","neighbour_type"]
        matched = genes.merge(expected,on=keys,how="outer",indicator=True,validate="one_to_one")
        if not (matched["_merge"]=="both").all():
            raise ValueError(f"{study} {sid} marker identities differ")
        if study=="Claude":
            for col in ("mean_eligible_interior","max_other_interior","detect_eligible_interior"):
                np.testing.assert_allclose(matched[col+"_x"],matched[col+"_y"],rtol=0,atol=1e-10)
        scores = genes[genes.in_sum].neighbour_type.nunique()
        if (genes.individual.sum(),scores)!=(n["foreign"],n["score"]):
            raise ValueError(f"{study} {sid} feature counts differ")
        panels.append(genes)
    return pd.concat(panels, ignore_index=True)


def run():
    pairs = pd.read_csv(HERE/"crosswalk.tsv",sep="\t")
    rows = [audit(row.section_id,row.claude_section) for row in pairs[pairs.dataset=="S2"].itertuples()]
    panel = pd.concat(rows, ignore_index=True)
    panel.to_csv(HERE/"panels.tsv",sep="\t",index=False,lineterminator="\n")
    print(panel.groupby(["section_id","study"])[["individual","in_sum"]].sum())


if __name__=="__main__":
    run()
