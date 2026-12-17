"""Convert only safe, documented table and matrix fields to section AnnData."""
from __future__ import annotations

import gzip
import json
from pathlib import Path
import re

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from .admission import AdmissionError, row
from .graph import build


def counts(matrix):
    """Reject transformed, negative or nonfinite measurements."""
    x = sparse.csr_matrix(matrix)
    if (x.data < 0).any() or not np.isfinite(x.data).all():
        raise AdmissionError("missing_counts", "Invalid counts in expression matrix")
    if not np.issubdtype(x.dtype, np.integer) and np.any(x.data != x.data.round()):
        raise AdmissionError("missing_counts", "Nonintegral expression matrix")
    if x.max() > np.iinfo(np.int32).max:
        raise ValueError("Counts exceed int32")
    x.eliminate_zeros()
    return x.astype(np.int32, copy=False)


def section(x, genes, xy, obs, dataset, sid, sample, platform):
    if not re.fullmatch(r"[a-zA-Z0-9._-]+", sid):
        raise AdmissionError("missing_section", "Invalid sample name")
    obs = obs.copy()
    obs.index = obs.index.rename(None)
    obs["section_id"] = sid
    obs["sample_id"] = sample
    if "cell_type" not in obs:
        obs["cell_type"] = "unassigned"
    if "eligible" not in obs:
        obs["eligible"] = True
    obs["cell_type"] = pd.Categorical(obs.cell_type)
    obs["clone_id"] = pd.Categorical(obs.get("clone_id", [None]*len(obs)))
    var = pd.DataFrame(index=pd.Index(genes, dtype=str).rename(None))
    a = ad.AnnData(X=counts(x), obs=obs, var=var)
    a.var_names_make_unique()
    a.obsm["spatial"] = np.asarray(xy, dtype=float)
    a.uns.update(dataset=dataset, platform=platform, segmentation="as released", coordinate_units="um")
    if not np.isfinite(a.obsm["spatial"]).all():
        raise AdmissionError("missing_coordinates", "Nonfinite spatial coordinates")
    a.obsp["spatial_connectivities"] = build(a.obsm["spatial"])
    return a


def persist(root, a):
    """Write a validated project-owned matrix. Use an atomic replace at finish."""
    sid = str(a.obs.section_id.iloc[0])
    path = root / "data/processed" / a.uns["dataset"] / (sid + ".h5ad")
    path.parent.mkdir(exist_ok=True, parents=True)
    part = path.with_suffix(".partial")
    ad.settings.allow_write_nullable_strings = True
    a.write_h5ad(part, compression="lzf")
    part.replace(path)
    return dict(section=sid, cells=a.n_obs, eligible=int(a.obs.eligible.sum()),
                genes=a.n_vars, clones=a.obs.clone_id.nunique(), platform=a.uns["platform"])


def summary(root, dataset, sections, flags, **kwargs):
    if not sections:
        raise AdmissionError("missing_counts", "No usable spatial matrices")
    df = pd.DataFrame(sections)
    out = root / "results/DATA/tables"
    out.mkdir(exist_ok=True, parents=True)
    df.to_csv(out / f"{dataset}_sections.tsv", sep="\t", index=False)
    status, reason = ("admitted_with_flags" if flags else "admitted"), ""
    if df.eligible.max() < 1000:
        status, reason = "rejected", "too_small"
    return row(dataset, status, reason, flags,
               platform=",".join(df.platform.unique()), sections=len(df),
               cells=int(df.cells.sum()), eligible=int(df.eligible.sum()),
               clones=int(df.clones.sum()), **kwargs)


def _broad(series):
    def broad(s):
        for keyword, kind in (("T cell", "T cell"), ("Treg", "T cell"),
                              ("macrophage", "Macrophage"), ("fibroblast", "Fibroblast"),
                              ("endothelial", "Endothelial")):
            if keyword.lower() in s.lower():
                return kind
        return s
    return series.astype(str).map(broad, na_action="ignore")


def dissociated(root, path):
    with h5py.File(path) as f:
        ob = ad.io.read_elem(f["obs"])
        ob["cell_type"] = _broad(ob.cell_subtype)
        keep = ob["cell_type"].notna().to_numpy()
        if (ob.loc[ob.cell_type != "Malignant", "cell_type"].value_counts() >= 200).sum() < 3:
            return None
        x = ad.io.read_elem(f["raw/X"]).tocsr()[keep]
        var = ad.io.read_elem(f["raw/var"])
        ref = ad.AnnData(X=counts(x), obs=ob.loc[keep, ["cell_type", "orig.ident"]], var=var[[]])
    location = Path("data/processed/references/D2.h5ad")
    (root / location).parent.mkdir(exist_ok=True, parents=True)
    ad.settings.allow_write_nullable_strings = True
    ref.write_h5ad(root / location, compression="lzf")
    return location.as_posix()


def clades(tree, leaves, prefix):
    """Nearest median size over topological cuts. Retain early terminal leaves."""
    edges = tree["edges"]
    parents = {child: node for node, children in edges.items() for child in children}
    paths = {}
    for leaf in leaves:
        node, chain = leaf, [leaf]
        while node in parents:
            node = parents[node]
            if node in chain:
                raise ValueError("Cycle in released lineage graph")
            chain.append(node)
        paths[leaf] = chain[::-1]
    if not paths or len({p[0] for p in paths.values()}) != 1:
        raise ValueError("Tree must have leaves and exactly one root")
    medians = []
    for depth in range(max(map(len, paths.values()))):
        groups = [p[min(depth, len(p)-1)] for p in paths.values()]
        median = float(np.median(pd.Series(groups).value_counts()))
        medians.append(median)
    assignments, info = {}, {}
    for size in (25, 100, 400):
        d = int(np.argmin(np.abs(np.asarray(medians) - size)))
        assignments[f"clade_{size}"] = {leaf: f"{prefix}_{p[min(d,len(p)-1)]}" for leaf,p in paths.items()}
        info[f"depth_{size}"] = d
        info[f"median_{size}"] = medians[d]
    # Time calibration is present in M3, the pre-specified PEtracer fidelity target.
    if prefix == "M3_1":
        nodes = tree["nodes"]
        end = float(np.median([nodes[l]["time"] for l in paths]))
        if any(abs(nodes[l]["time"] - end) > 1e-4 for l in paths):
            raise ValueError("A time cut requires a common collection time")
        assignments["family_10d"] = {
            leaf: next(n for n in p if nodes[n]["time"] >= end - 10) for leaf,p in paths.items()}
        info["end_days"] = end
    return assignments, info


def load_petracer(root, paths, meta, reference):
    ref = dissociated(root, reference) if reference else None
    sections, trees = [], []
    for path in sorted(paths):
        mouse = path.name.split("_")[0]
        with h5py.File(path) as f:
            ob = ad.io.read_elem(f["obs"])
            xy = ad.io.read_elem(f["obsm/spatial"])
            x = ad.io.read_elem(f["layers/counts"]).tocsr()
            genes = ad.io.read_elem(f["var"]).index
            released = json.loads(f["obst"][()])
        ob["cell_type"] = _broad(ob.cell_subtype)
        ob["eligible"] = ob.cell_type == "Malignant"
        labelled = ob.eligible & ob.clone.notna()
        ob["clone_id"] = (mouse + "_" + ob.tumor.astype(str)).where(labelled)
        for key in ["clade_25", "clade_100", "clade_400", "family_10d"]:
            ob[key] = pd.Series(index=ob.index, dtype="str")
        for name, tree in released.items():
            if name.endswith("_collapsed"):
                continue
            leaves = [node for node,children in tree["edges"].items() if not children]
            if not set(leaves).issubset(set(ob.index)):
                raise ValueError(f"{mouse} {name} tree leaves without cell metadata")
            assignment, info = clades(tree, leaves, f"{mouse}_{name}")
            for col, labels in assignment.items():
                ob.loc[leaves, col] = pd.Series(labels)
            trees.append(dict(mouse=mouse, tree=name, leaves=len(leaves), **info))
        del released
        obs = ob[["cell_type", "cell_subtype", "eligible", "clone_id", "clade_25",
                  "clade_100", "clade_400", "family_10d", "tumor", "clone", "type"]]
        for sid in sorted(ob["sample"].unique()):
            sel = (ob["sample"]==sid).to_numpy()
            a = section(x[sel], genes, xy[sel], obs.loc[sel], "D2", sid, mouse, "MERFISH/MERSCOPE")
            if ref:
                a.uns["reference"] = ref
            sections.append(persist(root, a))
        del ob, x, obs
    pd.DataFrame(trees).to_csv(root / "results/DATA/tables/D2_trees.tsv", sep="\t", index=False)
    first = [s for s in sections if not s["section"].startswith("M3")]
    n1, n3 = sum(s["cells"] for s in first), sum(t["leaves"] for t in trees if t["mouse"]=="M3")
    flags = []
    if len(first) != 5 or abs(n1/368722-1) > .1 or abs(n3/10061-1) > .1:
        flags.append("count_mismatch")
    return summary(root, "D2", sections, flags, source=meta["doi"] + "; GSE290975",
                   version=meta["version"], licence=meta["license"]["name"] or "none stated",
                   eligible_population="Malignant",
                   checks=f"M1/M2 {len(first)}/5 sections, {n1}/368722 cells. M3 {n3}/10061 tree leaves. "
                          "Counted seeded tumours within sections. Latest M3 file ID used; raw counts, "
                          "spatial coordinates and subtype annotations from the tracing objects.")


def load_space_seq(root, files):
    formats = {}
    for p in files:
        with gzip.open(p, "rt", encoding="utf-8") as f:
            first = next(f).strip()
            if first == "barcode\tTA":
                formats[p.name] = "barcode plus TA"
            elif re.fullmatch(r"[ACGTN,]+", first) and "AlleleColonies" in p.name:
                formats[p.name] = "allele colonies"
            elif "AlleleAnnotations" in p.name:
                formats[p.name] = "allele annotations"
            else:
                raise ValueError(f"Unrecognized SPACE-seq table {p.name}")
    return row("D3", "rejected", "missing_counts", platform="bead array",
               source="GSE327939; GSE326431; GSE327687",
               checks=f"{len(formats)} allele/lineage tables. No spatial expression matrix or coordinates.")


def tenx(path):
    with h5py.File(path) as f:
        m = f["matrix"]
        x = sparse.csr_matrix((m["data"][:], m["indices"][:], m["indptr"][:]),
                              shape=tuple(m["shape"][:][::-1]))
        features = m["features/name"].asstr()[:]
        barcodes = m["barcodes"].asstr()[:]
    return x, features, barcodes


def load_perturb(root, files):
    sections = []
    for path in sorted(p for p in files if p.name.endswith("_filtered_feature_bc_matrix.h5")):
        sid = path.name.split("_")[0]
        def find(suffix):
            return next(p for p in files if p.name.startswith(sid+"_") and p.name.endswith(suffix))
        x, genes, bc = tenx(path)
        coords = pd.read_csv(find("_tissue_positions_list.csv.gz"), header=None, index_col=0)
        obs = pd.read_csv(find("_spot_annotation.csv.gz"), index_col="barcode")
        with gzip.open(find("_scalefactors_json.json.gz"), "rt") as f:
            px = json.load(f)["spot_diameter_fullres"]
        # The published spot diameter is 55 micrometres.
        take = np.isin(bc, obs.index)
        if not take.any():
            raise AdmissionError("missing_coordinates", "No overlapping spot barcodes")
        spot = obs.loc[bc[take]].copy()
        xy = coords.loc[spot.index,[5,4]].to_numpy()*55/px
        spot["eligible"] = spot.kmeans.eq("tumor")
        spot["cell_type"] = spot.kmeans
        spot["clone_id"] = spot.phenotypes.where(spot.eligible & spot.phenotypes.ne("periphery"))
        a = section(x[take], genes, xy, spot, "D6", sid, sid, "Visium")
        sections.append(persist(root, a))
    return summary(root, "D6", sections, [] if len(sections)==4 else ["count_mismatch"],
                   source="GSE193460", eligible_population="tumor spots",
                   checks=f"Observed {len(sections)}/4 sections. Eligible tumour spots by section "
                          + ", ".join(str(s["eligible"]) for s in sections)
                          + ". Lesion phenotypes recorded excluding periphery.")


def _summit_csv(path, coordinates):
    import csv
    with gzip.open(path, "rt", encoding="utf-8") as f:
        bc = pd.Index(next(csv.reader([next(f)]))[1:])
        if not bc.is_unique:
            raise ValueError(f"{path.name} duplicate spot barcodes")
        names, pointers, indices, data = [], [0], [], []
        for line in f:
            gene, vals = line.rstrip().split(",", 1)
            names.append(gene.strip('"'))
            v = np.fromstring(vals, dtype=np.int32, sep=",")
            if len(v) != len(bc):
                raise ValueError(f"{path.name} count row incomplete")
            idx = np.flatnonzero(v)
            pointers.append(pointers[-1] + len(idx))
            indices.append(idx)
            data.append(v[idx])
    x = sparse.csr_matrix((np.concatenate(data), np.concatenate(indices), pointers),
                          shape=(len(names), len(bc))).T
    positions = pd.read_csv(coordinates, sep="\t", header=None, names=["barcode", "x", "y"])
    positions = positions.drop_duplicates(subset="barcode", keep=False).set_index("barcode")
    keep = bc.isin(positions.index)
    return x.tocsr()[keep], names, positions.loc[bc[keep]].to_numpy(), bc[keep], int((~keep).sum())


def load_summit(root, files):
    sections = []
    lost = 0
    for p in sorted(files):
        sid = p.name.split("_")[0]
        if p.name.endswith(".h5ad"):
            with h5py.File(p) as f:
                x = ad.io.read_elem(f["X"])
                genes = ad.io.read_elem(f["var"]).index
                obs = ad.io.read_elem(f["obs"])
                if "nCount_RNA" in obs and not np.all(
                    np.asarray(x.sum(axis=1)).ravel() == obs.nCount_RNA.values
                ):
                    raise AdmissionError("missing_counts", "X does not recover the RNA library size")
                xy = ad.io.read_elem(f["obsm/X_spatial"])
                bars = obs.index
        elif p.name.endswith("counts.csv.gz"):
            pos = next(q for q in files if q.name.startswith(sid+"_") and q.name.endswith("BeadBarcodes.txt.gz"))
            x, genes, xy, bars, unmatched = _summit_csv(p, pos)
            lost += unmatched
        else:
            continue
        # Takara Seeker support article 137541: 1 image pixel ~ 0.647 micrometres.
        a = section(x, genes, xy*.647, pd.DataFrame(index=bars), "D5", sid, sid, "bead array")
        a.uns["pixel_scale_source"] = (
            "https://help.takarabio.com/36168/kb/article/137541/what-is-the-unit-of-the-spatial-"
            "coordinates-from-the-seeker-primary-analysis-pipeline-how-do-i-convert-them-to-m")
        sections.append(persist(root, a))
    return summary(root, "D5", sections, ["no_celltypes", "no_clone_labels"],
                   source="GSE309560; GSE309537", eligible_population="all positioned beads",
                   checks=f"RDS allele objects excluded. {lost} unmatched or ambiguous CSV bead positions excluded. "
                          "Xenograft scRNA matrix is pooled. No separate cell line samples listed.")


def _stream_market(path, group, shape):
    """Stream grouped MM triples into CSR or CSC without a multi-GB COO copy.

    Files are either gene-major or cell-major, with non-monotone group IDs.
    Return the axis permutations for the corresponding metadata arrays.
    """
    with gzip.open(path, "rt") as f:
        line = next(f)
        while line.startswith("%"):
            line = next(f)
        n_genes, n_cells, nnz = map(int, line.split())
        if (n_cells, n_genes) != shape:
            raise ValueError(f"{path.name} expression and metadata dimensions differ")
        group.attrs["shape"] = np.asarray(shape, dtype=np.int64)
        group.attrs["encoding-version"] = "0.1.0"
        chunks = (min(131072, nnz),)
        idx = group.create_dataset("indices", (nnz,), dtype="i4", chunks=chunks, compression="lzf")
        dat = group.create_dataset("data", (nnz,), dtype="i4", chunks=chunks, compression="lzf")
        offset, last = 0, None
        chunk_ids, pointers = [], []
        with pd.read_csv(f, sep=r"\s+", header=None, chunksize=524288, dtype=np.int32) as reader:
            for chunk in reader:
                gene, cell, value = chunk.to_numpy().T
                if offset == 0:
                    csr = np.count_nonzero(np.diff(cell)) < np.count_nonzero(np.diff(gene))
                    group.attrs["encoding-type"] = "csr_matrix" if csr else "csc_matrix"
                if (gene.min() < 1 or gene.max() > n_genes or cell.min() < 1 or
                        cell.max() > n_cells or value.min() < 0):
                    raise ValueError("Invalid counts or indices in Matrix Market release")
                major, minor = (cell, gene) if csr else (gene, cell)
                start = np.flatnonzero(np.r_[major[0] != last, np.diff(major) != 0])
                chunk_ids.extend(major[start]-1)
                pointers.extend(offset+start)
                last = major[-1]
                idx[offset:offset+len(chunk)] = minor-1
                dat[offset:offset+len(chunk)] = value
                offset += len(chunk)
        n_major = n_cells if csr else n_genes
        if nnz != offset or len(set(chunk_ids)) != len(chunk_ids):
            raise ValueError(f"{path.name} incomplete or ungrouped Matrix Market file")
        missing = np.setdiff1d(np.arange(n_major), chunk_ids)
        order = np.r_[chunk_ids, missing]
        pointers.extend([nnz]*(len(missing)+1))
        group.create_dataset("indptr", data=np.asarray(pointers, np.int32))
        return (order, np.arange(n_genes)) if csr else (np.arange(n_cells), order)


def darlin_section(root, matrix):
    sid, sample = matrix.name.split("_", 1)
    stem = matrix.name.removesuffix("-matrix.mtx.gz")
    def table(suffix):
        return pd.read_csv(matrix.with_name(stem+"-"+suffix+".tsv.gz"), sep="\t",
                           header=None, na_filter=False)
    obs = pd.DataFrame(index=pd.Index(table("barcodes")[0]))
    pos = table("barcodes_pos").set_index(0)
    # GSM8979564 reports 35 pixels corresponding to 11.9 micrometres.
    xy = pos.loc[obs.index].to_numpy(dtype=float)*(11.9/35)
    genes = pd.Index(table("features")[1], dtype=str)
    dest = root / "data/processed/D7" / (sid + ".h5ad")
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(".partial")
    with h5py.File(part, "w") as f:
        f.attrs["encoding-type"] = "anndata"
        f.attrs["encoding-version"] = "0.1.0"
        ci, gi = _stream_market(matrix, f.create_group("X"), (len(obs), len(genes)))
        a = section(sparse.csr_matrix((len(obs),len(genes)), dtype=np.int32),
                    genes[gi], xy[ci], obs.iloc[ci], "D7", sid, sample.split("_")[0], "BMKMANU S3000")
        a.uns["segmentation"] = "Cellpose as released"
        ad.settings.allow_write_nullable_strings = True
        for key in ["obs", "var", "uns", "obsm", "obsp"]:
            value = getattr(a, key)
            ad.io.write_elem(f, key, value if key in ("obs", "var") else dict(value))
    check = ad.read_h5ad(part, backed="r")
    try:
        if check.shape != a.shape or check.X.shape != a.shape:
            raise ValueError("Invalid backed AnnData write")
    finally:
        check.file.close()
    part.replace(dest)
    return dict(section=sid, cells=a.n_obs, eligible=a.n_obs, genes=a.n_vars,
                clones=0, platform=a.uns["platform"])


def load_darlin(root, files):
    sections = [darlin_section(root, p) for p in sorted(files) if p.name.endswith("-matrix.mtx.gz")]
    return summary(root, "D7", sections, ["no_celltypes", "no_clone_labels"],
                   source="GSE296896; GSE296897", eligible_population="all segmented cells",
                   checks="Cellpose masks, 11.9 um per 35 px (GSM8979564). "
                          "Only allele counts and serialized QS objects available for labels. "
                          "BMKMANU S3000 kept as a distinct platform.")


# Published cell state lookup. Read as plain text at commit c2fa7568ee48a9e35bbc6ecd88378c6768b23e00.
# github.com/mattjones315/KPSpatial-release, Figure3/scripts/compute_slidetags_plasticities.py
TUMOUR_STATES = {"AT1-like","AT2-like","Ciliated cell","Club cell","Early EMT","Early gastric",
                 "Endoderm-like","Gastric-like","High-plasticity cell state","Late gastric",
                 "Neuronal-like","Pre-EMT"}


def _kp_section(path, handle, meta):
    """Treat tumour masks as eligibility annotations, never as clone labels."""
    tags = "/slidetags/" in path
    if tags:
        match = re.search(r"Layer(\d+)\.Puck(\d+)", path)
        if not match:
            raise ValueError(f"Unknown Slide-tags puck: {path}")
        sid = "L%s_Puck%s"%match.groups()
    else:
        sid = Path(path).name.removesuffix("_adata.h5ad")
    mouse = meta.loc[sid,"Mouse"]
    with h5py.File(handle,"r") as f:
        ob = ad.io.read_elem(f["obs"])
        xy = np.asarray(ad.io.read_elem(f["obsm/spatial"]),dtype=float)
        x = ad.io.read_elem(f["X"]).tocsr()
        genes = ad.io.read_elem(f["var"]).index
    keep = np.isfinite(xy).all(1)
    if not keep.any():
        raise AdmissionError("missing_coordinates",f"{sid} lacks positioned measurements")
    selected = ob.loc[keep].copy()
    if tags:
        selected["eligible"] = selected.cell_type.isin(TUMOUR_STATES)
        selected["cell_subtype"] = selected.cell_type
        selected["cell_type"] = selected.cell_type.astype(str).where(~selected.eligible, "Malignant")
    else:
        selected["eligible"] = selected.tumor.astype(str).str.lower().eq("true")
        selected["cell_type"] = np.where(selected.eligible,"Malignant","unassigned")
    cols = ["cell_type","eligible","cell_subtype","tumor","tumor_id","tumor_boundary","targetsite"]
    # Preserve puck coordinates using the nominal pixel-to-micron calibration.
    scale = 1.0 if tags else (.647 if sid.startswith("Curio") else .65)
    a = section(x[keep], genes, xy[keep]*scale, selected[[c for c in cols if c in selected]],
                "D4", sid, mouse, "Slide-tags" if tags else "bead array")
    a.uns["pixel_scale_um"] = scale
    a.uns["pixel_scale_source"] = ("CellBender coordinate tables x_um, y_um" if tags else
                                   "Takara Seeker support article 137541" if sid.startswith("Curio")
                                   else "https://pmc.ncbi.nlm.nih.gov/articles/PMC11564109/")
    return a, dict(puck=sid, mouse=mouse, platform=a.uns["platform"], source_n=len(ob),
                   nonfinite_positions=int((~keep).sum()), tumour_labels=ob.tumor_id.nunique(),
                   subclone_column=any(c in ob for c in ["subclone","clone","clone_id","subclone_id"]),
                   pixel_size_um=scale)


def load_kp(root, archive, meta):
    import io
    import tarfile
    import tempfile
    import shutil
    sections, diagnostics, inventory = [], [], []
    tables = root / "results/DATA/tables"
    temp = root / "data/processed/D4"
    temp.mkdir(exist_ok=True, parents=True)
    metadata = None
    with tarfile.open(archive, "r|gz", bufsize=2**20) as tar:
        for member in tar:
            if not member.isfile():
                continue
            path = member.name
            inventory.append((path,member.size))
            if path == "KPSpatial_Data/KPSpatial_meta.tsv":
                metadata = pd.read_csv(io.BytesIO(tar.extractfile(member).read()), sep="\t",index_col="Puck")
                continue
            # Merged layers and CellBender intermediates duplicate observations.
            if not re.fullmatch(
                    r"KPSpatial_Data/(slideseq/expression/[^/]+_adata|"
                    r"slidetags/expression/adata_slidetags\.Layer\d+\.Puck\d+)\.h5ad",path):
                continue
            if metadata is None or member.size > shutil.disk_usage(temp).free:
                raise AdmissionError("size","Archive order or unpacked size precludes streaming")
            if "/slideseq/" in path and Path(path).name.removesuffix("_adata.h5ad") not in metadata.index:
                continue
            # No archive member name is used as an extraction destination.
            with tempfile.TemporaryFile(dir=temp) as stream:
                shutil.copyfileobj(tar.extractfile(member),stream,2**20)
                stream.seek(0)
                a, info = _kp_section(path, stream, metadata)
                diagnostics.append(info)
                sections.append(persist(root,a))
                del a
    pd.DataFrame(inventory,columns=["path","bytes"]).to_csv(tables/"D4_inventory.tsv",sep="\t",index=False)
    pd.DataFrame(diagnostics).to_csv(tables/"D4_pucks.tsv",sep="\t",index=False)
    n_seq = sum(q["platform"]=="bead array" for q in sections)
    n_tags = sum(q["platform"]=="Slide-tags" for q in sections)
    flags = ["no_clone_labels","nominal_pixel_scale","unpaired_tumours"]
    if abs(n_seq/44-1)>.1 or n_tags!=5:
        flags.append("count_mismatch")
    if any(q["subclone_column"] for q in diagnostics):
        raise ValueError("New subclone column requires schema validation")
    kp_audit(root, archive)
    return kp_summary(root, sections, flags, meta, n_seq, n_tags)


def kp_summary(root, sections, flags, meta, n_seq, n_tags):
    return summary(root, "D4", sections, flags, source="10.5281/zenodo.19771804",
                   version=meta["id"], licence=meta["metadata"]["license"]["id"],
                   eligible_population="tumour-positive beads; annotated malignant states on Slide-tags",
                   checks=f"Slide-seq {n_seq}/44 and Slide-tags {n_tags}/5 arrays. "
                          "Tumour IDs are local to pucks. Shared mouse does not establish a tumour match. "
                          "No released subclone labels. No tumour with two lineageGrp values supported "
                          "by 100 tumour-positive beads each. Slide-seq uses nominal pixel scales. "
                          "Slide-tags x_um/y_um coordinates verified. Dropouts have no positions.")


def kp_audit(root, archive):
    """Measure assignment completeness and check released barcode group fields."""
    import tarfile
    import io
    out = root / "results/DATA/tables"
    temp = root / "data/processed/D4"
    coords = {}
    with tarfile.open(archive, "r|gz", bufsize=2**20) as tar:
        for member in tar:
            path = member.name
            if not member.isfile() or not path.startswith("KPSpatial_Data/slide"):
                continue
            if path.endswith("_allele_table.tsv"):
                t = pd.read_csv(io.BytesIO(tar.extractfile(member).read()), sep="\t",
                                usecols=lambda v: v in ("cellBC","lineageGrp"),dtype="str")
                label = Path(path).name.removesuffix("_allele_table.tsv")
                if "lineageGrp" in t and re.fullmatch(r"[a-zA-Z0-9_]+", label):
                    distinct = t.drop_duplicates()
                    if distinct.cellBC.duplicated().any():
                        raise ValueError(f"{label} has conflicting group IDs")
                    distinct.set_index("cellBC").to_csv(temp/(label+".tsv"),sep="\t")
            if "/cellbender/coordinates_df_kptracer_" in path and path.endswith(".txt"):
                t = pd.read_csv(io.BytesIO(tar.extractfile(member).read()),sep=" ",index_col=0)
                library = path.split("_")[-1].removesuffix(".txt")
                coords[library] = t.set_index("cell_bc")[["x_um","y_um"]]
                if not re.fullmatch(r"L\d+", library):
                    raise ValueError("Invalid library ID")
                coords[library].to_csv(temp/(library+".tsv"),sep="\t")
    audit_labels_and_positions(root)


def audit_labels_and_positions(root):
    """Distinguish integration groups from tumour subclones; inspect positional coverage."""
    from scipy.spatial import cKDTree
    out = root / "results/DATA/tables"
    temp = root / "data/processed/D4"
    labels, positions = [], []
    for path in sorted(temp.glob("*.h5ad")):
        sid = path.stem
        a = ad.read_h5ad(path, backed="r")
        obs = a.obs.copy()
        xy = a.obsm["spatial"].copy()
        a.file.close()
        labels_name = sid
        if sid.startswith("L"):
            layer, puck = sid.split("_")
            labels_name = f"{puck}_Layer{layer[1:]}"
            libs = obs.index.str.split(".",regex=False).str[0]
            for lib in pd.unique(libs):
                if not re.fullmatch(r"L\d+",lib):
                    raise ValueError(f"{sid} invalid library")
                df = pd.read_csv(temp/(lib+".tsv"),sep="\t",index_col=0)
                table = df.dropna().to_numpy()
                dist, selected = cKDTree(table).query(xy[libs==lib])
                if dist.max() > 1e-5:
                    raise ValueError(f"{lib} coordinates disagree with x_um/y_um")
                present = np.zeros(len(table),dtype=bool)
                present[selected] = True
                radius = np.linalg.norm(table-np.median(table,axis=0),axis=1)
                inside = radius <= np.median(radius)
                positions.append(dict(puck=sid,library=lib,n=len(df),assigned=len(table),
                                      lost=len(df)-len(table),estimated_fraction=len(table)/len(df),
                                      released=len(dist),max_delta_um=dist.max(),
                                      retained_inner=present[inside].mean(),
                                      retained_outer=present[~inside].mean()))
        t = pd.read_csv(temp/(labels_name+".tsv"),sep="\t",index_col=0,dtype="str")
        groups = t.lineageGrp.reindex(obs.index)
        eligible = obs.eligible & obs.tumor_id.ne("non-tumor")
        counts = pd.crosstab(obs.tumor_id[eligible],groups)
        qualifying = int(((counts >= 100).sum(axis=1)>=2).sum())
        labels.append(dict(puck=sid,groups=t.lineageGrp.nunique(),
                           unique_barcodes=len(t),overlap=int(groups.notna().sum()),
                           eligible_groups=groups[eligible].nunique(),two_groups_ge_100=qualifying,
                           max_second_group=max((sorted(r,reverse=True)[1] if len(r)>1 else 0
                                                 for r in counts.to_numpy()),default=0)))
    pd.DataFrame(positions).to_csv(out/"D4_assignment.tsv",sep="\t",index=False)
    pd.DataFrame(labels).to_csv(out/"D4_lineage_groups.tsv",sep="\t",index=False)
    if any(r["two_groups_ge_100"] for r in labels):
        raise ValueError("Check integration groups against released tumour clade labels")







