"""Reconcile the archived Perturb-map counts and outlines from public GEO tables.

Run from the repository root with python -m integration.regions.d6.
Only aggregate annotations and digests are written. No archived code is imported.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = Path("integration/archive/Exp1_Claude/spaceclones/results")
RAW = Path("spaceclones/data/raw/D6")
CACHE = Path("integration/regions/data/D6")
OUT = Path("integration/regions/tables")
SAMPLES = {"KP_1": ("GSM5808054", "4.1"), "KP_2": ("GSM5808055", "4.3"),
           "KP_3": ("GSM5808056", "5.1"), "KP_4": ("GSM5808057", "7.2")}


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def input_directory(root):
    """Prefer a complete independent download when available."""
    cache = Path(root) / CACHE
    return cache if (cache / ".verified").is_file() else Path(root) / RAW


def write(frame, path):
    frame.to_csv(path, sep="\t", index=False, lineterminator="\n", na_rep="NA")


def matrix(path):
    """Transpose a 10x column-compressed matrix without reordering spots."""
    with h5py.File(path, "r") as f:
        def read(name):
            obj = f
            for step in name.split("/"):
                if not isinstance(obj.get(step, getlink=True), h5py.HardLink):
                    raise ValueError(f"Unexpected HDF5 link at {name}")
                obj = obj[step]
            if obj.is_virtual or obj.external or obj.size > 60_000_000:
                raise ValueError(f"Unexpected HDF5 dataset at {name}")
            return obj[:]

        ptr = read("matrix/indptr").astype(np.int64)
        idx = read("matrix/indices").astype(np.int64)
        values = read("matrix/data")
        n_genes, n_spots = map(int, read("matrix/shape"))
        barcodes = pd.Index(read("matrix/barcodes").astype(str), name="barcode")
        genes = read("matrix/features/name").astype(str)
        keep = read("matrix/features/feature_type").astype(str) == "Gene Expression"
    if (len(ptr) != n_spots + 1 or ptr[0] != 0 or ptr[-1] != len(idx) or len(idx) != len(values)
            or np.any(np.diff(ptr) < 0) or idx.min() < 0 or idx.max() >= n_genes
            or values.dtype.kind not in "ui" or np.any(values < 0) or values.max() > np.iinfo(np.int32).max
            or len(barcodes) != n_spots or not barcodes.is_unique or len(genes) != n_genes):
        raise ValueError("Invalid 10x matrix")
    x = sparse.csr_matrix((values.astype(np.int32), idx, ptr), shape=(n_spots, n_genes))
    x.sum_duplicates()
    x.eliminate_zeros()
    return x[:, keep], barcodes, genes[keep]


def load_section(root, section):
    accession, animal = SAMPLES[section]
    base = input_directory(root)
    prefix = f"{accession}_{section}_"
    x, barcodes, genes = matrix(base / (prefix + "filtered_feature_bc_matrix.h5"))
    ann = pd.read_csv(base / (prefix + "spot_annotation.csv.gz"), index_col="barcode")
    pos = pd.read_csv(base / (prefix + "tissue_positions_list.csv.gz"), header=None,
                      names=["barcode", "tissue", "row", "col", "pixel_y", "pixel_x"], index_col="barcode")
    if not ann.index.is_unique or not pos.index.is_unique or not ann.index.isin(barcodes).all():
        raise ValueError("Annotation and matrix keys disagree")
    use = barcodes.isin(ann.index)
    obs = ann.loc[barcodes[use]].join(pos, validate="one_to_one")
    if obs[["row", "col"]].isna().any().any() or not obs.tissue.eq(1).all():
        raise ValueError("Missing or off-tissue annotation")
    obs["x_um"] = obs.col * 50.
    obs["y_um"] = obs.row * 50. * np.sqrt(3.)
    obs["eligible"] = obs.kmeans.eq("tumor")
    obs["region"] = obs.phenotypes.where(obs.eligible & obs.phenotypes.ne("periphery"))
    obs["section_id"] = section
    obs["accession"] = accession
    obs["mouse"] = animal.split(".")[0]
    obs.attrs.update(h5_spots=len(barcodes), mouse_title=animal)
    return obs, x[use], genes


def load_outlines(root=ROOT):
    """Return original 25+ spot D6 shapes, centred in pitch units and in absolute µm."""
    rows = []
    for section in SAMPLES:
        obs, _, _genes = load_section(root, section)
        for ph, group in obs.dropna(subset=["region"]).groupby("region", sort=False):
            if len(group) < 25:
                continue
            points = group[["x_um", "y_um"]].to_numpy(dtype=float)
            rows.append(dict(template_id=f"D6|{section}|{ph}", section_id=section,
                             mouse=group.mouse.iloc[0], phenotype=ph, n_cells=len(points),
                             size_class=25 if len(points) < 50 else 100,
                             xy=(points - points.mean(0)) / 100., xy_um=points))
    return rows


def components(points):
    """Induced six-neighbour Visium graph, excluding connections across missing spots."""
    edges = cKDTree(points).query_pairs(100.000001, output_type="ndarray")
    adj = sparse.csr_matrix((np.ones(len(edges)), edges.T), shape=(len(points), len(points)))
    return connected_components(adj, directed=False)[1]


def _validate_templates(root):
    path = root / ARCHIVE / "E1/tables/shape_templates.parquet"
    old = pd.read_parquet(path, filters=[("dataset", "==", "D6")])
    outlines = load_outlines(root)
    if set(old.template_id) != {r["template_id"] for r in outlines}:
        raise ValueError("Different source shapes")
    results = []
    for row in outlines:
        group = old[old.template_id == row["template_id"]]
        xy = row.pop("xy")
        row.pop("xy_um")
        delta = np.abs(group[["x", "y"]].to_numpy() - xy).max()
        if delta > 1e-5 or not group.size_class.eq(row["size_class"]).all():
            raise ValueError(f"Archived shape differs for {row['template_id']}, maximum gap {delta}")
        results.append(dict(**row, max_error_pitch=delta))
    return pd.DataFrame(results)


def audit(root=ROOT):
    root = Path(root)
    out = root / OUT
    out.mkdir(exist_ok=True, parents=True)
    manifest = pd.read_csv(root / "spaceclones/results/DATA/tables/D6_manifest.tsv", sep="\t")
    for row in manifest.itertuples():
        if digest(input_directory(root) / row.name) != row.sha256:
            raise ValueError(f"Unexpected hash for {row.name}")
    old = pd.read_csv(root / ARCHIVE / "E6/tables/lesions.tsv", sep="\t")
    summary, labels, members = [], [], []
    for section in SAMPLES:
        obs, x, genes = load_section(root, section)
        key = dict(section_id=section, accession=obs.accession.iloc[0], animal=obs.attrs["mouse_title"],
                   mouse=obs.mouse.iloc[0])
        selected = obs.region.notna()
        leiden = obs.leiden_clusters.notna()
        binary = x[:, genes == "WPRE"].toarray().ravel() >= 4
        mapped = obs.loc[leiden, ["phenotypes", "leiden_clusters"]].drop_duplicates()
        if (mapped.phenotypes.duplicated().any() or mapped.leiden_clusters.duplicated().any()
                or not obs.phenotypes.notna().equals(leiden)):
            raise ValueError("Phenotype and Leiden do not have a one-to-one mapping")
        check = old[old.section == section].set_index("lesion").n_spots.to_dict()
        if check != obs.loc[selected, "region"].value_counts().to_dict():
            raise ValueError("Different region counts from E6")
        summary.append(dict(**key, matrix=obs.attrs["h5_spots"], annotated=len(obs),
                            eligible=int(obs.eligible.sum()), passes_total=len(obs)>=1000,
                            passes_eligible=obs.eligible.sum()>=1000, leiden=int(leiden.sum()),
                            wpre_ge4=int(binary.sum()), wpre_mismatch=int((binary != leiden).sum()),
                            retained=int(selected.sum()), groups=len(check),
                            kp=int(obs.region.str.startswith("KP_", na=False).sum()),
                            tgfbr2=int(obs.region.str.startswith("Tgfbr2", na=False).sum()),
                            barcode_sha256=hashlib.sha256("\n".join(obs.index).encode()).hexdigest(),
                            eligibility_sha256=hashlib.sha256(obs.eligible.to_numpy("u1").tobytes()).hexdigest()))
        cols = ["kmeans", "phenotypes", "leiden_clusters"]
        for (kind, ph, le), part in obs.groupby(cols, dropna=False, sort=False):
            group = dict(**key, kmeans=kind, phenotype=ph, leiden=le,
                         region=bool(part.region.notna().all()))
            ids = components(part[["x_um", "y_um"]].to_numpy())
            n = np.bincount(ids)
            labels.append(dict(**group, spots=len(ids), components=len(n), largest=n.max()))
            for label, count in enumerate(n, start=1):
                members.append(dict(**group, component=label, spots=count))
    write(pd.DataFrame(summary), out / "sections.tsv")
    write(pd.DataFrame(labels), out / "phenotypes.tsv")
    write(pd.DataFrame(members), out / "components.tsv")
    write(_validate_templates(root), out / "outlines.tsv")
    write(manifest[["name", "url", "size", "sha256"]], out / "inputs.tsv")
    print(pd.DataFrame(summary).iloc[:, :15].to_string(index=False))


if __name__ == "__main__":
    audit()
