"""Reconcile historical section identities without importing either study.

The local pass hashes the Codex processed matrices and independently decodes
the public inputs named by Claude for the shared Xenium and SUMMIT sections.
All file access to the frozen trees is read-only. No network calls.
"""
import gc
import gzip
import hashlib
import io
from pathlib import Path
import re
import zipfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
from scipy import sparse


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
X = ROOT / "spaceclones"
C = ROOT / "integration/archive/Exp1_Claude/spaceclones"
DT = X / "results/DATA/tables"
MALIGNANT = {"Invasive_Tumor", "Prolif_Invasive_Tumor", "DCIS_1", "DCIS_2"}
UNKNOWN = "unknown"


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, dtype=str)


def save(rows, name):
    pd.DataFrame(rows).to_csv(HERE / (name+".tsv"), sep="\t", index=False, lineterminator="\n")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def digest(values):
    return hashlib.sha256(values).hexdigest()


def ids_digest(ids):
    strings = [str(x) for x in ids]
    if len(set(strings)) != len(strings) or any("\n" in x for x in strings):
        raise ValueError("Nonunique or multiline identifiers")
    return digest("\n".join(strings).encode())


def count_hash(blocks, rows, genes, orientation="CSR"):
    """Canonical compressed sparse matrix, independent of chunk size."""
    header = hashlib.sha256(f"{rows} {len(genes)} {ids_digest(genes)}\n".encode())
    if orientation == "CSC":
        header.update(b"CSC\n")
        major, minor = len(genes), rows
    elif orientation == "CSR":
        major, minor = rows, len(genes)
    else:
        raise ValueError("Unexpected storage")
    counts, indices, lengths = (hashlib.sha256() for _ in range(3))
    size = 0
    for block in blocks:
        if block.shape[1] != minor or not np.isfinite(block.data).all() or (
                (block.data < 0).any() or (block.data > np.iinfo(np.int32).max).any() or
                (block.data != block.data.astype(np.int32)).any()):
            raise ValueError("Unexpected count schema")
        block = block.tocsr().astype("<i4", copy=True)
        block.sum_duplicates()
        block.eliminate_zeros()
        block.sort_indices()
        lengths.update(np.diff(block.indptr).astype("<i4").tobytes())
        indices.update(block.indices.astype("<i4", copy=False).tobytes())
        counts.update(block.data.tobytes())
        size += block.shape[0]
    if size != major:
        raise ValueError("Missing or repeated matrix rows")
    header.update(lengths.digest() + indices.digest() + counts.digest())
    return header.hexdigest()


def slices(block):
    """Stream compressed matrices by their stored major axis."""
    is_csc = block.attrs["encoding-type"] == "csc_matrix"
    indptr = block["indptr"][:]
    cols = int(block.attrs["shape"][0 if is_csc else 1])
    step = 256 if is_csc else 8192
    for i in range(0, len(indptr)-1, step):
        ptr = indptr[i:i+step+1]
        lo, hi = ptr[0], ptr[-1]
        yield sparse.csr_matrix((block["data"][lo:hi], block["indices"][lo:hi], ptr-lo),
                                shape=(len(ptr)-1, cols))


def fingerprint(ids, eligible, xy, genes, blocks, orientation="CSR"):
    xy = np.ascontiguousarray(xy, dtype="<f8")
    if xy.shape != (len(ids), 2) or not np.isfinite(xy).all() or len(eligible) != len(ids):
        raise ValueError("Invalid section axes")
    return dict(cells=len(ids), eligible=int(np.sum(eligible)), genes=len(genes),
                barcode_sha256=ids_digest(ids), eligibility_sha256=digest(np.asarray(eligible, "u1").tobytes()),
                coordinates_sha256=digest(xy.tobytes()), count_order=orientation,
                counts_sha256=count_hash(blocks, len(ids), genes, orientation))


def h5index(node):
    return pd.Index(ad.io.read_elem(node[node.attrs["_index"]])).astype(str)


def local(path):
    with h5py.File(path, "r") as f:
        result = fingerprint(h5index(f["obs"]), np.asarray(ad.io.read_elem(f["obs/eligible"]), bool),
                             f["obsm/spatial"][:], h5index(f["var"]), slices(f["X"]),
                             f["X"].attrs["encoding-type"].split("_")[0].upper())
        result["segmentation"] = f["uns/segmentation"][()].decode()
        result["nuclear"] = "layers/nuclear" in f
    result["processed_sha256"] = sha(path)
    return result


class CachedZip(io.RawIOBase):
    """Read only cached byte ranges of one S2 GEO ZIP. Holes are errors."""
    def __init__(self, chunks):
        super().__init__()
        self.ranges = {}
        self.pos = self.length = 0
        for path in chunks:
            left, right = map(int, re.search(r"\.(\d+)-(\d+)\.bin$", path.name).groups())
            if path.stat().st_size != right-left+1:
                raise ValueError("ZIP range size drift")
            self.ranges[left, right+1] = path
            self.length = max(right+1, self.length)

    def seekable(self):
        return True

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, self.length)[whence] + offset
        return self.pos

    def tell(self):
        return self.pos

    def read(self, size=-1):
        end = self.length if size < 0 else min(self.pos+size, self.length)
        for (start, stop), path in self.ranges.items():
            if start <= self.pos <= end <= stop:
                with path.open("rb") as f:
                    f.seek(self.pos-start)
                    contents = f.read(end-self.pos)
                self.pos = end
                return contents
        raise ValueError("Requested ZIP segment was not downloaded")


def tenx(path, cells, annotation=None):
    """Reconstruct the archived Claude Xenium loader using only matrix fields."""
    with h5py.File(path, "r") as f:
        node = f["matrix"]
        counts = sparse.csc_matrix((node["data"][:], node["indices"][:], node["indptr"][:]),
                                   shape=tuple(node["shape"][:]))
        counts.check_format(full_check=True)
        ids = pd.Index(node["barcodes"].asstr()[:])
        keep = node["features/feature_type"].asstr()[:] == "Gene Expression"
        genes = ad.utils.make_index_unique(pd.Index(node["features/name"].asstr()[:][keep]))
        x = counts.T.tocsr()[:, keep]
    cells = cells.set_index(cells.cell_id.astype(str)).reindex(ids)
    xy = cells[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
    eligible = np.ones(len(ids), bool)
    if annotation is not None:
        table = pd.read_csv(annotation)
        bars = table.Barcode
        if pd.api.types.is_numeric_dtype(bars):
            bars = bars.astype("int64")
        labels = table.set_index(bars.astype(str)).Cluster.reindex(ids).fillna("Unlabeled")
        eligible = labels.isin(MALIGNANT).to_numpy()
    return fingerprint(ids, eligible, xy, genes, [x])


def reconstruct(ds, gsm, evidence):
    """Verify local hashes against manifests before decoding inputs."""
    raw = X / "data/raw" / ds
    stored = read(DT / (ds+"_manifest.tsv")).set_index("name")
    records = read(C / "results/manifests" / (ds+"_MANIFEST.tsv")).set_index("file")

    def verify(path, *, fragment=False):
        observed = sha(path)
        row = stored.loc[path.name]
        if observed != row.sha256 or (not fragment and observed != records.loc[path.name].sha256):
            raise ValueError(f"Different or absent historical file hashes for {path.name}")
        source = path.name.split(".zip.")[0]+".zip" if fragment else path.name
        evidence.append(dict(dataset=ds, section_id=gsm, file=path.name, bytes=path.stat().st_size,
                             sha256=observed, source=row.url, claude_whole_file=records.loc[source].sha256,
                             identity="range only" if fragment else "both manifests"))
        return path

    columns = ["cell_id", "x_centroid", "y_centroid"]
    if ds == "S2":
        pieces = sorted(raw.glob(f"{gsm}*.zip.*.bin"))
        # Coordinates and counts need two member ranges and the archive tail.
        # Also hash the transcript range used for the Codex nuclear sensitivity.
        z = CachedZip([verify(p, fragment=True) for p in pieces])
        name = pieces[0].name.split(".zip.")[0]+".zip"
        if z.length != int(records.at[name, "bytes"]):
            raise ValueError("ZIP size differs between studies")
        with zipfile.ZipFile(z) as container:
            cells = pd.read_parquet(io.BytesIO(container.read("outs/cells.parquet")), columns=columns)
            matrix = io.BytesIO(container.read("outs/cell_feature_matrix.h5"))
        return tenx(matrix, cells, verify(next(raw.glob(f"{gsm}*_supervised.csv.gz"))))
    if ds == "S1":
        with gzip.open(verify(next(raw.glob(f"{gsm}*_cells.parquet.gz")))) as g:
            cells = pd.read_parquet(io.BytesIO(g.read()), columns=columns)
        return tenx(verify(next(raw.glob(f"{gsm}*_cell_feature_matrix.h5"))), cells)
    if ds != "D5":
        raise ValueError("Unexpected source")
    with h5py.File(verify(next(raw.glob(f"{gsm}*.h5ad"))), "r") as f:
        ids = h5index(f["obs"])
        genes = ad.utils.make_index_unique(h5index(f["var"]))
        obs = f["obs"]
        eligible = np.ones(len(ids), bool)
        if "seurat_clusters" in obs:
            labels = pd.Series(np.asarray(ad.io.read_elem(obs["seurat_clusters"])).astype(str))
            eligible = (labels == labels.value_counts().idxmax()).to_numpy()
        xy = f["obsm/X_spatial"][:, :2]
        result = fingerprint(ids, eligible, xy, genes, [sparse.csr_matrix(ad.io.read_elem(f["X"]))])
        result["scaled_coordinates_sha256"] = digest(np.asarray(xy*.647, dtype="<f8").tobytes())
        return result


def id_records():
    geo = read(HERE / "geo.tsv").drop_duplicates("accession").set_index("accession")
    pucks = read(DT / "D4_pucks.tsv").set_index("puck")
    d6 = read(ROOT / "integration/regions/tables/sections.tsv").set_index("accession")
    e3 = set(read(X / "results/E4/tables/sections.tsv").section_id)
    scores = set(read(X / "results/revision/scores/libraries.tsv").section_id)
    claude = pd.read_parquet(C / "results/E3/tables/fpr.parquet",
                             columns=["section", "dataset", "n_eligible"]).drop_duplicates()
    claude["gsm"] = claude.section.str.split("_").str[0]
    claude["gsm"] = [("GSM778015"+str(2+int(r.section[-1]))) if r.dataset == "S2" else
                     d6[d6.section_id == r.section].index[0] if r.dataset == "D6" else r.gsm
                     for r in claude.itertuples()]
    support = claude.set_index("gsm")
    if len(support) != 15 or not support.index.is_unique:
        raise ValueError("Claude E3 section roster changed")
    for ds in ["S2", "S1", "D5", "D6", "D2", "D4", "D7", "S3", "S4"]:
        roster = read(DT / f"{ds}_sections.tsv").rename(columns={"section": "section_id"})
        for item in roster.itertuples():
            sid = item.section_id
            donor, block, evidence = UNKNOWN, UNKNOWN, "not established"
            organism = "Mus musculus"
            if ds == "D2":
                accession = "10.6084/m9.figshare.28473866.v1"
                donor, evidence = sid.split("-")[0], "mouse in deposited section ID"
            elif ds == "D4":
                accession = "10.5281/zenodo.19771805"
                donor, evidence = pucks.loc[sid].mouse, "D4_pucks.tsv mouse"
            elif ds == "D6":
                accession = "GSE193460"
                donor, block, evidence = d6.at[sid, "mouse"], d6.at[sid, "animal"], "regions/tables/sections.tsv"
            else:
                sample = geo.loc[sid]
                accession, organism = sample.series, sample.organism
                if ds == "S2":
                    block = "sample_1" if sid != "GSM7780155" else "sample_2"
                    if block == "sample_1":
                        donor, evidence = "biopsy_1", "one patient inferred from shared biopsy of Rep1 and Rep2"
                if ds == "S1":
                    donor = re.search(r"patient \((L\d+)\)", sample.title)[1]
                    evidence = "patient in GEO title"
                if ds == "D7":
                    donor = sample.title.split("_")[0]
                    block = sample.title.split("_")[1].split(",")[0]
                    evidence = "specimen prefix only, group conservatively"
                if ds == "D5":
                    block = sample.title.removesuffix("_RNA_spatial")
                    evidence = "human cell line mixture in mouse" if sid == "GSM9269159" else "no patient ID"
                if ds == "S3":
                    block = sample.title.split("_")[-1]
                    evidence = "multiple tissue cores, no single donor"
                if ds == "S4":
                    block = re.search(r"FFPE_([A-Z]+_\d+_[A-Z]+)", sample.characteristics)[1]
                    evidence = "filename biological replicate, patient unknown"
            yield dict(dataset=ds, accession=accession, section_id=sid, organism=organism,
                       tissue_block=block, donor=donor, donor_evidence=evidence,
                       donor_key=ds+"-"+donor if donor != UNKNOWN else UNKNOWN, platform=item.platform,
                       codex_admitted=ds != "D6", codex_e3=sid in e3, codex_score=sid in scores,
                       claude_e3=sid in support.index, shape_source=ds in ("D2", "D6"),
                       claude_section=support.at[sid, "section"] if sid in support.index else "",
                       expected_cells=int(item.cells), expected_eligible=int(item.eligible),
                       expected_claude=int(support.at[sid, "n_eligible"]) if sid in support.index else None,
                       eligibility_rule=getattr(item, "eligible_population", {
                           "D2": "malignant", "D4": "tumour", "D6": "tumour", "D7": "all",
                           "D5": "all positioned beads"}.get(ds, "unknown")))


def run():
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    evidence, rows, matched = [], [], []
    d6 = read(ROOT / "integration/regions/tables/sections.tsv").set_index("accession")
    for entry in id_records():
        ds, sid = entry["dataset"], entry["section_id"]
        print(ds, sid, flush=True)
        path = X / "data/processed" / ds / (sid+".h5ad")
        data = local(path)
        if data["cells"] != entry.pop("expected_cells") or data["eligible"] != entry.pop("expected_eligible"):
            raise ValueError(f"Codex counts differ in {sid}")
        expected = entry.pop("expected_claude")
        rows.append(dict(**entry, study="Codex", native_section=sid, coordinate_units="um", **data))
        if expected is not None:
            if ds == "D6":
                other = {**data, "barcode_sha256": d6.at[sid, "barcode_sha256"],
                         "eligibility_sha256": d6.at[sid, "eligibility_sha256"],
                         "counts_sha256": UNKNOWN, "coordinates_sha256": UNKNOWN, "processed_sha256": UNKNOWN}
            else:
                other = reconstruct(ds, sid, evidence)
            if other["eligible"] != expected:
                raise ValueError(f"Claude counts differ in {sid}")
            coords = other.get("scaled_coordinates_sha256", other["coordinates_sha256"])
            checks = dict(barcodes=other["barcode_sha256"] == data["barcode_sha256"],
                          native_coordinates=other["coordinates_sha256"] == data["coordinates_sha256"],
                          scaled_coordinates=coords == data["coordinates_sha256"],
                          counts=other["counts_sha256"] == data["counts_sha256"],
                          eligibility=other["eligibility_sha256"] == data["eligibility_sha256"])
            if ds == "D6":
                for k in ("native_coordinates", "scaled_coordinates", "counts"):
                    checks[k] = "separate D6 audit"
            matched.append(dict(dataset=ds, section_id=sid, claude_section=entry["claude_section"],
                                codex_e3=entry["codex_e3"], codex_eligible=data["eligible"],
                                claude_eligible=expected, **checks))
            labels = dict(S2="four malignant classes", S1="all", D5="largest cluster if available", D6="tumour")
            other.update(eligibility_rule=labels[ds], nuclear=ds=="S2", segmentation="as released")
            rows.append({**entry, **other, "study":"Claude", "native_section":entry["claude_section"],
                         "coordinate_units":"nominal pixel" if ds=="D5" else "um"})
        gc.collect()
    append_culture(rows)
    save(matched, "crosswalk")
    save(evidence, "shared_inputs")
    save(rows, "sections")


def append_culture(rows):
    # D1 has one pooled geometric file and no E3 section records. The three
    # admission sections are not three identifiable recipient observations.
    info, = read(HERE / "culture.tsv").to_dict("records")
    rows.append(dict(study="Claude", dataset="D1", accession="grantkinsler/SpatialBarcodes",
                     organism="Homo sapiens", section_id="in_vitro", native_section="in_vitro",
                     donor=UNKNOWN, donor_key=UNKNOWN, tissue_block=UNKNOWN, donor_evidence="cultured cells",
                     cells=int(info["cells"]), eligible=int(info["cells"]), eligibility_rule="all", shape_source=True,
                     platform="seqFISH (culture)", coordinate_units=UNKNOWN, segmentation=UNKNOWN,
                     codex_e3=False, codex_score=False, claude_e3=False, codex_admitted=False,
                     barcode_sha256=info["barcode_sha256"], coordinates_sha256=info["coordinates_sha256"],
                     counts_sha256="no expression", eligibility_sha256=info["eligibility_sha256"]))


if __name__ == "__main__":
    run()
