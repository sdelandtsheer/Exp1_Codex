"""Section-level admission of public imaging assays, in acquisition order."""
import gzip
import io
import json
import re
import shutil
import tarfile
import zipfile
import struct
import zlib
import tempfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import sparse
from scipy.spatial import cKDTree

from .admission import AdmissionError, download, geo_files, row, _log
from .graph import build

ACCESSIONS = {"S1": ["GSE311609"], "S2": ["GSE243168", "GSE243275"],
              "S3": ["GSE308145", "GSE308146", "GSE308147", "GSE308148"],
              "S4": ["GSE277080"]}
REFERENCE = "bd552f76-1f1b-43a3-b9ee-0aace57e90d6"
S1_LICENCE = "GEO none stated; Dong et al. CELLxGENE reference CC BY 4.0"


def plan(root, config, dataset):
    """Count each file once; whole-series tarballs duplicate sample files."""
    entries = [e for acc in ACCESSIONS[dataset] for e in geo_files(root, config, dataset, acc)
               if e["kind"] == "File" and e["size"]]
    sizes = sum(e["size"] for e in entries)
    cap = min(config["max_disk_gb"] * 1e9 / 4, shutil.disk_usage(root).free)
    groups = {}
    for e in sorted(entries, key=lambda x: x["name"]):
        gsm = e["name"].split("_")[0]
        if not re.fullmatch("GSM[0-9]+", gsm):
            continue
        if dataset == "S2" and gsm.startswith("GSM77826") or dataset == "S3" and gsm == "GSM9238725":
            # Unannotated dissociated references, not spatial sections.
            continue
        groups.setdefault(gsm, []).append(e)
    out = root / "results/DATA/tables"
    out.mkdir(parents=True, exist_ok=True)
    path = out / (dataset + "_plan.json")
    if path.exists():
        return {k: groups[k] for k in json.loads(path.read_text())["samples"]}
    if sizes > cap:
        groups = dict(list(groups.items())[:8])
    path.write_text(json.dumps(dict(listed_bytes=sizes, cap_bytes=cap, samples=list(groups),
                                    truncated=sizes > cap), indent=2))
    return groups


def _broad(label):
    s = str(label).strip().lower().replace("_", " ")
    for term, pattern in [
        ("unassigned", r"^nan$|unassigned|unclassified|unknown|ambiguous|unlabeled|hybrid"),
        ("malignant", "malignant|tumou?r|cancer|invasive|dcis"),
        ("epithelial", "epithel|myoep|luminal"),
        ("fibroblast", "fibroblast|caf"),
        ("endothelial", "endotheli"),
        ("immune", r"immune|macro|dendrit|mast|t cell|killer|granul|monocyt|plasma|b cell|lymph|myeloid| dcs")
    ]:
        if re.search(pattern, s):
            return term
    return "other"


def _validate(counts):
    if counts.nnz == 0 or np.any(counts.data < 0) or not np.all(np.isfinite(counts.data)):
        raise ValueError("Empty, negative or nonfinite counts")
    if not np.all(np.equal(counts.data, np.floor(counts.data))):
        raise ValueError("Non-integer raw counts")
    return counts.astype(np.int32, copy=False)


def _fetch_reference(root, config, tissue):
    rec = download(root, config, "S1", dict(name="cellxgene_collection.json", version=REFERENCE,
                   url="https://api.cellxgene.cziscience.com/curation/v1/collections/" + REFERENCE))
    meta = json.loads(rec.read_text(encoding="utf-8"))
    asset, = [a for d in meta["datasets"] if d["title"].lower().startswith(tissue + " cancer")
              for a in d["assets"] if a["filetype"] == "H5AD"]
    if not asset["url"].startswith("https://datasets.cellxgene.cziscience.com/"):
        raise AdmissionError("access", "Unrecognised reference host")
    return download(root, config, "S1", dict(name=f"{tissue}.h5ad", url=asset["url"],
                    size=int(asset["filesize"]), version=meta["collection_version_id"]))


def _reference(path, output):
    """Use only the count layer, cell annotation and gene symbols from CELLxGENE."""
    with h5py.File(path, "r") as f:
        g = f["raw"] if "raw/X" in f else f
        x = ad.io.read_elem(g["X"]).tocsr()
        var = ad.io.read_elem(g["var"])
        labels = ad.io.read_elem(f["obs/cell_type"])
        if "feature_name" not in var:
            var = ad.io.read_elem(f["var"]).reindex(var.index)
        names = pd.Index(var["feature_name"].astype(str))
    obs = pd.DataFrame(dict(cell_type=[_broad(label) for label in labels]),
                       index=pd.RangeIndex(x.shape[0]).astype(str))
    ref = ad.AnnData(_validate(x), obs=obs, var=pd.DataFrame(index=names))
    ref.var_names_make_unique()
    output.parent.mkdir(exist_ok=True, parents=True)
    ref.write_h5ad(output)
    return ref


def _lognorm(x, target):
    x = x.astype(np.float32)
    lib = np.asarray(x.sum(axis=1)).ravel()
    return sparse.diags(target / np.maximum(lib, 1)) @ x


def transfer(x, genes, ref, config):
    """Rowwise Pearson correlation with broad-type centres, all shared genes."""
    common = genes.intersection(ref.var_names)
    if len(common) < 2:
        raise ValueError("No common expression panel")
    target = config["admission"]["transfer_log1p_shared_library"]
    def norm(a):
        a = _lognorm(a, target)
        a.data = np.log1p(a.data)
        return a
    x = norm(x[:, genes.get_indexer(common)])
    y = norm(ref.X[:, ref.var_names.get_indexer(common)])
    types = ref.obs["cell_type"].astype(str).to_numpy()
    groups = np.setdiff1d(types, ["unassigned"])
    centroids = np.vstack([np.asarray(y[types == t].mean(0)).ravel() for t in groups])
    centroids -= centroids.mean(1, keepdims=True)
    centroids /= np.maximum(np.linalg.norm(centroids, axis=1, keepdims=True), 1e-10)
    ss = np.asarray(x.power(2).sum(1)).ravel() - np.asarray(x.sum(1)).ravel()**2 / len(common)
    cor = (x @ centroids.T) / np.sqrt(np.maximum(ss[:, None], 1e-10))
    top = cor.max(axis=1)
    labels = groups[cor.argmax(axis=1)].astype(object)
    labels[top < config["admission"]["transfer_min_correlation"]] = "unassigned"
    return labels, top


def read_10x(source):
    with h5py.File(source, "r") as f:
        a = f["matrix"]
        counts = sparse.csr_matrix((a["data"][:], a["indices"][:], a["indptr"][:]),
                                   shape=tuple(a["shape"][:][::-1]))
        counts.check_format(full_check=True)
        barcodes = pd.Index(a["barcodes"].asstr()[:])
        genes = pd.Index(a["features/name"].asstr()[:])
        keep = a["features/feature_type"].asstr()[:] == "Gene Expression"
    return counts[:, keep], barcodes, genes[keep]


def _aligned(x, ids, genes, cells):
    if not ids.is_unique or not cells.index.is_unique:
        raise ValueError("Non-unique cell identifiers")
    cells = cells.reindex(ids)
    xy = cells[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
    if not np.isfinite(xy).all():
        raise AdmissionError("missing_coordinates", "No centroid for at least one matrix cell")
    return x, ids, genes, xy


def _s1(paths):
    counts = next(p for p in paths if p.name.endswith("_cell_feature_matrix.h5"))
    coords = next(p for p in paths if p.name.endswith("_cells.parquet.gz"))
    with gzip.open(coords, "rb") as handle:
        cells = pd.read_parquet(io.BytesIO(handle.read()), columns=["cell_id", "x_centroid", "y_centroid"])
    cells["cell_id"] = cells.cell_id.astype(str)
    return _aligned(*read_10x(counts), cells.set_index("cell_id"))


def _nucleus_counts(handle, data, config):
    """Reconstruct nuclear counts and check the nested subset against X."""
    f = pq.ParquetFile(handle)
    desired = ["cell_id", "feature_name", "qv", "overlaps_nucleus"]
    missing = set(desired).difference(f.schema.names)
    if missing:
        raise ValueError(f"Transcript columns absent: {sorted(missing)}")
    nuclear = sparse.csr_matrix(data.shape, dtype=np.int32)
    for batch in f.iter_batches(250_000, columns=desired):
        frame = batch.to_pandas()
        keep = frame.qv.ge(config["admission"]["xenium_transcript_min_qv"])
        frame = frame.loc[keep & frame.overlaps_nucleus.eq(1)]
        if frame.empty:
            continue
        indices = []
        for index, col in [(data.obs_names, frame.cell_id), (data.var_names, frame.feature_name)]:
            if isinstance(col.iloc[0], bytes):
                col = col.str.decode("utf-8")
            indices.append(index.get_indexer(col.astype(str)))
        i, j = indices
        valid = (i >= 0) & (j >= 0)
        addition = sparse.csr_matrix((np.ones(int(valid.sum()), np.int32),
                                      (i[valid], j[valid])), shape=data.shape)
        nuclear = nuclear + addition
    if not nuclear.nnz or (nuclear > data.X).nnz:
        raise ValueError("Nucleus reconstruction is not a non-empty subset of released counts")
    return nuclear


def attach_nuclei(root, config, dataset, gsm, source):
    """Use only the original cell assignments to restrict counts to the nucleus."""
    path = root / "data/processed" / dataset / (gsm + ".h5ad")
    a = ad.read_h5ad(path)
    if dataset == "S1":
        # Arrow needs random access within the inner, compressed Parquet file.
        with gzip.open(source, "rb") as stream, tempfile.TemporaryFile(dir=path.parent) as tmp:
            shutil.copyfileobj(stream, tmp, length=2**20)
            tmp.seek(0)
            x = _nucleus_counts(tmp, a, config)
    else:
        x = _nucleus_counts(source, a, config)
    a.layers["nuclear"] = x
    tmp = path.with_suffix(".partial")
    a.write_h5ad(tmp, compression="lzf")
    tmp.replace(path)
    census = dict(section_id=gsm, nuclear_umis=int(x.sum()), released_umis=int(a.X.sum()))
    dest = root / "results/DATA/tables" / f"{dataset}_{gsm}_nuclear.json"
    dest.write_text(json.dumps(census, indent=2))
    _log(root, dataset, json.dumps(census))
    return census


def _optional_nuclei(root, config, dataset, gsm, entries):
    """Attempt the nuclear sensitivity analysis without dropping usable cells."""
    completed = root / "results/DATA/tables" / f"{dataset}_{gsm}_nuclear.json"
    try:
        if dataset == "S1":
            tx = next(e for e in entries if e["name"].endswith("_transcripts.parquet.gz"))
            source = download(root, config, dataset, tx)
        else:
            archive = next(e for e in entries if e["name"].endswith("_outs.zip"))
            source = _member(root, config, dataset, archive, "transcripts.parquet")
        attach_nuclei(root, config, dataset, gsm, source)
        return True
    except (AdmissionError, StopIteration) as exc:
        if completed.exists():
            # A replay must not silently lose a previously available arm.
            raise
        _log(root, dataset, f"{gsm} nuclear arm unavailable: {exc}")
        return False


class _ZipTail(io.BytesIO):
    """Expose the end of a remote ZIP in its original byte coordinates."""
    def __init__(self, data, size):
        super().__init__(data)
        self.base = size - len(data)

    def tell(self):
        return super().tell() + self.base

    def seek(self, offset, whence=0):
        if whence == 0:
            offset -= self.base
        return super().seek(offset, whence) + self.base


def _member(root, config, dataset, archive, suffix):
    """Fetch one public ZIP member, never extract paths. Check CRC and size."""
    def span(start, end):
        key = f"bytes={start}-{end}"
        entry = dict(archive, name=f"{archive['name']}.{start}-{end}.bin",
                     version=archive["version"] + " " + key, size=end-start+1, range=key)
        return download(root, config, dataset, entry).read_bytes()
    n = archive["size"]
    tail = span(max(0, n - 131072), n - 1)
    with zipfile.ZipFile(_ZipTail(tail, n)) as z:
        candidates = [i for i in z.infolist() if i.filename.split("/")[-1] == suffix]
        if len(candidates) != 1:
            raise AdmissionError("missing_counts", f"{suffix}: {len(candidates)} matches")
        info, = candidates
    if info.flag_bits & 1 or info.file_size > 1_000_000_000:
        raise AdmissionError("unsafe_format", "Encrypted or excessive ZIP member")
    block = span(info.header_offset, min(n-1, info.header_offset + info.compress_size + 4095))
    if block[:4] != b"PK\x03\x04":
        raise ValueError("Invalid local ZIP header")
    start = 30 + sum(struct.unpack_from("<HH", block, 26))
    data = block[start:start+info.compress_size]
    if info.compress_type == zipfile.ZIP_DEFLATED:
        d = zlib.decompressobj(-15)
        data = d.decompress(data, info.file_size+1)
        if not d.eof:
            raise ValueError("Truncated or oversized ZIP data")
    elif info.compress_type != zipfile.ZIP_STORED:
        raise AdmissionError("unsafe_format", "Unexpected ZIP compression")
    if len(data) != info.file_size or zlib.crc32(data) != info.CRC:
        raise ValueError("ZIP size or CRC mismatch")
    return io.BytesIO(data)


def _s2(root, config, entries):
    archive = next(e for e in entries if e["name"].endswith("_outs.zip"))
    cells = pd.read_parquet(_member(root, config, "S2", archive, "cells.parquet"),
                            columns=["cell_id", "x_centroid", "y_centroid"])
    cells["cell_id"] = cells.cell_id.astype(str)
    x, ids, genes = read_10x(_member(root, config, "S2", archive, "cell_feature_matrix.h5"))
    data = _aligned(x, ids, genes, cells.set_index("cell_id"))
    for e in entries:
        if e["name"].endswith("_supervised.csv.gz"):
            table = pd.read_csv(download(root, config, "S2", e), dtype=str).set_index("Barcode")
            labels = table.Cluster.reindex(ids).map(_broad)
            if not labels.ne("unassigned").any():
                raise ValueError("No matching supervised annotations")
            return data, labels
    return data, None


class _TarRanges:
    """Read an outer gzip archive just through the compressed metadata table."""
    def __init__(self, root, config, archive):
        self.root, self.config, self.archive = root, config, archive
        self.buf = io.BytesIO()
        self.offset = 0

    def read(self, n):
        data = self.buf.read(n)
        if data or self.offset >= self.archive["size"]:
            return data
        e = self.archive
        size = min((2**16 if not self.offset else 2**24), e["size"] - self.offset)
        end = self.offset + size - 1
        key = f"bytes={self.offset}-{end}"
        suffix = ".prefix" if self.offset==0 else f".{self.offset}-{end}.bin"
        request = dict(e, name=e["name"] + suffix, version=e["version"] + " " + key,
                       size=size, range=key)
        part = download(self.root, self.config, "S4", request)
        self.offset = end+1
        self.buf = io.BytesIO(part.read_bytes())
        return self.buf.read(n)


def _cosmx_tables(root, config, entries):
    archive = next(e for e in entries if e["name"].lower().endswith("processed_data.tar.gz"))
    expr = next(e for e in entries if "exprMat" in e["name"])
    with tarfile.open(fileobj=_TarRanges(root, config, archive), mode="r|gz") as f:
        for item in f:
            if item.isfile() and item.name.endswith(("_metadata_file.csv.gz", "_metadata.csv.gz")):
                if item.size > 200_000_000:
                    raise ValueError("Unexpected metadata size")
                meta = pd.read_csv(io.BytesIO(f.extractfile(item).read()), compression="gzip")
                return meta, download(root, config, "S4", expr)
    raise AdmissionError("missing_coordinates", "No metadata table in CosMx archive")


def _cosmx(meta, path, config):
    """Make a sparse matrix without materialising a dense slide of RNA counts."""
    header = pd.read_csv(path, nrows=0).columns
    keys = ["fov", "cell_ID"]
    if "cell_ID" not in header and "cell_ID" in meta and "cell_id" in header:
        keys = ["cell_id"]
    fields = header.difference(keys, sort=False)
    if config["admission"]["cosmx_exclude_negative_controls"]:
        fields = fields[~fields.str.match("(?i)^(NegPrb|Negative|SystemControl|FalseCode|Blank)")]
    indices, blocks = [], []
    for chunk in pd.read_csv(path, usecols=keys+list(fields), chunksize=5000):
        x = chunk.set_index(keys)
        indices.append(x.index)
        blocks.append(sparse.csr_matrix(x.to_numpy(dtype=np.float32)))
    x = sparse.vstack(blocks, format="csr")
    index = indices[0].append(indices[1:])
    if not index.is_unique:
        raise ValueError(f"{path.name} duplicate identifiers")
    cells = meta.set_index(keys, drop=False).reindex(index)
    xy = cells[["CenterX_global_px", "CenterY_global_px"]].to_numpy(dtype=float)
    xy *= config["admission"]["cosmx_micron_per_pixel"]
    if not np.isfinite(xy).all():
        raise AdmissionError("missing_coordinates", f"{path.name} missing cell coordinates")
    ids = pd.Index(cells["cell_id"].astype(str))
    if not ids.is_unique:
        raise ValueError(f"{path.name} duplicate cell names")
    return x, ids, fields, xy


def _s4(root, config, groups):
    records = []
    for gsm, entries in groups.items():
        meta, path = _cosmx_tables(root, config, entries)
        data = _cosmx(meta, path, config)
        records.append(_materialise(root, "S4", gsm, "CosMx", data, config))
    record = _record(root, "S4", records, [],
                     "Matched metadata by FOV and cell number. Selected sorted GEO sample IDs. "
                     "No dissociated type reference in this series.")
    imaging_qc(root, record)
    return record


def imaging_qc(root, current):
    """Audit the common schema and spatial scale on every admitted section."""
    out = root / "results/DATA/tables"
    stats = []
    for dataset in ACCESSIONS:
        if dataset == current["dataset"]:
            record = current
        else:
            path = out / (dataset + ".json")
            if not path.exists():
                continue
            record = json.loads(path.read_text(encoding="utf-8"))
        if not record["status"].startswith("admitted"):
            continue
        for path in sorted((root / "data/processed" / dataset).glob("*.h5ad")):
            a = ad.read_h5ad(path, backed="r")
            try:
                xy = a.obsm["spatial"]
                dist = cKDTree(xy).query(xy, k=2)[0][:,1]
                if (a.n_obs != len(xy) or not a.obs_names.is_unique or
                        not a.var_names.is_unique or not np.isfinite(xy).all()):
                    raise ValueError(f"{path.stem}: invalid indices or coordinates")
                graph = a.obsp["spatial_connectivities"]
                stats.append(dict(dataset=dataset, section_id=path.stem, platform=a.uns["platform"],
                    cells=a.n_obs, genes=a.n_vars, eligible=int(a.obs.eligible.sum()),
                    spatial_median_nn_um=np.median(dist), coincident=int((dist==0).sum()),
                    unassigned=int(a.obs.cell_type.eq("unassigned").sum()),
                    isolated=int((graph.getnnz(axis=1)==0).sum())))
            finally:
                a.file.close()
    pd.DataFrame(stats).to_csv(out / "imaging_qc.tsv", sep="\t", index=False)


def _wang_archive(root, config):
    """Matched cell x gene and coordinate tables supplied by the authors."""
    record = download(root, config, "S3", dict(
        name="zenodo_16848917.json", version="16848917", url="https://zenodo.org/api/records/16848917"))
    meta = json.loads(record.read_text(encoding="utf-8"))
    f = next(f for f in meta["files"] if f["key"] == "h5ad.zip")
    archive = download(root, config, "S3", dict(name=f["key"], url=f["links"]["self"],
        size=f["size"], version=meta["id"], md5=f["checksum"].split(":")[-1]))
    return archive, meta["metadata"]["license"]["id"]


def _wang_member(entries):
    # Crosswalk the GEO year, vendor, panel and tumour/normal slide to H5AD.
    sample = "_".join(entries[0]["name"].split(".")[0].split("_")[1:5])
    year, vendor, panel, slide = sample.split("_")
    panel = panel.lower()
    if vendor == "Xenium" and panel == "multitissue":
        panel = "panhuman"
    platform = "MERFISH/MERSCOPE" if vendor == "MERSCOPE" else vendor
    return platform, f"{year}_{vendor.lower()}_{panel}_{slide}.h5ad"


def _wang_data(h, platform):
    # X is dense in several source files. Retain the matrix as sparse blocks.
    a = h["X"]
    if isinstance(a, h5py.Dataset):
        x = sparse.vstack([sparse.csr_matrix(a[k:k+4096]) for k in range(0, len(a), 4096)],
                          format="csr")
    else:
        x = ad.io.read_elem(a).tocsr()
    genes = pd.Index(ad.io.read_elem(h["var"]).index.astype(str))
    ids = pd.Index(ad.io.read_elem(h["obs/cell_id"]).astype(str))
    xy = np.asarray(ad.io.read_elem(h["obsm/spatial"]), dtype=float)
    if platform == "CosMx":
        # Wang's CosMx slide x,y are in mm. Xenium and MERSCOPE are in µm.
        xy *= 1000
    if not ids.is_unique or x.shape != (len(ids),len(genes)):
        raise ValueError(f"{platform} inconsistent cell or gene indices")
    measured = ~genes.str.match("(?i)^(NegPrb|Negative|NegControl|SystemControl|FalseCode|Blank|Unassigned)")
    return x[:, measured], ids, genes[measured], xy


def _s3(root, config, groups):
    archive, licence = _wang_archive(root, config)
    records = []
    dest = root / "data/processed/S3"
    dest.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        for gsm, entries in groups.items():
            platform, member = _wang_member(entries)
            info = z.getinfo(member)
            if info.file_size > 3_000_000_000 or info.flag_bits & 1:
                raise AdmissionError("unsafe_format", "Unexpected H5AD size or encryption")
            with tempfile.TemporaryFile(dir=dest) as t:
                with z.open(info) as s:
                    shutil.copyfileobj(s, t, length=2**20)
                t.seek(0)
                with h5py.File(t, "r") as h:
                    data = _wang_data(h, platform)
            record = _materialise(root, "S3", gsm, platform, data, config)
            record["member"] = member
            records.append(record)
            del data
    return _record(root, "S3", records, [],
                   "Matched GEO sample metadata with author-deposited processed H5AD by year, "
                   "assay, panel and slide. No cell-type labels in matched Flex matrix series.",
                   "; doi:10.5281/zenodo.16848917", licence)


def _materialise(root, dataset, gsm, platform, data, config, labels=None, reference=None):
    x, ids, genes, xy = data
    obs = pd.DataFrame(index=ids.astype(str))
    if reference is not None:
        name, ref = reference
        labels, obs["transfer_corr"] = transfer(x, genes, ref, config)
    if labels is None:
        labels = np.repeat("unassigned", len(ids))
    obs["cell_type"] = pd.Categorical(labels)
    levels = obs.cell_type[obs.cell_type != "unassigned"].value_counts()
    use = [t for t in ["malignant", "epithelial"] if levels.get(t, 0) > 0]
    pop = use[0] if use else levels.idxmax() if levels.sum() else "all"
    obs["eligible"] = True if pop == "all" else obs["cell_type"] == pop
    obs["section_id"] = gsm
    obs["sample_id"] = gsm
    obs["clone_id"] = pd.Categorical([None]*len(obs), categories=["unused"])
    obs["clone_conf"] = np.nan
    a = ad.AnnData(_validate(x.tocsr()), obs=obs, var=pd.DataFrame(index=genes.astype(str)))
    a.var_names_make_unique()
    a.obsm["spatial"] = xy
    a.obsp["spatial_connectivities"] = build(xy)
    a.uns.update(platform=platform, segmentation="as released", dataset=dataset)
    if reference is not None:
        a.uns["reference"] = f"reference/{name}.h5ad"
    dest = root / "data/processed" / dataset
    dest.mkdir(exist_ok=True, parents=True)
    tmp = dest / (gsm + ".partial")
    a.write_h5ad(tmp, compression="lzf")
    tmp.replace(dest / (gsm + ".h5ad"))
    counts = dict(section_id=gsm, platform=platform, cells=len(obs), genes=a.n_vars,
                  eligible=int(obs.eligible.sum()), eligible_population=pop)
    _log(root, dataset, json.dumps(counts))
    print(counts, flush=True)
    return counts


def _record(root, dataset, records, flags, reason, extra_source="", licence="none stated"):
    out = root / "results/DATA/tables"
    df = pd.DataFrame(records)
    if not len(df):
        raise AdmissionError("missing_counts", "No usable spatial sections")
    df.to_csv(out / f"{dataset}_sections.tsv", sep="\t", index=False)
    if json.loads((out / f"{dataset}_plan.json").read_text())["truncated"]:
        flags.append("first_eight_by_size_rule")
    if df.eligible_population.eq("all").any():
        flags.append("no_celltypes" if df.eligible_population.eq("all").all() else "some_sections_untyped")
    if df.eligible.lt(1000).any():
        flags.append("small_sections")
    status = "admitted_with_flags" if flags else "admitted"
    if df.eligible.max() < 1000:
        status = "rejected"
    return row(dataset, status, "too_small" if status=="rejected" else "", flags,
               source=", ".join(ACCESSIONS[dataset]) + extra_source, licence=licence,
               platform=", ".join(sorted(set(df.platform))), cells=int(df.cells.sum()),
               eligible=int(df.eligible.sum()), eligible_population=", ".join(sorted(set(df.eligible_population))),
               sections=len(df), checks=reason, version="See MANIFEST.tsv")


def admit(root, config, dataset):
    groups = plan(root, config, dataset)
    records = []
    flags = []
    if dataset == "S1":
        refs = {}
        for gsm, entries in groups.items():
            tissue = "lung" if "NSCLC" in entries[0]["name"] else "breast"
            paths = [download(root, config, dataset, e) for e in entries
                     if e["name"].endswith(("_cell_feature_matrix.h5", "_cells.parquet.gz"))]
            if tissue not in refs:
                refpath = root / "data/processed/S1/reference" / f"{tissue}.h5ad"
                refs[tissue] = _reference(_fetch_reference(root, config, tissue), refpath)
            records.append(_materialise(root, dataset, gsm, "Xenium", _s1(paths), config,
                                         reference=(tissue, refs[tissue])))
            if not _optional_nuclei(root, config, dataset, gsm, entries):
                flags.append("missing_nuclear_arm")
        return _record(root, dataset, records, ["celltype_transferred", *flags],
                       "Correlation to broad-type centroids from matched study snRNA-seq. "
                       "Tissue-level reference. No per-donor matching.",
                       "; CELLxGENE " + REFERENCE, S1_LICENCE)
    if dataset == "S2":
        for gsm, entries in groups.items():
            data, labels = _s2(root, config, entries)
            records.append(_materialise(root, dataset, gsm, "Xenium", data, config, labels=labels))
            if not _optional_nuclei(root, config, dataset, gsm, entries):
                flags.append("missing_nuclear_arm")
        return _record(root, dataset, records, ["reference_in_situ", *flags],
                       "First two replicates have supervised annotations. "
                       "Flex counts lack matched cell-type labels. Remaining section untyped.")
    if dataset == "S3":
        return _s3(root, config, groups)
    if dataset == "S4":
        return _s4(root, config, groups)
    raise ValueError(dataset)
