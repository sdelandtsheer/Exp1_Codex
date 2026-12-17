"""Public, anonymous, resumable downloads and section-level data admission."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import stat
import threading
import time
import traceback
from urllib import error, parse, request


ORDER = "D1 D2 S1 S5 D4 D3 D5 S2 S3 D6 S4 D7".split()
FIELDS = "dataset status reason flags platform source version licence sections cells eligible eligible_population clones checks".split()
_LOCK = threading.Lock()
_GEO_TIME = 0.0
_MANIFEST = "name url version size sha256".split()


class AdmissionError(Exception):
    def __init__(self, reason, detail):
        self.reason = reason
        super().__init__(detail)


def row(dataset, status, reason="", flags=(), **kwargs):
    result = dict.fromkeys(FIELDS, "")
    result.update(dataset=dataset, status=status, reason=reason, licence="none stated",
                  flags=flags if isinstance(flags, str) else ",".join(sorted(set(flags))))
    result.update(kwargs)
    return result


def _throttle(url):
    global _GEO_TIME
    if parse.urlparse(url).hostname.endswith("ncbi.nlm.nih.gov"):
        with _LOCK:
            time.sleep(max(0, _GEO_TIME - time.monotonic()))
            _GEO_TIME = time.monotonic() + 0.35


def _log(root, dataset, msg):
    logs = root / "results/DATA/logs"
    logs.mkdir(parents=True, exist_ok=True)
    with (logs / f"{dataset}.log").open("a", encoding="utf-8") as f:
        f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {msg}\n")


def _verify(path, entry):
    size = path.stat().st_size
    if entry.get("size") is not None and size != entry["size"]:
        raise OSError(f"{path.name}: {size} bytes, expected {entry['size']}")
    sha = hashlib.sha256()
    md5 = hashlib.md5(usedforsecurity=False)
    git = hashlib.sha1(f"blob {size}\0".encode(), usedforsecurity=False)
    with path.open("rb") as f:
        for data in iter(lambda: f.read(2**20), b""):
            sha.update(data)
            if entry.get("md5"):
                md5.update(data)
            if entry.get("sha"):
                git.update(data)
    for key, check in zip(("sha256", "md5", "sha"), (sha, md5, git)):
        if entry.get(key) and check.hexdigest() != entry[key]:
            raise OSError(f"{path.name}: {key} mismatch")
    return sha.hexdigest()


def download(root, config, dataset, entry):
    """Fetch one public file. Match a pinned local copy before any network I/O."""
    root = Path(root)
    raw = root / "data/raw" / dataset
    raw.mkdir(parents=True, exist_ok=True)
    name, url = entry["name"], entry["url"]
    if not name or Path(name).name != name or name in (".", "..") or re.search(r'[\\/:*?"<>|\x00-\x1f]', name):
        raise AdmissionError("unsafe_format", "Unsafe remote filename")
    parsed = parse.urlparse(url)
    if parsed.scheme not in ("https", "http") or parsed.username or not parsed.hostname:
        raise AdmissionError("access", "Only unauthenticated HTTP(S) supported")
    manifest = raw / "MANIFEST.tsv"
    dest = raw / name
    if dest.exists():
        with manifest.open(encoding="utf-8", newline="") as f:
            pin = next(r for r in csv.DictReader(f, delimiter="\t") if r["name"] == name)
        if pin["url"] != url or pin["version"] != str(entry.get("version", "")):
            raise AdmissionError("version_changed", f"Refuse to replace {name}")
        _verify(dest, dict(entry, sha256=pin["sha256"]))
        return dest
    cap = min(config["max_disk_gb"] * 1e9 / 4, shutil.disk_usage(raw).free)
    if (entry.get("size") or 0) > cap:
        raise AdmissionError("size", f"{name} exceeds disk limits")
    retries = min(config["download_retries"], 3)
    for attempt in range(retries + 1):
        tmp = raw / (name + ".part")
        try:
            _throttle(url)
            _log(root, dataset, f"GET {url} attempt {attempt+1}")
            headers = {"Range": entry["range"]} if entry.get("range") else {}
            with request.urlopen(request.Request(url, headers=headers), timeout=100) as response, tmp.open("wb") as target:
                if headers and response.status != 206:
                    raise AdmissionError("access", f"{name}: HTTP ranges unavailable")
                if headers and re.fullmatch(r"bytes=\d+-\d+", headers["Range"]):
                    expected = headers["Range"].replace("=", " ") + "/"
                    if not response.headers.get("Content-Range", "").startswith(expected):
                        raise OSError("Unexpected HTTP Content-Range")
                total = response.headers.get("Content-Length")
                for block in iter(lambda: response.read(2**20), b""):
                    if target.tell() + len(block) > cap:
                        raise AdmissionError("size", f"{name} exceeds storage cap")
                    target.write(block)
                if total and int(total) != target.tell():
                    raise OSError("Truncated transfer")
            digest = _verify(tmp, entry)
            with _LOCK:
                with manifest.open("a", encoding="utf-8", newline="") as f:
                    writer = csv.writer(f, delimiter="\t")
                    if f.tell() == 0:
                        writer.writerow(_MANIFEST)
                    writer.writerow([name, url, entry.get("version", ""), tmp.stat().st_size, digest])
                tmp.replace(dest)
                dest.chmod(stat.S_IREAD)
            _log(root, dataset, f"OK {name} sha256={digest}")
            return dest
        except error.HTTPError as e:
            if e.code in (401, 403, 451):
                raise AdmissionError("access", f"{name}: HTTP {e.code}") from e
            problem = f"{name}: HTTP {e.code}"
        except OSError as e:
            problem = f"{name}: {e}"
        _log(root, dataset, problem)
        if attempt < retries:
            time.sleep([300, 1200, 3600][attempt])
    raise AdmissionError("unreachable", problem)


def geo_files(root, config, dataset, accession):
    if not re.fullmatch(r"GSE\d+", accession):
        raise ValueError(accession)
    base = "https://ftp.ncbi.nlm.nih.gov/geo/"
    series = f"{base}series/{accession[:-3]}nnn/{accession}/suppl/"
    listing = download(root, config, dataset, dict(
        name=f"{accession}_filelist.txt", url=series + "filelist.txt", version=accession))
    rows = []
    with listing.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader)
        for kind, name, version, size, fmt in reader:
            sample = re.match(r"GSM\d+", name)
            source = series
            if sample:
                gsm = sample.group()
                source = f"{base}samples/{gsm[:-3]}nnn/{gsm}/suppl/"
            rows.append(dict(name=name, url=source + parse.quote(name), version=version,
                             size=int(size), kind=kind, format=fmt))
    return rows


def checkpoint(root, record):
    path = root / "results/DATA/tables" / f"{record['dataset']}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_suffix(".tmp")
    part.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    part.replace(path)
    return record


def petracer(root, config):
    from concurrent.futures import ThreadPoolExecutor

    record = download(root, config, "D2", dict(name="figshare_28473866.json",
        url="https://api.figshare.com/v2/articles/28473866", version="28473866"))
    meta = json.loads(record.read_text(encoding="utf-8"))
    # M3 is duplicated in v1. Keep the latest file ID for each named mouse.
    entries = {e["name"]: e for e in sorted(meta["files"], key=lambda e: e["id"])
               if re.fullmatch(r"M[123]_tumor_tracing\.h5td", e["name"])}
    if not entries:
        raise AdmissionError("missing_counts", "No tumour HDF5 objects in the PEtracer record")
    def fetch(e):
        return download(root, config, "D2", dict(name=e["name"], url=e["download_url"],
            version=f"{meta['version']} file {e['id']}", size=e["size"], md5=e["computed_md5"]))
    with ThreadPoolExecutor(3) as pool:
        paths = list(pool.map(fetch, entries.values()))
    geo_files(root, config, "D2", "GSE290975")
    return paths, meta


def kp_archive(root, config):
    record = download(root, config, "D4", dict(name="zenodo_19771804.json",
        url="https://zenodo.org/api/records/19771804", version="19771804"))
    meta = json.loads(record.read_text(encoding="utf-8"))
    entry = next(f for f in meta["files"] if f["key"] == "KPSpatial_Data.tar.gz")
    archive = download(root, config, "D4", dict(name=entry["key"],
        url=entry["links"]["self"], version=meta["id"], size=entry["size"],
        md5=entry["checksum"].split(":")[-1]))
    return archive, meta


def geo_package(root, config, dataset):
    from concurrent.futures import ThreadPoolExecutor
    accessions = {"D3": ["GSE327939", "GSE326431", "GSE327687"],
                  "D5": ["GSE309560", "GSE309537"],  # exclude human exome reads
                  "D6": ["GSE193460"], "D7": ["GSE296896", "GSE296897"]}[dataset]
    if dataset == "D7":
        path = download(root, config, dataset, dict(name="availability.txt",
            url="https://www.nature.com/articles/s41592-026-03151-5",
            version="10.1038/s41592-026-03151-5"))
        statement = path.read_text(encoding="utf-8").split("Data availability")[-1][:2600]
        if not all(acc in statement for acc in accessions):
            raise AdmissionError("unreachable", "D7 accessions absent from publisher page")
    catalogues = [geo_files(root, config, dataset, acc) for acc in accessions]
    constraints = {
        "D3": (".txt.gz",),
        "D5": (".h5ad", ".txt.gz", ".tsv.gz", ".csv.gz"),
        "D6": ("_filtered_feature_bc_matrix.h5", "_spot_annotation.csv.gz",
               "_scalefactors_json.json.gz", "_tissue_positions_list.csv.gz"),
        "D7": (".tsv.gz", ".mtx.gz"),
    }
    selected = [e for e in catalogues[0] if e["name"].endswith(constraints[dataset])]
    if dataset == "D7":
        # The paired second accession contains only DARLIN barcode counts;
        # calling new clones from these would violate 6.4(9).
        assert any("_allele" in e["name"] for e in catalogues[1])
    if sum(f["size"] for f in selected) > min(config["max_disk_gb"] * 1e9 / 4, shutil.disk_usage(root).free):
        raise AdmissionError("size", "Filtered spatial tables exceed available space")
    with ThreadPoolExecutor(3) as pool:
        return list(pool.map(lambda f: download(root, config, dataset, f), selected))


def s5_page(root, config):
    page = download(root, config, "S5", dict(name="index.txt", 
        url="http://pklab.org/peterk/cellAdmix/", version="cellAdmix"))
    html = page.read_text(encoding="utf-8")
    if "_Incapsula_Resource" in html or "captcha" in html.lower():
        raise AdmissionError("access", "Web challenge on processed data listing; no script executed")
    return html


def check_pycea(root, config):
    """Test the documented supplemental loader against its pinned public release."""
    import pycea
    path = download(root, config, "D2", dict(name="koblan25_tumor.h5td",
        url="https://zenodo.org/api/records/23195576/files/koblan25_tumor.h5td/content",
        version="23195576", size=230736174, md5="6c0c2515413aa7d890e97aaa2d3c301a"))
    data = pycea.datasets.koblan25(experiment="tumor", cache_dir=path.parent)
    _log(root, "D2", f"pycea.koblan25 covers M3 tumour 1 only: {data.shape}. Figshare covers all mice.")


SOURCES = {
    "D1":"https://github.com/grantkinsler/SpatialBarcodes",
    "D2":"10.6084/m9.figshare.28473866; GSE290975", "D3":"GSE327939",
    "D4":"10.5281/zenodo.19771804", "D5":"GSE309560; GSE309537",
    "D6":"GSE193460", "D7":"GSE296896; GSE296897",
    "S1":"GSE311609", "S2":"GSE243280", "S3":"GSE308145–GSE308148",
    "S4":"GSE277080", "S5":"http://pklab.org/peterk/cellAdmix/",
}


def admit(root, config, dataset):
    from . import io
    if dataset == "D1":
        from . import d1
        return d1.admit(root, config)
    if dataset in {"S1","S2","S3","S4"}:
        from . import xenium
        return xenium.admit(root, config, dataset)
    if dataset == "S5":
        s5_page(root, config)
        raise AdmissionError("loader_failed", "The cellAdmix index changed; requires a new format check")
    if dataset == "D2":
        paths, meta = petracer(root, config)
        try:
            check_pycea(root, config)
        except Exception as exc:
            _log(root, dataset, f"Optional Pycea check failed ({type(exc).__name__}). Using Figshare.")
        entry = next(f for f in meta["files"] if f["name"] == "10x_4T1_primary.h5ad")
        try:
            reference = download(root, config, dataset, dict(name=entry["name"],
                url=entry["download_url"], size=entry["size"],
                md5=entry["computed_md5"], version=meta["version"]))
        except AdmissionError:
            reference = None
        return io.load_petracer(root, paths, meta, reference)
    if dataset == "D4":
        return io.load_kp(root, *kp_archive(root, config))
    loader = {"D3":io.load_space_seq, "D5":io.load_summit,
              "D6":io.load_perturb, "D7":io.load_darlin}[dataset]
    return loader(root, geo_package(root, config, dataset))


def run(root, config):
    root = Path(root)
    records = []
    output = root / "results/admission.tsv"
    tables = root / "results/DATA/tables"
    tables.mkdir(parents=True, exist_ok=True)
    for dataset in ORDER:
        done = tables / f"{dataset}.json"
        if done.exists():
            record = json.loads(done.read_text(encoding="utf-8"))
        else:
            for attempt in range(1, 4):
                try:
                    record = admit(root, config, dataset)
                    break
                except AdmissionError as e:
                    record = row(dataset,"rejected",e.reason,source=SOURCES[dataset],checks=str(e))
                    break
                except Exception as exc:
                    _log(root, dataset, f"Loader attempt {attempt}\n{traceback.format_exc()}")
                    if attempt == 3:
                        record = row(dataset,"rejected","loader_failed",source=SOURCES[dataset],
                                     checks=f"{type(exc).__name__}: {exc}")
            checkpoint(root, record)
        if record["dataset"] != dataset:
            raise ValueError(f"{dataset} checkpoint does not identify this dataset")
        records.append(record)
        with output.with_suffix(".tmp").open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
            writer.writeheader()
            writer.writerows(records)
        output.with_suffix(".tmp").replace(output)
        manifest = root / "data/raw" / dataset / "MANIFEST.tsv"
        if manifest.exists():
            shutil.copyfile(manifest, tables / f"{dataset}_manifest.tsv")
    return records




