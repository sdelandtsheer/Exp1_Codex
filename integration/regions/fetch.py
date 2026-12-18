"""Optional, standalone fetch of the checksummed public D6 inputs into ignored storage."""
from __future__ import annotations

import csv
import time
from urllib.parse import urlsplit
from urllib.request import urlopen

from .d6 import CACHE, ROOT, SAMPLES, digest


def validate(records):
    allowed = {"GSE193460_filelist.txt"}
    for section, (accession, _) in SAMPLES.items():
        for suffix in ("scalefactors_json.json.gz", "filtered_feature_bc_matrix.h5",
                       "spot_annotation.csv.gz", "tissue_positions_list.csv.gz"):
            allowed.add(f"{accession}_{section}_{suffix}")
    if len(records) != len(allowed) or {r["name"] for r in records} != allowed:
        raise ValueError("Unexpected D6 manifest")
    for row in records:
        url = urlsplit(row["url"])
        if (url.scheme != "https" or url.netloc != "ftp.ncbi.nlm.nih.gov"
                or not url.path.startswith("/geo/") or url.query or url.fragment
                or not 0 < int(row["size"]) <= 50_000_000):
            raise ValueError("Unexpected GEO resource")


def fetch(row, cache):
    path = cache / row["name"]
    if path.exists():
        if digest(path) != row["sha256"]:
            raise ValueError(f"Cached file differs from the frozen input {path.name}")
        return
    temp = path.with_suffix(path.suffix + ".part")
    expected = int(row["size"])
    for trial in range(3):
        time.sleep(0.5 * (2**trial))
        try:
            with urlopen(row["url"], timeout=60) as response:
                body = response.read(expected + 1)
            if len(body) != expected:
                raise ValueError("Unexpected file size")
            temp.write_bytes(body)
            if digest(temp) != row["sha256"]:
                raise ValueError("Unexpected SHA-256")
            temp.replace(path)
            return
        except (OSError, ValueError):
            if trial == 2:
                raise


def run(root=ROOT):
    manifest = root / "spaceclones/results/DATA/tables/D6_manifest.tsv"
    with manifest.open(encoding="utf-8") as file:
        records = list(csv.DictReader(file, delimiter="\t"))
    validate(records)
    cache = root / CACHE
    cache.mkdir(parents=True, exist_ok=True)
    for row in records:
        fetch(row, cache)
        print("Verified", row["name"], flush=True)
    (cache / ".verified").write_text(digest(manifest) + "\n", encoding="utf-8")


if __name__ == "__main__":
    run()
