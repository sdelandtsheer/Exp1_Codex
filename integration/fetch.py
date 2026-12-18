"""Obtain only the two processed resources for each previously unused B specimen."""

import csv
import hashlib
import time
from pathlib import Path
from urllib.request import urlopen

I = Path(__file__).resolve().parent
RAW = I / "local" / "geo"
LIST = I / "design" / "accessions.tsv"


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    RAW.mkdir(exist_ok=True, parents=True)
    if not LIST.exists():
        files = I.parent / "spaceclones/data/raw/S1/GSE311609_filelist.txt"
        with LIST.open("w", newline="") as g:
            w = csv.writer(g, delimiter="\t", lineterminator="\n")
            w.writerow(["sample", "donor", "name", "bytes", "url"])
            for line in files.read_text().splitlines():
                if not line.startswith("File\t"):
                    continue
                _, name, _, size, _ = line.split("\t")
                gsm = name.split("_")[0]
                if "GSM9509156" <= gsm <= "GSM9509172" and name.endswith(
                    ("cells.parquet.gz", "cell_feature_matrix.h5")
                ):
                    url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9509nnn/{gsm}/suppl/{name}"
                    w.writerow([gsm, name.split("_")[3], name, size, url])
    out = []
    rows = list(csv.DictReader(LIST.open(), delimiter="\t"))
    assert len(rows) == 34 and len(set(r["donor"] for r in rows)) == 17
    for r in rows:
        path = RAW / r["name"]
        for trial in range(3):
            if path.exists() and path.stat().st_size == int(r["bytes"]):
                break
            time.sleep(0.5 + trial)
            try:
                with urlopen(r["url"], timeout=55) as resp:
                    tmp = path.with_suffix(".part")
                    tmp.write_bytes(resp.read())
                    if tmp.stat().st_size != int(r["bytes"]):
                        raise ValueError("unexpected file size")
                    tmp.replace(path)
            except Exception as e:
                print(r["sample"], trial, str(e), flush=True)
                if trial == 2 and not out:
                    raise
        out.append([r["name"], sha(path) if path.exists() else "missing"])
        print(out[-1][0], flush=True)
    manifest = I / "design" / "geo_sha256.tsv"
    content = "name\tsha256\n" + "".join(a + "\t" + b + "\n" for a, b in out)
    if manifest.exists() and "missing" not in manifest.read_text():
        assert content == manifest.read_text(), "Input hash mismatch"
    else:
        manifest.write_text(content)
    assert "missing" not in content


if __name__ == "__main__":
    main()
