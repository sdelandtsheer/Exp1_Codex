"""Optional, public GEO metadata only. Never used to request protected records."""
from pathlib import Path
import gzip
import hashlib
import csv
import time
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parent
SERIES = ["GSE243168", "GSE311609", "GSE309560", "GSE296896", "GSE277080",
          "GSE308145", "GSE308146", "GSE308147", "GSE308148"]


def main():
    folder = ROOT / "local"
    folder.mkdir(exist_ok=True)
    rows = []
    for series in SERIES:
        name = f"{series}_family.soft.gz"
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{series[:-3]}nnn/{series}/soft/{name}"
        path = folder / name
        if not path.exists():
            time.sleep(1)
            try:
                with urlopen(url, timeout=30) as resp:
                    content = resp.read(32_000_001)
                if len(content) > 32_000_000 or content[:2] != b"\x1f\x8b":
                    raise ValueError("unavailable format or excessive size")
                path.write_bytes(content)
            except (OSError, ValueError) as err:
                print(series, str(err), flush=True)
                continue
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        print(series, digest, flush=True)
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as stream:
            for line in stream:
                field, _, value = line.strip().partition(" = ")
                if field == "^SAMPLE":
                    record = dict(series=series, accession=value, source=url, sha256=digest)
                    rows.append(record)
                if field in ("!Sample_title", "!Sample_characteristics_ch1", "!Sample_organism_ch1"):
                    key = field.removeprefix("!Sample_").removesuffix("_ch1")
                    record[key] = (record.get(key, "") + " | " + value).lstrip(" |")
    if not rows:
        raise SystemExit("No public metadata available")
    with (ROOT / "geo.tsv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=["series", "accession", "title", "organism",
                                                "characteristics", "source", "sha256"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
