"""Verify the processed SpaceBar deposit, without loading notebook objects."""
import csv
import json
import re
from urllib.parse import quote

from .admission import download, row

COMMIT = "bde5a854a5115114999c464e9cbd61e4f32df6cc"
REPO = "grantkinsler/SpatialBarcodes"
ARTICLE = "https://www.nature.com/articles/s41592-025-02968-w"


def admit(root, config):
    """Audit the fixed release. The tumour data and cell cultures are distinct."""
    meta = download(root, config, "D1", dict(
        name="listing.json", version=COMMIT,
        url=f"https://api.github.com/repos/{REPO}/git/trees/{COMMIT}?recursive=1"))
    listing = json.loads(meta.read_text(encoding="utf-8"))
    if listing["sha"] != COMMIT or listing.get("truncated", True):
        raise ValueError("Incomplete or unexpected SpaceBar tree")
    tables, cutoff, total = [], None, 0
    for item in listing["tree"]:
        path = item["path"]
        if item["type"] != "blob":
            continue
        is_text = path == "extractionScripts/3_calculate_clone_scores.ipynb"
        if not (is_text or path.startswith("extractedData/in_vivo/")):
            continue
        if not (is_text or path.endswith(".csv")):
            raise ValueError(f"Unreviewed SpaceBar input: {path}")
        source = download(root, config, "D1", dict(
            name="analysis_text.txt" if is_text else path.split("/")[-1],
            url=f"https://raw.githubusercontent.com/{REPO}/{COMMIT}/{quote(path)}",
            version=COMMIT, size=item["size"], sha=item["sha"]))
        if is_text:
            # Inspect plain text for one literal assignment. Never load a notebook.
            m = re.search(r'"n_cells_per_cluster_cutoff\s*=\s*(\d+)', source.read_text(encoding="utf-8"))
            cutoff = int(m[1]) if m else None
            continue
        with source.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle)
            columns = next(reader)
            rows = sum(1 for _ in reader)
        tables.append((path, rows, ", ".join(columns)))
        total += item["size"]
    out = root / "results/DATA/tables"
    out.mkdir(exist_ok=True, parents=True)
    with (out / "D1_inventory.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["path", "rows", "columns"])
        writer.writerows(tables)
    return row("D1", "rejected", "missing_counts", platform="seqFISH",
               source=f"https://github.com/{REPO}; {ARTICLE}", version=COMMIT,
               checks=(f"{len(tables)} tumour CSVs ({total} bytes), clone/space scores, "
                       "region summary and single-clone annotation. No tumour cell-by-gene "
                       "matrix. In vitro data are a different experiment. Paper supplements "
                       "list scores and panel information. Clone cutoff in source text "
                       f"= {cutoff} cells."))
