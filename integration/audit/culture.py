"""Verify the single public D1 geometric CSV against its historical Git blob."""
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import pandas as pd
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PIN = "bde5a854a5115114999c464e9cbd61e4f32df6cc"
FILE = "extractedData/in_vitro/combined_df.csv"
URL = f"https://raw.githubusercontent.com/grantkinsler/SpatialBarcodes/{PIN}/{FILE}"


def main():
    listing = json.loads((ROOT / "spaceclones/data/raw/D1/listing.json").read_text(encoding="utf-8"))
    blob, = [item for item in listing["tree"] if item["path"] == FILE]
    path = HERE / "local/combined_df.csv"
    path.parent.mkdir(exist_ok=True)
    if path.exists():
        payload = path.read_bytes()
    else:
        with urlopen(URL, timeout=45) as response:
            payload = response.read(blob["size"]+1)
    prefix = f"blob {len(payload)}\0".encode()
    if len(payload) != blob["size"] or hashlib.sha1(prefix+payload).hexdigest() != blob["sha"]:
        raise ValueError("D1 geometry source differs from the original repository blob")
    if not path.exists():
        path.write_bytes(payload)
    frame = pd.read_csv(path, low_memory=False)
    counts = frame.bc_cluster.value_counts()
    if not frame.cell_id.is_unique or frame.cell_id.isna().any():
        raise ValueError("Unusable culture identifiers")
    xy = np.ascontiguousarray(frame[["center_x", "center_y"]], dtype="<f8")
    selected = counts[counts >= 25].sort_index()
    archive = ROOT / "integration/archive/Exp1_Claude/spaceclones/results/E1/tables/shape_templates.parquet"
    templates = pd.read_parquet(archive, filters=[("dataset", "==", "D1")], use_threads=False)
    sizes = templates.groupby("template_id").size()
    sizes.index = sizes.index.str.split("|", regex=False).str[-1].astype(int)
    if sizes.sort_index().to_dict() != selected.to_dict():
        raise ValueError("The archived D1 template bank differs")
    record = dict(url=URL, bytes=len(payload), git_blob_sha1=blob["sha"],
                  sha256=hashlib.sha256(payload).hexdigest(),
                  cells=len(frame), clusters=len(counts), missing=int(frame.bc_cluster.isna().sum()),
                  templates=len(selected), coordinates_sha256=hashlib.sha256(xy.tobytes()).hexdigest(),
                  barcode_sha256=hashlib.sha256("\n".join(frame.cell_id.astype(str)).encode()).hexdigest(),
                  eligibility_sha256=hashlib.sha256(bytes([1])*len(frame)).hexdigest())
    pd.DataFrame([record]).to_csv(HERE / "culture.tsv", sep="\t", index=False, lineterminator="\n")
    print("Verified", len(frame), "cultured cells and", len(selected), "archived template sizes")


if __name__ == "__main__":
    main()
