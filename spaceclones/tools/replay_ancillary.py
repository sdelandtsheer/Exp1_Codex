"""Document ancillary numeric drift and run-specific fields in a replay."""
import argparse
import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def inspect(replica):
    roots = [ROOT / "results", replica / "results"]
    observed = {}
    for name in ("DATA/tables/D4_assignment.tsv", "E3/tables/qq.parquet", "E4/tables/sections.tsv"):
        files = [d / name for d in roots]
        a, b = [pd.read_parquet(f) if f.suffix == ".parquet" else pd.read_csv(f, sep="\t")
                for f in files]
        if a.shape != b.shape or not a.columns.equals(b.columns):
            raise ValueError(f"Different table structure {name}")
        fields = {}
        for col in a:
            if a[col].equals(b[col]):
                continue
            if col == "fingerprint":
                fields[col] = "run-specific cache fingerprint"
                continue
            pd.testing.assert_series_equal(a[col], b[col], rtol=0, atol=1e-10)
            delta = (a[col] - b[col]).abs()
            fields[col] = {"different": int(delta.gt(0).sum()), "max_absolute": float(delta.max())}
        observed[name] = dict(rows=len(a), changed=fields)
    designs = [json.loads((d/"design.json").read_text(encoding="utf-8")) for d in roots]
    for design in designs:
        design["config"].pop("cache_tag")
    if designs[0] != designs[1]:
        raise ValueError("Different scientific configuration")
    observed["design"] = "equal after omitting cache_tag"
    scale = json.loads((roots[1]/"E3/tables/scale.json").read_text(encoding="utf-8"))
    observed["schedule"] = {k: scale[k] for k in ("level", "estimated_level", "replay")}
    (roots[0]/"revision/rebuild/ancillary.json").write_text(
        json.dumps(observed, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    inspect(parser.parse_args().checkout)
