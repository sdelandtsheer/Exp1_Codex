"""Post-review S2 composition audit using checksummed GEO member ranges and labels."""
from __future__ import annotations

import hashlib
import io
import os
from decimal import Decimal
from pathlib import Path
import re
import struct
import zlib

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd

from integration.regions.d6 import digest, matrix, write

ROOT = Path(__file__).resolve().parents[2]
OUT = Path("integration/eligibility")
RANGES = {"GSM7780153": "49011019-60650559", "GSM7780154": "35424050-43869552"}
MARKERS = ["CD4", "CD8A", "MS4A1"]
FEATURES = ["EPCAM", "KRT8", *MARKERS]
SUMS = ["cells", "panel", *MARKERS]
MISSING = "(no annotation)"
# Explicit application of the historical _broad rules to the released S2 classes.
MAPPING = {
    "malignant": ("DCIS_1", "DCIS_2", "Invasive_Tumor", "Prolif_Invasive_Tumor"),
    "immune": ("Macrophages_1", "Macrophages_2", "CD4+_T_Cells", "CD8+_T_Cells",
               "Mast_Cells", "B_Cells", "LAMP3+_DCs", "IRF7+_DCs"),
    "epithelial": ("Myoepi_ACTA2+", "Myoepi_KRT15+"),
    "endothelial": ("Endothelial",),
    "other": ("Perivascular-Like", "Stromal"),
    "unassigned": ("T_Cell_&_Tumor_Hybrid", "Stromal_&_T_Cell_Hybrid", "Unlabeled", MISSING),
}
BROAD = {name: group for group, labels in MAPPING.items() for name in labels}


def canonical_labels(ids, labels):
    """Resolve unmatched numeric notation without altering literal barcode matches."""
    aliases = {}
    for raw in labels.index.difference(ids):
        if not isinstance(raw, str) or not re.fullmatch(r"[0-9]{1,10}(?:\.[0-9]{1,10})?[Ee]\+?[0-9]{1,2}", raw):
            continue
        number = Decimal(raw)
        name = str(int(number))
        if number == int(number) and name in ids:
            aliases[raw] = name
    result = labels.rename(index=aliases)
    if not result.index.is_unique:
        raise ValueError("Ambiguous numeric annotation")
    return result, len(aliases)


def h5_member(block):
    """Read only the fixed, unencrypted, size-bounded 10x HDF5 member in memory."""
    if len(block) < 30 or block[:4] != b"PK\x03\x04":
        raise ValueError("Missing local ZIP header")
    flags, method = struct.unpack_from("<HH", block, 6)
    crc, n, size, name_length, extra = struct.unpack_from("<IIIHH", block, 14)
    start = 30 + name_length + extra
    if (flags != 0 or method != 8 or block[30:30+name_length] != b"outs/cell_feature_matrix.h5"
            or not 0 < size <= 30_000_000 or start+n > len(block)):
        raise ValueError("Unexpected ZIP member")
    stream = zlib.decompressobj(-15)
    data = stream.decompress(block[start:start+n], size+1)
    if (not stream.eof or stream.unused_data or len(data) != size or zlib.crc32(data) != crc
            or not data.startswith(b"\x89HDF\r\n\x1a\n")):
        raise ValueError("Truncated or inconsistent matrix")
    return io.BytesIO(data)


def cells(counts, ids, genes, labels):
    if not ids.is_unique or ids.hasnans or not labels.index.is_unique or labels.index.hasnans:
        raise ValueError("Ambiguous cell identifiers")
    genes = pd.Index(genes)
    if any((genes == g).sum() != 1 for g in FEATURES):
        raise ValueError("Missing or repeated feature")
    x = counts[:, genes.get_indexer(FEATURES)].toarray().astype(np.int64)
    df = pd.DataFrame(x, index=ids, columns=FEATURES)
    df["cluster"] = labels.reindex(ids).fillna(MISSING)
    df["broad"] = df.cluster.map(BROAD)
    if df.broad.isna().any():
        raise ValueError("Unknown supervised class")
    df["membership"] = np.where(df.broad == "malignant", "historical_set", "outside_set")
    df["aggregate"] = "all"
    df["gate"] = df.EPCAM + df.KRT8
    df["panel"] = df[MARKERS].sum(axis=1)
    df["cells"] = 1
    return df


def strata(df):
    return {"all": df.gate >= 0, "zero": df.gate == 0, "one": df.gate == 1,
            "multiple": df.gate >= 2, "positive": df.gate >= 1}


def tabulate(df, section):
    masks = strata(df)
    gated = df.loc[masks["positive"], SUMS].sum()
    parts = []
    for level in ("aggregate", "membership", "broad", "cluster"):
        baseline = df.groupby(level)[SUMS].sum()
        groups = {}
        for gate, mask in masks.items():
            part = df.loc[mask].groupby(level)[SUMS].sum().reindex(baseline.index, fill_value=0)
            groups[gate] = part
            if not part.sum().equals(df.loc[mask, SUMS].sum()):
                raise ValueError("Lost cells or molecules")
            tab = part.copy()
            for col in ("cells", "panel"):
                total = int(part[col].sum())
                tab[f"fraction_of_stratum_{col}"] = part[col]/total if total else np.nan
                tab[f"fraction_of_class_{col}"] = part[col]/baseline[col].replace(0, np.nan)
                inside = gate in ("positive", "one", "multiple")
                tab[f"fraction_of_gate_{col}"] = part[col]/gated[col] if inside and gated[col] else np.nan
            tab["panel_per_cell"] = part.panel/part.cells.replace(0, np.nan)
            tab = tab.rename_axis("label").reset_index()
            tab.insert(0, "stratum", gate)
            tab.insert(0, "level", level)
            tab.insert(0, "section", section)
            parts.append(tab)
        if (not (groups["one"] + groups["multiple"]).equals(groups["positive"])
                or not (groups["zero"] + groups["positive"]).equals(groups["all"])):
            raise ValueError("Inconsistent gate partitions")
    return pd.concat(parts, ignore_index=True)


def verify(root, sid, df, labels, aliases):
    path = root / "integration/results"
    audit = pd.read_csv(root / "integration/audit/sections.tsv", sep="\t")
    previous = audit[(audit.section_id == sid) & (audit.study == "Codex")].iloc[0]
    code = hashlib.sha256("\n".join(df.index).encode()).hexdigest()
    selected = df.broad.eq("malignant")
    eligible = hashlib.sha256(selected.to_numpy(dtype="u1").tobytes()).hexdigest()
    if previous.barcode_sha256 != code or previous.eligibility_sha256 != eligible:
        raise ValueError("Barcode or historical eligibility mismatch")
    sections = pd.read_csv(path / "sections.tsv", sep="\t")
    m1 = pd.read_csv(path / "m1.tsv", sep="\t")
    key = "S2/" + sid
    records = []
    for name, mask in [("expanded", df.gate >= 0), ("base", selected), ("epithelial", df.gate > 0)]:
        expected = sections[(sections.section == key) & (sections.rule == name)].eligible.item()
        means = m1[(m1.section == key) & (m1.rule == name) & (m1.feature == "panel")
                   & (m1.test == "T2") & (m1["size"] == 100)]["mean"]
        current = df.loc[mask, "panel"].mean()
        if expected != mask.sum() or means.empty or not np.allclose(means, current, rtol=0., atol=1e-12):
            raise ValueError(f"Different {name} panel or population")
        records.append(dict(section=key, rule=name, cells=int(mask.sum()), panel_mean=current,
                            literal_unmatched_labels=aliases+int((~labels.index.isin(df.index)).sum()),
                            aliases_resolved=aliases,
                            max_m1_gap=(means-current).abs().max(), missing=int(df.cluster.eq(MISSING).sum()),
                            unmatched_labels=int((~labels.index.isin(df.index)).sum()),
                            barcode_sha256=code, historical_eligibility_sha256=eligible))
    return records


def run(root=ROOT):
    inputs = pd.read_csv(root / "spaceclones/results/DATA/tables/S2_manifest.tsv", sep="\t")
    out = root / OUT
    sources, tables, checks = [], [], []
    for sid, byte_range in RANGES.items():
        rows = inputs[inputs.name.str.startswith(sid+"_")]
        paths = []
        for suffix in ("_supervised.csv.gz", f".zip.{byte_range}.bin"):
            (row,) = rows[rows.name.str.endswith(suffix)].to_dict("records")
            p = root / "spaceclones/data/raw/S2" / row["name"]
            if not p.exists():
                p = out / "data" / row["name"]
            if p.stat().st_size != row["size"] or digest(p) != row["sha256"]:
                raise ValueError("Input differs from frozen GEO manifest")
            paths.append(p)
            sources.append(row)
        labels = pd.read_csv(paths[0], dtype=str).set_index("Barcode").Cluster
        counts, ids, genes = matrix(h5_member(paths[1].read_bytes()))
        labels, aliases = canonical_labels(ids, labels)
        df = cells(counts, ids, genes, labels)
        checks.extend(verify(root, sid, df, labels, aliases))
        tables.append(tabulate(df, "S2/" + sid))
    tab = pd.concat(tables, ignore_index=True)
    write(tab, out / "composition.tsv")
    write(pd.DataFrame(checks), out / "checks.tsv")
    write(pd.DataFrame(sources), out / "inputs.tsv")
    write(pd.DataFrame(BROAD.items(), columns=["cluster", "broad"]), out / "classes.tsv")
    print(tab[(tab.level != "cluster") & (tab.stratum == "positive")][
        ["section", "level", "label", "cells", "panel", "fraction_of_gate_cells", "fraction_of_gate_panel"]
    ].to_string(index=False))


if __name__ == "__main__":
    run()
