"""Reconcile E5 with PEtracer's public numerical sources without changing its gate."""
from __future__ import annotations

import argparse
import hashlib
import io
import itertools
import json
import re
import time
import zipfile
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET

import h5py
import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parents[2]
COMMIT = "3a8076a2ac4d6a99f305c4ae1caa984b77188549"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12766569.1/"
SOURCES = {
    "S26": PMC + "NIHMS2114502-supplement-Supplementary_tables.xlsx",
    "release": f"https://raw.githubusercontent.com/jweissmanlab/PEtracer-2025/{COMMIT}/tumor_tracing/results/heritability.csv",
}
PINS = {
    "S26": "b5ec1d956450e22207031a0c2f6905c7c9a5a9698cab2c82276a3558a72897fb",
    "release": "2c8f82d7340b7fded67469376439acb80cfea2a2f21da4f977c6312b3e35018a",
}
TARGETS = ("Cldn4", "Fgf1", "Fgfbp1")
TOL = 1e-6


def _xml(payload):
    """Only UTF-8 XML literal data. No document types, entity definitions or links."""
    plain = payload.decode("utf-8-sig")
    if "<!DOCTYPE" in plain or "<!ENTITY" in plain or "\x00" in plain:
        raise ValueError("Non-literal XML content")
    return ET.fromstring(plain)


def _worksheet(payload):
    """Obtain only the plain XML strings and worksheet of interest in memory."""
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        def part(name):
            if archive.namelist().count(name) != 1 or archive.getinfo(name).file_size > 32*2**20:
                raise ValueError(f"Unverified or oversize XML part {name}")
            return _xml(archive.read(name))

        catalog = part("xl/workbook.xml")
        sheets = {s.attrib["name"]: s for s in catalog.findall(".//{*}sheet")}
        key = [k for k in sheets if re.search(r"(?<!\d)26(?!\d)", k)]
        if len(key) != 1:
            raise ValueError(f"Cannot identify a unique table S26 among {list(sheets)}")
        identifier = next(v for k, v in sheets[key[0]].attrib.items() if k.endswith("}id"))
        index = part("xl/_rels/workbook.xml.rels")
        target = next(x.attrib["Target"] for x in index if x.attrib["Id"] == identifier)
        if not re.fullmatch(r"worksheets/sheet[0-9]+\.xml", target):
            raise ValueError("Expected an internal worksheet path")
        strings = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = ["".join(el.text or "" for el in item.findall(".//{*}t"))
                       for item in part("xl/sharedStrings.xml").findall("{*}si")]
        rows = []
        for r in part("xl/"+target).findall(".//{*}sheetData/{*}row"):
            record = {}
            for cell in r.findall("{*}c"):
                if cell.find("{*}f") is not None:
                    raise ValueError("Formula fields are not admissible")
                col = re.fullmatch(r"([A-Z]+)\d+", cell.attrib["r"])[1]
                value = cell.findtext("{*}v", "")
                if cell.get("t") == "s":
                    value = strings[int(value)]
                elif cell.get("t") == "inlineStr":
                    value = "".join(el.text or "" for el in cell.findall(".//{*}t"))
                if value:
                    record[col] = value
            if record:
                rows.append(record)
        return rows, key[0]


def acquire(root):
    """Cache only the required literal text and its transport digest."""
    cache = root/"data/revision/fidelity"
    cache.mkdir(parents=True, exist_ok=True)
    entries = []
    for label, url in SOURCES.items():
        target = cache/(label + (".json" if label == "S26" else ".csv"))
        record = cache/(label + ".meta.json")
        if record.exists():
            item = json.loads(record.read_text(encoding="utf8"))
            if (item["url"] != url or item["sha256"] != PINS[label] or
                    hashlib.sha256(target.read_bytes()).hexdigest() != item["stored_sha256"]):
                raise ValueError("Source URL or local digest changed")
            entries.append(item)
            continue
        errors = []
        for attempt in range(1, 4):
            try:
                with urlopen(url, timeout=60) as response:
                    payload = response.read(12*2**20+1)
                if len(payload) > 12*2**20:
                    raise ValueError("Oversize article table")
                if hashlib.sha256(payload).hexdigest() != PINS[label]:
                    raise ValueError(f"{label} public source changed")
                if label == "S26":
                    records, part = _worksheet(payload)
                    stored = json.dumps(records, ensure_ascii=False).encode("utf8")
                else:
                    part, stored = "CSV", payload
                    if "autocorr" not in stored.decode("utf8").splitlines()[0]:
                        raise ValueError("Expected the published autocorrelation table")
                item = dict(label=label, url=url, status="available", part=part, attempts=attempt,
                            bytes=len(payload), sha256=hashlib.sha256(payload).hexdigest(),
                            stored_sha256=hashlib.sha256(stored).hexdigest(), errors=" | ".join(errors))
                target.write_bytes(stored)
                record.write_text(json.dumps(item, indent=2), encoding="utf8")
                break
            except (OSError, ValueError, zipfile.BadZipFile, ET.ParseError) as e:
                errors.append(str(e))
                item = dict(label=label, url=url, attempts=attempt, status="unavailable", errors=" | ".join(errors))
                if attempt < 3 and isinstance(e, OSError):
                    time.sleep(attempt)
                else:
                    break
        entries.append(item)
    out = root/"results/revision/fidelity"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(entries).to_csv(out/"sources.tsv", sep="\t", index=False)
    return entries


def edge_moran(x, pairs):
    """Direct sum over undirected edges, after standardizing non-isolated cells."""
    i, j = np.asarray(pairs).T
    degree = np.bincount(i, minlength=len(x)) + np.bincount(j, minlength=len(x))
    use = degree > 0
    if not len(i):
        raise ValueError("No edges")
    values = np.asarray(x, dtype=float)
    centered = values - values[use].mean(axis=0)
    sd = centered[use].std(axis=0)
    if not (sd > 0).all():
        raise ValueError("Constant target after removing isolates")
    z = centered/sd
    total = np.zeros(x.shape[1])
    for start in range(0, len(i), 100_000):
        sl = slice(start, start + 100_000)
        total += np.einsum("ij,ij->j", z[i[sl]], z[j[sl]])
    return total / len(i), int(use.sum())


def exact_null():
    """Exhaustive no-association check on a path with six vertices."""
    x = np.asarray(list(itertools.permutations(range(6))), dtype=float).T
    pairs = np.column_stack((np.arange(5), np.arange(1, 6)))
    scores, n = edge_moran(x, pairs)
    z = x-x.mean(axis=0)
    w = np.zeros((n, n))
    w[tuple(pairs.T)] = 1
    w = w+w.T
    dense = n*(z*(w @ z)).sum(axis=0)/(w.sum()*(z*z).sum(axis=0))
    # Integer products after multiplying centred values by two give exact ties.
    cross = (4*z*(w @ z)).sum(axis=0).astype(int)
    p = (cross[:, None] >= cross[None, :]).mean(axis=0)
    row = dict(vertices=n, permutations=len(scores), mean=scores.mean(), expectation=-1/(n-1),
               max_absolute_error=np.max(np.abs(dense-scores)), alpha=.05, rejection=(p <= .05).mean(),
               seed="deterministic enumeration")
    row["passed"] = bool(abs(row["mean"]-row["expectation"]) < 1e-12 and
                         row["max_absolute_error"] < 1e-12 and row["rejection"] <= row["alpha"])
    return row


def tree_pairs(tree, names, threshold=20.):
    """Enumerate pairs at their branching point, independent of the E5 cut labels."""
    graph, nodes = tree["edges"], tree["nodes"]
    roots = set(graph).difference(c for children in graph.values() for c in children)
    if len(roots) != 1:
        raise ValueError("Not a rooted tree")
    order, stack, seen = [], list(roots), set()
    while stack:
        node = stack.pop()
        if node in seen:
            raise ValueError("Non-tree edge")
        seen.add(node)
        order.append(node)
        stack.extend(graph[node])
    if set(order) != set(graph):
        raise ValueError("Disconnected source tree")
    leaves = [node for node in order if not graph[node]]
    times = np.asarray([nodes[l]["time"] for l in leaves], float)
    if not np.isfinite(times).all() or np.ptp(times) > 1e-4:
        raise ValueError("Collection times are not contemporaneous")
    ids = pd.Index(names).get_indexer(leaves)
    xmap = dict(zip(leaves, range(len(leaves))))
    descendants, blocks = {}, []
    boundary = 0
    for node in reversed(order):
        if not graph[node]:
            k = xmap[node]
            descendants[node] = [k] if ids[k] >= 0 else []
            continue
        children = [descendants.pop(child) for child in graph[node]]
        descendants[node] = list(itertools.chain.from_iterable(children))
        depth = float(nodes[node]["time"])
        if 2*(times.min()-depth) > threshold+1e-8:
            continue
        prior = []
        for child in children:
            if child and prior:
                # Each unordered pair has a unique lowest common ancestor.
                a = np.repeat(child, len(prior))
                b = np.tile(prior, len(child))
                distance = times[a] + times[b] - 2*depth
                boundary += int((abs(distance-threshold) <= 1e-8).sum())
                within = distance <= threshold
                if within.any():
                    blocks.append(np.column_stack((ids[a[within]], ids[b[within]])))
            prior.extend(child)
    if not blocks:
        raise ValueError("No lineage edges")
    return np.vstack(blocks), dict(tree_leaves=len(ids), included_leaves=int((ids>=0).sum()),
                                  tip_time_range=np.ptp(times), near_cut_pairs=boundary)


def independent(root):
    """Read only the fields needed for the predeclared graph verification."""
    with h5py.File(root/"data/raw/D2/M3_tumor_tracing.h5td", "r") as f:
        sample = np.asarray(ad.io.read_elem(f["obs/sample"]), dtype=str)
        subtype = np.asarray(ad.io.read_elem(f["obs/cell_subtype"]), dtype=str)
        take = (subtype == "Malignant") & (sample != "M3-3")
        names = pd.Index(ad.io.read_elem(f["obs/_index"]))[take]
        panel = pd.Index(ad.io.read_elem(f["var/_index"]))
        columns = panel.get_indexer(TARGETS)
        if (columns < 0).any() or not names.is_unique or set(sample[take]) != {"M3-1", "M3-2", "M3-4"}:
            raise ValueError("Unexpected M3 identifiers")
        x = ad.io.read_elem(f["layers/counts"])[take][:, columns].toarray()
        xy = np.asarray(f["obsm/spatial"], float)[take]
        tree = json.loads(f["obst"][()])["1_collapsed"]
    lineage, checks = tree_pairs(tree, names)
    h, n_lineage = edge_moran(x, lineage)
    sample = sample[take]
    blocks = []
    for sid in sorted(set(sample)):
        i = np.flatnonzero(sample == sid)
        edges = cKDTree(xy[i]).query_pairs(100, output_type="ndarray")
        blocks.append(i[edges])
    spatial = np.vstack(blocks)
    s, n_spatial = edge_moran(x, spatial)
    return pd.DataFrame(dict(gene=TARGETS, check_lineage=h, check_spatial=s,
                             lineage_cells=n_lineage, spatial_cells=n_spatial,
                             lineage_edges=len(lineage), spatial_edges=len(spatial),
                             common_ancestor_days=10, path_days=20, radius_um=100,
                             **checks))


def _precision(values):
    """Smallest decimal grid explaining all source entries, ignoring binary roundoff."""
    for places in range(13):
        if np.allclose(values, np.round(values, places), rtol=0, atol=1e-12):
            return places
    raise ValueError("No common displayed precision in supplementary table")


def _compare(tab, reference, observed, digits=None):
    both = tab[[reference, observed]].dropna()
    delta = both[observed] - both[reference]
    if digits is None:
        agree = delta.abs().le(TOL)
    else:
        agree = both[observed].round(digits).eq(both[reference].round(digits))
    return dict(reference=reference, observed=observed, precision=f"absolute {TOL:g}" if digits is None
                else f"{digits} decimals", reference_genes=int(tab[reference].notna().sum()),
                matched=len(both), concordant=int(agree.sum()), mean_signed=delta.mean(),
                max_absolute=delta.abs().max(), mean_absolute=delta.abs().mean(),
                pearson=both[observed].corr(both[reference]) if len(both)>1 else np.nan)


def _rank(tab, label, lineage, spatial):
    sub = tab.set_index("gene").reindex(TARGETS)
    def direction(column, op):
        v = sub[column].to_numpy(dtype=float)
        return bool(op(v[0], v[1:]).all()) if np.isfinite(v).all() else None
    h, s = direction(lineage, np.greater), direction(spatial, np.less)
    return dict(source=label, lineage_pass=h, spatial_pass=s,
                both_pass=h and s if h is not None and s is not None else None)


def compare(root, check, entries):
    cache = root/"data/revision/fidelity"
    out = root/"results/revision/fidelity"
    primary = root/"results/E5/tables"
    source = pd.read_csv(primary/"source_sensitivity.tsv", sep="\t")
    calls = pd.read_parquet(primary/"calls.parquet")
    calls = calls[(calls.study == "D2") & calls.primary].set_index("gene")
    tab = calls[["reproduced_statistic", "spatial_statistic"]].rename(columns={
        "reproduced_statistic":"e5_lineage", "spatial_statistic":"e5_spatial"})
    tab = tab.join(source.set_index("gene")[["source_spatial_i", "spatial_cells", "cross_section_edges"]],
                   validate="1:1").join(check.set_index("gene")[["check_lineage","check_spatial"]], validate="1:1")
    done = {e["label"] for e in entries if e["status"] == "available"}
    if "release" in done:
        original = pd.read_csv(cache/"release.csv")
        series = original[(original.clone == "M3-T1") & (original.feature_type == "expression")]
        tab = tab.join(series.set_index("feature").autocorr.rename("release_lineage"),
                       how="outer", validate="1:1")
    else:
        tab["release_lineage"] = np.nan
    digits = None
    if "S26" in done:
        rows = json.loads((cache/"S26.json").read_text(encoding="utf8"))
        raw = pd.DataFrame(rows[1:]).rename(columns=rows[0])
        raw["autocorr"] = pd.to_numeric(raw.autocorr)
        digits = _precision(raw.autocorr.dropna())
        subset = raw[(raw.clone == "M3-T1") & (raw.feature_type == "expression")]
        matrix = subset.pivot(index="feature", columns="autocorr_type", values="autocorr")
        matrix = matrix.rename(columns={"heritability":"s26_lineage", "spatial_variation":"s26_spatial"})
        tab = tab.join(matrix[["s26_lineage","s26_spatial"]], how="outer", validate="1:1")
    else:
        tab["s26_lineage"] = tab["s26_spatial"] = np.nan
    tab = tab.rename_axis("gene").reset_index()
    tab["s26_lineage_minus_spatial"] = tab.s26_lineage-tab.s26_spatial
    pairs = [("release_lineage", "e5_lineage", None), ("s26_lineage", "e5_lineage", digits),
             ("s26_spatial", "e5_spatial", digits), ("s26_spatial", "source_spatial_i", digits),
             ("check_lineage", "e5_lineage", None), ("check_spatial", "e5_spatial", None)]
    for ref, observed, _ in pairs:
        tab[f"{observed}_minus_{ref}"] = tab[observed] - tab[ref]
    summary = pd.DataFrame([_compare(tab, *pair) for pair in pairs])
    ranks = pd.DataFrame([_rank(tab, *choice) for choice in [
        ("Table S26", "s26_lineage", "s26_spatial"),
        ("Primary E5", "e5_lineage", "e5_spatial"),
        ("E5 lineage and source population", "e5_lineage", "source_spatial_i"),
        ("Independent graph check", "check_lineage", "check_spatial")]])
    # Keep identifiable article values only for the three prespecified targets.
    # The per-gene supplement records discrepancies, not a copy of the input tables.
    targets = tab.set_index("gene").reindex(TARGETS).reset_index()
    for name, data in [("agreements", summary), ("rankings", ranks), ("targets", targets),
                       ("differences", tab[["gene", *[f"{a}_minus_{b}" for b,a,_ in pairs]]])]:
        data.to_csv(out/(name+".tsv"), sep="\t", index=False, na_rep="NA")
    return summary, ranks, targets


def calculate(root):
    out = root/"results/revision/fidelity"
    out.mkdir(parents=True, exist_ok=True)
    started = time.process_time()
    null = exact_null()
    pd.DataFrame([null]).to_csv(out/"null.tsv", sep="\t", index=False)
    if not null["passed"]:
        raise ArithmeticError("Known-null verification failed")
    admission = pd.read_csv(root/"results/admission.tsv", sep="\t")
    if not ((admission.dataset == "D2") & admission.status.str.startswith("admitted")).any():
        raise ValueError("D2 has no admission")
    entries = acquire(root)
    check = independent(root)
    check.to_csv(out/"graph_check.tsv", sep="\t", index=False)
    summary, ranks, targets = compare(root, check, entries)
    info = dict(precision_threshold=TOL, seed="deterministic", alpha=null["alpha"],
                design_sha256=hashlib.sha256((root/"reports/revision/fidelity_design.md").read_bytes()).hexdigest(),
                status="done" if all(r["status"]=="available" for r in entries) else "partial",
                cpu_seconds=time.process_time()-started, gates_changed=False)
    (out/"run.json").write_text(json.dumps(info, indent=2), encoding="utf8")
    return summary, ranks, targets


def _figure(out, targets, summary):
    """Target ranks and absolute discrepancies. Report the entire gene panel."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter, MaxNLocator

    diffs = pd.read_csv(out/"differences.tsv", sep="\t")
    digits = int(summary.loc[summary.reference == "s26_spatial","precision"].iloc[0].split()[0])
    half_step = .5 * 10**(-digits)
    dark, blue, orange = "#203341", "#216995", "#b45124"
    fig = Figure(figsize=(10.2, 3.75), layout="constrained")
    a, b = fig.subplots(1, 2, gridspec_kw={"width_ratios":[.94,1.15]})
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#a2adb4")
        ax.tick_params(length=3, colors=dark, labelsize=9)
        ax.set_axisbelow(True)
        ax.grid(axis="x", linewidth=.45, color="#e2e8eb")
    y = np.arange(len(targets))[::-1]
    a.hlines(y, targets.s26_spatial, targets.s26_lineage, color="#b4c1c8", lw=1.6)
    for col, label, colour, marker, offset in [
            ("s26_spatial", "Spatial", blue, "o", -.12),
            ("s26_lineage", "Lineage", orange, "D", .12)]:
        a.scatter(targets[col], y, color=colour, marker=marker, s=48, label=label, zorder=3)
        for value, pos in zip(targets[col], y):
            a.text(value, pos+offset, f"{value:.{digits}f}", color=colour,
                   va="bottom" if offset > 0 else "top", ha="center", fontsize=9)
    a.set_yticks(y, targets.gene)
    a.set_ylim(-.45, len(y)-.15)
    a.set_xlim(0, targets[["s26_spatial","s26_lineage"]].max().max()*1.14)
    a.xaxis.set_major_locator(MaxNLocator(5))
    a.set_xlabel("Moran’s I in Table S26", color=dark)
    a.legend(frameon=False, loc="upper center", ncols=2, fontsize=9)
    a.set_title("A   Published target coefficients", loc="left", color=dark, size=11, weight="bold")
    curves = []
    max_difference = diffs[["source_spatial_i_minus_s26_spatial","e5_spatial_minus_s26_spatial"]].abs().max().max()
    for col, label, colour in [
            ("source_spatial_i_minus_s26_spatial","Source population", blue),
            ("e5_spatial_minus_s26_spatial","Malignant cells", orange)]:
        delta = np.sort(diffs[col].dropna().abs().to_numpy())
        frac = (np.arange(len(delta))+1) / len(delta)
        curves.append(pd.DataFrame(dict(population=label, absolute_difference=delta,
                                        fraction=frac, rounding_half_step=half_step)))
        b.step(np.r_[0, delta, max_difference], np.r_[0, frac, 1.], where="post",
               label=label, color=colour, lw=2)
    b.axvline(half_step, lw=1.1, color=dark, ls="--", label="Half a rounding step")
    b.set(xlim=(0,None), ylim=(0,1.05))
    b.yaxis.set_major_formatter(PercentFormatter(1))
    b.set_xlabel("Absolute difference from published spatial I", color=dark)
    b.set_ylabel("Cumulative fraction of genes", color=dark)
    b.legend(loc="lower right", frameon=False, fontsize=9)
    b.set_title("B   Spatial agreement across genes", loc="left", color=dark, size=11, weight="bold")
    pd.concat(curves, ignore_index=True).to_csv(out/"agreement_curve.tsv", sep="\t", index=False)
    fig.savefig(out/"agreement.png", dpi=210)
    fig.savefig(out/"agreement.pdf", metadata={"CreationDate":None, "ModDate":None})
    fig.clear()


def report(root):
    """Render a stand-alone supplement from the saved numerical checks."""
    out = root/"results/revision/fidelity"
    base = "../../results/revision/fidelity"
    def table(stem):
        return pd.read_csv(out/f"{stem}.tsv", sep="\t")
    null = table("null").iloc[0]
    sources = table("sources")
    ranks = table("rankings")
    targets = table("targets")
    check = table("graph_check").iloc[0]
    stats = table("agreements")
    run = json.loads((out/"run.json").read_text())
    locked = pd.read_csv(root/"results/E5/tables/fidelity.tsv", sep="\t").iloc[0]
    _, lineage, malignant, source, check_h, check_s = list(stats.itertuples(index=False))
    release = stats.iloc[0]
    comparison = targets[["gene", "s26_lineage", "s26_spatial", "e5_lineage",
                          "e5_spatial", "source_spatial_i"]].copy()
    comparison.columns = ["Gene", "Published lineage", "Published spatial",
                          "Reconstructed lineage", "Spatial, malignant", "Spatial, all types"]
    text = ["# PEtracer fidelity audit",
            "This is a supplementary investigation after the original analysis. "
            "The [audit plan](fidelity_design.md) preceded the additional calculations. "
            "No gate, estimate or call in the primary analysis was changed."]
    if run["status"] == "done":
        _figure(out, targets, stats)
        text.extend([
            "## Why the original target failed",
            f"The original PEtracer [fidelity check](../../results/E5/tables/fidelity.tsv) "
            f"**{locked.fidelity}**. The protocol required Cldn4 to have higher lineage "
            "autocorrelation and lower spatial autocorrelation than both Fgf1 and Fgfbp1. "
            "In the published data Cldn4 has the largest coefficient on **both** axes. "
            "The numerical result can therefore be reproduced while the prespecified ranking fails.",
            comparison.to_markdown(index=False, floatfmt=("",".2f",".2f",".4f",".4f",".4f")),
            f"Sources are [Koblan et al., supplementary Table S26]({SOURCES['S26']}) and the "
            f"[matched target records]({base}/targets.tsv). The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12766569/) "
            "describes Fgf1 and Fgfbp1 as spatially restricted. Its "
            f"[figure code](https://github.com/jweissmanlab/PEtracer-2025/blob/{COMMIT}/tumor_tracing/plot.py#L1128-L1142) "
            "compares the two coordinates of each gene. The prose does not establish a strict "
            "between-gene ordering of spatial coefficients. The [original target](../../../SPACECLONES_PROJECT.md) "
            "remains in force.",
            "## Agreement across the whole expression panel",
            f"We paired all expression features by name for M3-T1, excluding module scores. "
            f"The lineage calculation agreed with the [unrounded release]({SOURCES['release']}) for "
            f"**{release.concordant}/{release.reference_genes}** genes, with a maximum absolute difference of "
            f"{release.max_absolute:.2g}. At the precision of the published table ({lineage.precision}), "
            f"**{lineage.concordant}/{lineage.reference_genes}** lineage coefficients and "
            f"**{source.concordant}/{source.reference_genes}** spatial coefficients from the source population matched. "
            f"Restricting the graph to malignant cells within sections matched "
            f"**{malignant.concordant}/{malignant.reference_genes}** spatial coefficients. "
            "These are numerical checks on a shared specimen. The genes are not biological replicates.",
            f"![Published target coefficients and spatial agreement]({base}/agreement.png)",
            f"**Figure.** The left panel shows the [target genes]({base}/targets.tsv). The right panel shows the "
            f"[cumulative distribution]({base}/agreement_curve.tsv) of absolute discrepancies across "
            f"{source.matched} genes from the same tumour. Each curve gives the fraction within the discrepancy "
            "on the horizontal axis. The dashed line marks half a rounding step in the published table.",
            "## Why the populations differ",
            f"The Methods describe malignant cells within {check.radius_um:g} μm. The released scripts assign "
            "every M3 cell to the same tumour, remove M3-3 and query the aligned grid without a section key. "
            f"The reconstructed source graph retained {int(targets.spatial_cells.iloc[0]):,} cells and "
            f"{int(targets.cross_section_edges.iloc[0]):,} cross-section edges. The primary graph retained "
            f"{int(check.spatial_cells):,} malignant cells and forbade cross-section edges. These differences "
            "occur together. The comparison does not isolate a contribution from either one. "
            "The [source audit](../../results/E5/tables/source_audit.tsv) identifies the exact scripts and line ranges.",
            f"The paper specifies {int(locked.draws):,} permutations and Benjamini–Hochberg adjustment. "
            "The plotting script uses a normal approximation. The comparisons here concern observed "
            "coefficients only. Neither tail probabilities nor discovery lists were retrospectively substituted. "
            "The local permutation analysis remains exploratory and cannot establish a changed published call.",
            "## Independent checks",
            f"Before the new tissue calculation we evaluated all {int(null.permutations)} labelings of a "
            f"{int(null.vertices)}-vertex path. The mean Moran coefficient was {null['mean']:.3f}, equal to the exact "
            f"null expectation. The inclusive upper-tail rank test rejected {null.rejection:.2%} at the nominal "
            f"{null.alpha:.0%} level. Dense and edge-sum calculations differed by at most "
            f"{null.max_absolute_error:.2g}. This [numerical check]({base}/null.tsv) verifies the implementation "
            "on the synthetic graph. It does not certify local matching on tissue.",
            f"We independently enumerated leaf pairs at their branching node, using a time distance of at most "
            f"{int(check.path_days)} days for the {int(check.common_ancestor_days)}-day ancestor criterion. "
            f"The graph retained {int(check.lineage_cells):,} cells in {int(check.lineage_edges):,} undirected pairs. "
            f"Spatial pairs were rebuilt within each retained section. Standardizing raw counts after removing "
            "isolates gives the same statistic as normalizing by centered sums of squares. Recomputed target "
            f"coefficients differed from E5 by at most {check_h.max_absolute:.2g} for lineage and "
            f"{check_s.max_absolute:.2g} for space, within the prespecified software tolerance "
            f"of {run['precision_threshold']:g}. [Independent graph counts]({base}/graph_check.tsv), "
            f"[agreement summary]({base}/agreements.tsv), [per-gene discrepancies]({base}/differences.tsv) and "
            f"[strict rank comparisons]({base}/rankings.tsv) preserve the denominators and differences."])
        if (ranks.both_pass.any() or not ranks.lineage_pass.all() or ranks.spatial_pass.any()
                or source.concordant != source.matched or lineage.concordant != lineage.matched
                or max(check_h.max_absolute, check_s.max_absolute) > run["precision_threshold"]):
            raise ValueError("Audit differs from the reviewed interpretation. Recheck before reporting.")
    else:
        text.extend(["## Incomplete source retrieval",
                     "At least one pinned numerical source was unavailable. The original gate remains unchanged.",
                     sources[["label", "status", "errors"]].to_markdown(index=False)])
    text.extend([
        "## Other potential studies",
        "The [SpaceBar publication](https://www.nature.com/articles/s41592-025-02968-w) links to a "
        f"[repository](https://github.com/grantkinsler/SpatialBarcodes/tree/bde5a854a5115114999c464e9cbd61e4f32df6cc) "
        "whose revision was unchanged on review. Its [tumour inventory](../../results/DATA/tables/D1_inventory.tsv) "
        "contains scores and selected annotations. The complete tumour count matrix and spatial assignments "
        "needed to rerun the analysis were unavailable. Reusing the reported scores would be circular.",
        "The [SPACE-seq paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13401910/) identifies "
        "[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327939) as the lineage source "
        "and the Single Cell Portal as the spatial expression source. The [portal download instructions]"
        "(https://singlecell.zendesk.com/hc/en-us/articles/360061005991-Downloading-data) require a login. "
        "The linked code repository was unavailable at review. The anonymous [GEO inventory]"
        "(../../results/DATA/tables/D3_manifest.tsv) lacks the matched expression matrices and coordinates. "
        "We could not rerun the published C-SIDE analysis. The authors’ experimental validation of SELENOP stands.",
        "## Reproduction",
        "After the main analysis, run `python -m spaceclones.revisit_fidelity` from the project directory "
        "with `PYTHONPATH=src` in the pinned environment. The first run reads the article supplement as ZIP "
        "transport and parses only bounded literal XML tables. It also reads the public release CSV. No office "
        f"application or depositor code is executed. [Source digests]({base}/sources.tsv) and "
        f"[run metadata]({base}/run.json) describe the deterministic audit. The cache stays under "
        "`data/revision/fidelity`."])
    (root/"reports/revision/fidelity.md").write_text("\n\n".join(text)+"\n", encoding="utf8")


def run(root=ROOT):
    calculate(root)
    report(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--report-only", action="store_true", help="Render from the archived tables")
    args = parser.parse_args()
    (report if args.report_only else run)(args.root)
