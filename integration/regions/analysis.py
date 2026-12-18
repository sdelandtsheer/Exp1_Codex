"""Reproduce the R1 split distribution and assess section and mouse replication.

Run python -m integration.regions.analysis from the repository root.
"""
from __future__ import annotations

import gc
import json
import math
import os

for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                  "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_variable] = "1"

import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.stats import false_discovery_control

from . import contrasts as ct
from .d6 import ARCHIVE, OUT, ROOT, audit, digest, write
from .material import PANEL, SEED, layouts, read, study
from .replication import run as r3

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
METHODS = {"spot": "section_rank", "lesion": "region_welch", "pooled": "pooled_rank"}


def panels(tissue):
    keep = tissue.genes != "WPRE"
    return {"all": np.ones(len(keep), bool), "without_WPRE": keep, "without_proxy": tissue.proxy}


def split_index(study, assignment):
    """Keep section support and mouse summaries attached to each explicit label set."""
    indicators = study.region_sections[:, None] == np.unique(study.region_sections)
    n = assignment @ indicators
    valid = (n > 0) & (n < indicators.sum(axis=0))
    differences = ct.donor_differences(study.panel, assignment, study.region_sections, study.region_mice)
    mice = np.unique(study.region_mice)
    mean, prob = np.array([ct.sign_test(row) for row in differences]).T
    result = pd.DataFrame(dict(
        split=np.arange(len(assignment)), selected=["|".join(study.names[x.astype(bool)]) for x in assignment],
        spots_group1=(assignment @ study.sizes).astype(int), contributing_sections=valid.sum(axis=1),
        contributing_mice=np.isfinite(differences).sum(axis=1), balanced=np.all(n == 1, axis=1),
        panel_difference=mean, panel_sign_p=prob))
    for j, mouse in enumerate(mice):
        result[f"mouse_{mouse}"] = differences[:, j]
    return result


def score_frame(p, keep, strict=False):
    """Counts for a declared feature family. Exclude unestimable assignments explicitly."""
    x = p[:, keep]
    if not x.shape[1]:
        raise ValueError("Empty retained panel")
    valid = np.isfinite(x).all(axis=1)
    if np.isfinite(x[~valid]).any():
        raise ValueError("Partial feature family")
    count = (x < .05).sum(axis=1)
    if strict:
        discoveries = (false_discovery_control(x, axis=1) < .05).sum(axis=1)
    else:
        discoveries = ct.bh_count(x)
    return pd.DataFrame(dict(tests=np.where(valid, x.shape[1], 0),
                             reject=np.where(valid, count, np.nan),
                             rate=np.where(valid, count/x.shape[1], np.nan),
                             discoveries=discoveries))


def split_methods(s, allocations, balanced):
    z = ct.rank_statistic(s.y, s.spot_regions, s.spot_sections, allocations)
    yield "section_rank", ct.two_sided_normal(z), False
    yield "section_rank_exact", ct.exact_tail(z[balanced]), True
    del z
    z = ct.rank_statistic(s.y, s.spot_regions, np.zeros(len(s.y)), allocations)
    yield "pooled_rank", ct.two_sided_normal(z), False
    del z
    yield "region_welch", ct.welch(s.means, allocations), False
    yield "pseudobulk_welch", ct.welch(s.pbulk, allocations), False
    t, p = ct.blocked(s.pbulk, allocations, s.region_sections)
    yield "pseudobulk_blocked", p, False
    yield "pseudobulk_blocked_exact", ct.exact_tail(t[balanced]), True


def variance_ratio(s):
    ss = np.zeros(s.y.shape[1])
    for section in np.unique(s.spot_sections):
        take = s.spot_sections == section
        ss += s.y[take].var(axis=0, ddof=1, dtype=float) * (take.sum()-1)
    pooled = ss / (len(s.y) - len(np.unique(s.spot_sections)))
    harmonic = len(s.sizes) / (1. / s.sizes.astype(np.float32)).sum()
    return s.means.var(axis=0, ddof=1) * harmonic / pooled


def _record(checks, label, actual, expected, tolerance=0.):
    a, b = np.asarray(actual, float), np.asarray(expected, float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError(f"Unmatched values for {label}")
    delta = np.abs(a-b)
    checks.append(dict(check=label, n=a.size, maximum_difference=delta.max(), tolerance=tolerance,
                       mismatches=int((delta > tolerance).sum())))


def replay_checks(record, by_gene, folder, checks):
    """Compare every stored R1 split and negative-control statistic by original index."""
    old = pd.read_csv(folder / "relabel_splits.tsv", sep="\t").set_index("split").sort_index()
    _record(checks, "spot membership", record.spots_group1, old.spots_group1)
    for label, method in METHODS.items():
        _record(checks, f"BH {method}", record[f"disc_{method}"], old[f"disc_{label}"])
        _record(checks, f"rate {method}", record[f"rate_{method}"], old[f"fpr_{label}"], 1e-12)
    before = pd.read_parquet(folder / "relabel_genes.parquet").set_index("gene")
    current = by_gene.set_index("gene").loc[before.index]
    for col in ["fpr_spot", "fpr_lesion", "var_ratio"]:
        _record(checks, col, current[col], before[col], 1e-6 if col == "var_ratio" else 1e-12)


def evaluate_splits(tissue, out, folder, checks):
    rows, seeds, donor_rows, shuffled = [], [], [], []
    feature_rows = pd.DataFrame(dict(gene=tissue.genes, proxy_retained=tissue.proxy))
    select = panels(tissue)
    for support, j, ids, stream in layouts(tissue):
        print(f"Testing {support} {j}", flush=True)
        for key, value in stream.items():
            seeds.append(dict(layout=support, replicate=j, section=key, seed=value))
        s = study(tissue, ids)
        alloc = ct.allocations(s.region_sections, 4)
        record = split_index(s, alloc)
        balanced = record.balanced.to_numpy()
        if len(alloc) != 715 or balanced.sum() != 108:
            raise ValueError("Unexpected KP allocation counts")
        donor_rows.append(record.assign(layout=support, replicate=j))
        for method, p, fixed in split_methods(s, alloc, balanced):
            if support == "annotated" and method in ("section_rank", "region_welch"):
                key = "fpr_spot" if method == "section_rank" else "fpr_lesion"
                feature_rows[key] = (p < .05).mean(axis=0)
            for panel, keep in select.items():
                # The two exclusion analyses concern the original annotations.
                if panel != "all" and support != "annotated":
                    continue
                result = score_frame(p, keep)
                result["split"] = np.flatnonzero(balanced) if fixed else np.arange(len(alloc))
                result["balanced"] = True if fixed else balanced
                result["family"] = panel
                result["method"] = method
                result["layout"] = support
                result["replicate"] = j
                rows.append(result)
                if not fixed and panel == "all":
                    record[f"disc_{method}"] = result.discoveries
                    record[f"rate_{method}"] = result.rate
            del p
        if support == "annotated":
            feature_rows["var_ratio"] = variance_ratio(s)
            replay_checks(record, feature_rows, folder, checks)
            write(record, out / "annotated_splits.tsv")
        if support == "shuffle":
            shuffled.append(dict(**{f"fpr_{m}": record[f"rate_{label}"].mean() for m, label in METHODS.items()},
                                 disc_spot_median=record.disc_section_rank.median(),
                                 disc_pooled_median=record.disc_pooled_rank.median()))
        del s
        gc.collect()
    shuf = pd.DataFrame(shuffled)
    archived = pd.read_csv(folder / "relabel_negative_control.tsv", sep="\t")
    for col in archived.columns:
        _record(checks, f"negative control {col}", shuf[col], archived[col], 1e-12)
    failed = json_read(folder / "relabel_checks.json")["shuffles"]
    _record(checks, "earlier pooled-control median", shuf.disc_pooled_median,
            [row["disc_spot_median"] for row in failed])
    _record(checks, "earlier pooled-control rate", shuf.fpr_pooled, [row["fpr_spot"] for row in failed], 1e-9)
    write(shuf, out / "shuffles.tsv")
    write(pd.DataFrame(seeds), out / "seeds.tsv")
    feature_rows.to_parquet(out / "gene_checks.parquet", index=False)
    pd.concat(donor_rows, ignore_index=True).to_parquet(out / "panel_splits.parquet", index=False)
    frame = pd.concat(rows, ignore_index=True)
    frame.to_parquet(out / "all_splits.parquet", index=False)
    write(summarize(frame), out / "split_summary.tsv")


def summarize(frame):
    summaries = []
    groups = ["layout", "family", "method"]
    for values, block in frame.groupby(groups):
        for scheme in ("all", "balanced"):
            if scheme == "all" and values[2].endswith("_exact"):
                continue
            part = block if scheme == "all" else block[block.balanced]
            tests = part.tests.sum()
            valid = part[part.tests > 0]
            summaries.append(dict(**dict(zip(groups, values)), assignments=scheme,
                                  layouts=part.replicate.nunique(), splits=part.split.nunique(),
                                  estimable=len(valid), total=len(part), genes=part.tests.max(),
                                  tests=tests, reject=int(valid.reject.sum()), rate=valid.reject.sum()/tests,
                                  any_discovery=int(valid.discoveries.gt(0).sum()),
                                  median=valid.discoveries.median(), minimum=valid.discoveries.min(),
                                  maximum=valid.discoveries.max(), q25=valid.discoveries.quantile(.25),
                                  q75=valid.discoveries.quantile(.75)))
    return pd.DataFrame(summaries)


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def annotation_contrast(tissue, out, folder, checks):
    """The recorded comparison is an association of annotations with their own inputs."""
    s = study(tissue, tissue.ids)
    observed = np.char.startswith(s.names.astype(str), "Tgfbr2").astype(float)[None, :]
    margins = observed @ (s.region_sections[:, None] == np.unique(s.region_sections))
    alloc = ct.allocations(s.region_sections, 4)
    restricted = ct.allocations(s.region_sections, 4, margins)
    idx = np.flatnonzero(np.all(restricted == observed, axis=1)).item()
    if len(alloc) != 2380 or len(restricted) != 240:
        raise ValueError("Unexpected assignment count")
    rank = lambda a: ct.rank_statistic(s.y, s.spot_regions, s.spot_sections, a)
    z = rank(observed)
    larger = np.zeros(z.shape[1], int)
    for i in range(0, len(alloc), 128):
        larger += (np.abs(rank(alloc[i:i+128])) >= np.abs(z)-1e-9).sum(axis=0)
    score = rank(restricted)
    stat, p = ct.blocked(s.pbulk, restricted, s.region_sections)
    spot_exact = ct.exact_tail(score)
    blocked_exact = ct.exact_tail(stat)
    summary, distribution = [], []
    outcomes = dict(section_rank=ct.two_sided_normal(z), region_welch=ct.welch(s.means, observed),
                    unrestricted_exact=(larger/len(alloc))[None, :],
                    pseudobulk_welch=ct.welch(s.pbulk, observed),
                    pseudobulk_blocked=p[[idx]], section_rank_exact=spot_exact[[idx]],
                    pseudobulk_blocked_exact=blocked_exact[[idx]])
    for family, keep in panels(tissue).items():
        for method, values in outcomes.items():
            row = score_frame(values, keep, strict=True).iloc[0].to_dict()
            summary.append(dict(family=family, method=method, **row))
        for method, values in [("section_rank_exact", spot_exact), ("pseudobulk_blocked_exact", blocked_exact)]:
            frame = score_frame(values, keep, strict=True)
            frame["method"], frame["family"] = method, family
            frame["assignment"] = np.arange(len(values))
            frame["observed"] = frame.assignment.eq(idx)
            distribution.append(frame)
    old = pd.read_parquet(folder / "real_comparison.parquet").set_index("gene").loc[tissue.genes]
    _record(checks, "annotation z", z[0], old.z_spot, 1.e-10)
    for method, name in (("section_rank", "spot"), ("region_welch", "lesion_welch"),
                         ("unrestricted_exact", "lesion_perm")):
        x = outcomes[method][0]
        _record(checks, f"annotation p {method}", x, old[f"p_{name}"], 1.e-9)
        q = false_discovery_control(x)
        _record(checks, f"annotation q {method}", q, old[f"q_{name}"], 1.e-9)
        _record(checks, f"annotation BH {method}", (q < .05).sum(), (old[f"q_{name}"] < .05).sum())
    write(pd.DataFrame(summary), out / "annotation.tsv")
    write(pd.concat(distribution, ignore_index=True), out / "conditional_assignments.tsv")
    donor = split_index(s, restricted)
    donor["observed"] = donor.split.eq(idx)
    write(donor, out / "annotation_panel.tsv")
    rows = []
    for sid in np.unique(s.region_sections):
        take = s.region_sections == sid
        treated = take & observed[0].astype(bool)
        control = take & ~observed[0].astype(bool)
        difference = s.panel[treated].mean()-s.panel[control].mean() if treated.any() else np.nan
        rows.append(dict(section=sid, mouse=s.region_mice[take][0], tgfbr2=treated.sum(), kp=control.sum(),
                         difference=difference))
    write(pd.DataFrame(rows), out / "panel_sections.tsv")


def run(root=ROOT):
    audit(root)
    out = root / OUT
    history = root / ARCHIVE / "R1/tables"
    data = read(root)
    write(data.hvg_summary, out / "grouping_features.tsv")
    checks = []
    _record(checks, "gene count", len(data.genes), json_read(history / "relabel_summary.json")["n_genes"])
    evaluate_splits(data, out, history, checks)
    write(pd.DataFrame(checks), out / "replay.tsv")
    print("Reconstructing annotation contrasts", flush=True)
    annotation_contrast(data, out, history, checks)
    write(pd.DataFrame(checks), out / "replay.tsv")
    rows = []
    for panel, keep in panels(data).items():
        for name, n in [("kp_all", 715), ("kp_balanced", 108),
                        ("annotation_all", 2380), ("annotation_conditioned", 240)]:
            rows.append(dict(family=panel, genes=keep.sum(), design=name, assignments=n, p_floor=1/n,
                             first_bh_rank=math.ceil(keep.sum()*20/n),
                             first_strict_bh_rank=int(keep.sum()*20//n)+1))
    write(pd.DataFrame(rows), out / "resolution.tsv")
    r3(root)
    files = [root / "integration/regions/design.md", root / ARCHIVE / "E6/tables/lesions.tsv",
             root / ARCHIVE / "E1/tables/shape_templates.parquet", root / ARCHIVE / "R3/tables/design_power.tsv",
             out / "inputs.tsv", *sorted(history.glob("*"))]
    info = dict(seed=SEED, historical_rng_seed=5, synthetic_layouts_per_support=5, shuffles=5,
                kp_regions=int(data.regions.knockout.eq("KP").sum()),
                tgfbr2_regions=int(data.regions.knockout.eq("Tgfbr2").sum()),
                genes={k: int(v.sum()) for k, v in panels(data).items()}, panel=PANEL,
                mismatches=sum(row["mismatches"] for row in checks),
                inputs={p.relative_to(root).as_posix(): digest(p) for p in files})
    (out / "run.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    print("R1 mismatches", info["mismatches"], flush=True)


if __name__ == "__main__":
    run()
