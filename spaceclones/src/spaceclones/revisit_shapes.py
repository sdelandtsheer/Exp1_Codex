"""Exploratory R3 template sensitivity, as specified in reports/revision/PLAN.md.

Run after E1–E3 and G2 with python -m spaceclones.revisit_shapes.
All outputs are separate from the primary analysis. No gate is recomputed.
"""
from __future__ import annotations

import gc
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import yaml

from .benchmark import Section, key
from .clones import PlacementError
from .tests import Design

ROOT = Path(__file__).resolve().parents[2]
SIZES = (100, 400)
IDENTITY = ["dataset", "sample_id", "section_id", "label", "clone_id"]
SECTION = ["dataset", "section_id"]


def _sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _write(frame, path):
    tmp = path.with_suffix(".partial")
    frame.to_csv(tmp, index=False, sep="\t", lineterminator="\n")
    tmp.replace(path)


def templates(records, sizes=SIZES):
    """Keep distinct E1 records. A clone can span several sections."""
    if records.duplicated(IDENTITY).any():
        raise ValueError("Duplicated source record")
    result = []
    for size in sizes:
        eligible = records.loc[records.n_cells >= size].sort_values(
            ["n_cells", "section_id", "label", "clone_id"])
        original = eligible.loc[eligible.n_cells == eligible.n_cells.min()].copy()
        if len(original) != 1:
            raise ValueError("A unique primary source template is required for this audit")
        original["role"] = "original"
        original["template"] = f"O{size}"
        candidates = eligible.drop(index=original.index)
        candidates = candidates[candidates.label.str.startswith("clade_")]
        alternate = candidates.groupby("sample_id").head(2).copy()
        alternate["role"] = "alternate"
        order = 1 + alternate.groupby("sample_id").cumcount()
        alternate["template"] = f"A{size}-" + alternate.sample_id + "-" + order.astype(str)
        result.append(pd.concat([original, alternate]).assign(size=size))
    return pd.concat(result, ignore_index=True).sort_values(["size", "role", "template"])


def _load_templates(folder):
    full = pd.read_parquet(folder / "shape_templates.parquet")
    metrics = pd.read_parquet(folder / "clone_geometry.parquet")
    cols = IDENTITY + ["n_cells"]
    geometry = ["same_clone_frac", "n_components", "gyration_ratio"]
    geom = metrics.loc[metrics.primary & (metrics.n_cells >= 25), cols + geometry]
    if set(full.dataset) != {"D2"} or len(full) != len(geom):
        raise ValueError("Source collection changed")
    choices = templates(full).merge(geom, on=cols, how="left", validate="many_to_one")
    if choices.n_components.isna().any() or (choices.xy.map(len) != choices.n_cells).any():
        raise ValueError("Shape does not match the primary E1 geometry table")
    return full, choices


def _strata(gate):
    """Only original released score contributors. Expand to both sizes in each."""
    active = [p for p in gate["inputs"]["platforms"] if p["state"] == "released"]
    if gate["generator"] != "transplant" or any(p["gene_class"] != "score" for p in active):
        raise ValueError("Unexpected primary endpoint")
    strata = pd.DataFrame([dict(platform=p["platform"], **r) for p in active
                           for r in p["exact_strata"]])
    sections = strata.drop(columns="size").drop_duplicates()
    if len(sections) != 8 or sections.duplicated(SECTION).any():
        raise ValueError("Contributors or within-section test changed")
    return sections.merge(pd.DataFrame({"size": SIZES}), how="cross").merge(
        strata.assign(original_support=True), how="left", validate="one_to_one"
    ).assign(original_support=lambda x: x.original_support.eq(True))


def _place(section, pool, size, seed, requested, generator="transplant"):
    """Reuse E3's exact resampling, rotation, assignment and retry limits."""
    try:
        ix = section.place(pool, size, generator, requested, seed)
    except PlacementError as exc:
        if str(exc) != "All requested templates rejected":
            raise
        return np.empty((0, size), dtype=np.int32)
    if (ix.shape[1] != size or len(ix) > requested or ix.min() < 0 or ix.max() >= section.s.n
            or np.any(np.diff(np.sort(ix, axis=1), axis=1) == 0)):
        raise ValueError("Invalid placement")
    return ix


def _score(ix, design, scores, test, seed):
    """Return one row of counts per mask, including ties in the empirical tails."""
    if not len(ix):
        return pd.DataFrame(columns=["genes", "reject", "strict", "lower"], dtype=int)
    diff, p = design.evaluate(ix, scores, None, key(seed, "bulk"))
    if not np.isfinite(p[test]).all():
        raise ValueError("Nonfinite score test")
    hits = p[test] <= .05
    return pd.DataFrame(dict(genes=hits.shape[1], reject=hits.sum(1),
                             strict=(p[test] <= .01).sum(1), lower=(hits & (diff < 0)).sum(1)))


def _check_archive(ix, counts, masks, metrics, seed):
    """Compare every mask in order and each archived score summary, including direction."""
    for block in (masks, metrics):
        if not np.array_equal(block.clone, np.arange(len(ix))) or not block.seed.eq(seed).all():
            raise ValueError("Archived numbering or bank seed differs")
    if len(ix) and not np.array_equal(np.stack(masks.indices), ix):
        raise ValueError("Replayed mask differs from E3")
    if not np.array_equal(metrics[counts.columns].to_numpy(), counts.to_numpy()):
        raise ValueError("Score counts differ from E3")


def _evaluate(root, params, cases, chosen, full=None):
    """One section at a time. Supplying the full E1 pool triggers E3 verification."""
    ds, sid = cases.iloc[0][SECTION]
    section = Section(root / "data/processed" / ds / (sid + ".h5ad"), params["seed"])
    scores = sparse.hstack([sparse.csr_matrix(section.raw[:, cols].sum(1))
                            for cols in section.foreign.values()], format="csc")
    total = params["null_clones_per_condition"]
    if full is not None:
        archive = root / "results/E3/tables"
        filters = [("dataset", "==", ds), ("section_id", "==", sid), ("state", "==", "released"),
                   ("generator", "in", ["transplant", "scattered"]), ("size", "in", list(SIZES))]
        masks = pd.read_parquet(archive / "masks.parquet", filters=filters)
        metrics = pd.read_parquet(archive / "clone_metrics.parquet", filters=filters + [
            ("gene_class", "==", "score"), ("test", "==", cases.test.iloc[0])])
    records = []
    for case in cases.itertuples(index=False):
        n = int(case.size)
        bank = key(section.seed, "reference", n, False)
        design = Design(section.s, n, bank, [case.test], b=params["mc_draws"])
        if full is not None:
            plans = [(generator, name, full, key(section.seed, "grid", n, generator))
                     for generator, name in [("scattered", "scattered"), ("transplant", f"O{n}")]]
        else:
            plans = [("transplant", name, pool, key(section.seed, "R3", n, name))
                     for name, pool in chosen[chosen["size"] == n].groupby("template")]
        for generator, name, pool, seed in plans:
            ix = _place(section, pool, n, seed, total, generator)
            counts = _score(ix, design, scores, case.test, bank)
            if full is not None:
                blocks = [t[(t["size"] == n) & (t.generator == generator)].sort_values("clone")
                          for t in (masks, metrics)]
                _check_archive(ix, counts, *blocks, bank)
                expected = generator == "scattered" or case.original_support
                if bool(len(ix)) != expected:
                    raise ValueError("Archived score coverage differs from G2")
            tests = int(counts.genes.sum())
            rejects = int(counts.reject.sum())
            records.append(dict(**case._asdict(), template=name, placement_seed=seed, bank_seed=bank,
                                requested=total, placed=len(ix), failed=total-len(ix), tests=tests,
                                reject=rejects, lower=int(counts.lower.sum()),
                                rate=rejects/tests if tests else np.nan,
                                mask_sha256=hashlib.sha256(ix.astype("<i4").tobytes()).hexdigest()))
    return records


def _summary(frame):
    """Weight available templates equally within section, then available sections equally."""
    success = frame[frame.placed > 0]
    means = success.groupby(SECTION)[["rate", "scattered_rate"]].mean()
    count = len(means)
    rate = means.rate.mean()
    baseline = means.scattered_rate.mean()
    return dict(target_sections=len(frame[SECTION].drop_duplicates()), sections=count,
                templates_planned=frame.template.nunique(), templates_used=success.template.nunique(),
                common_templates=int((success.groupby("template").size() == count).sum()),
                supported_pairs=len(success), planned_pairs=len(frame),
                requested=frame.requested.sum(), placed=frame.placed.sum(),
                tests=frame.tests.sum(), reject=frame.reject.sum(),
                rate=rate, scattered_rate=baseline, difference=rate-baseline,
                reaches_15=bool(rate >= .15) if count else None)


def summaries(table):
    """Comparisons share only section and size. Scattered labels are not paired by index."""
    sizes, shapes, omissions, sections = [], [], [], []
    for (platform, size, role), part in table.groupby(["platform", "size", "role"]):
        meta = dict(platform=platform, size=size, role=role)
        full = _summary(part)
        sizes.append(dict(**meta, **full))
        for (ds, sid), block in part.groupby(SECTION):
            sections.append(dict(**meta, dataset=ds, section_id=sid, test=block.test.iloc[0],
                                 **_summary(block)))
        for template, block in part.groupby("template"):
            shapes.append(dict(**meta, template=template, **_summary(block)))
            if role == "alternate":
                rest = _summary(part[part.template != template])
                omissions.append(dict(**meta, omitted=template, **rest,
                                      sections_changed=rest["sections"] != full["sections"],
                                      threshold_changed=rest["reaches_15"] != full["reaches_15"]))
    return {"by_size": pd.DataFrame(sizes), "by_template": pd.DataFrame(shapes),
            "by_section": pd.DataFrame(sections), "omissions": pd.DataFrame(omissions)}


def run(root=ROOT):
    root = Path(root)
    output = root / "results/revision/shapes"
    output.mkdir(parents=True, exist_ok=True)
    gate_path = root / "results/gates/G2.json"
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    params = yaml.safe_load((root / "config.yaml").read_text(encoding="utf-8"))
    if (params["null_clones_per_condition"], params["mc_draws"], params["alpha"]) != (200, 199, .05):
        raise ValueError("Unexpected original design")
    full, chosen = _load_templates(root / "results/E1/tables")
    cases = _strata(gate)
    _write(chosen.drop(columns="xy"), output / "templates.tsv")

    def stage(replay):
        rows = []
        for ids, group in cases.groupby(SECTION):
            print("Verifying" if replay else "Alternates", *ids, flush=True)
            rows.extend(_evaluate(root, params, group, chosen[chosen.role == "alternate"],
                                  full if replay else None))
            gc.collect()
        return pd.DataFrame(rows)

    checked = stage(True)
    original = checked[checked.template != "scattered"]
    for item in gate["inputs"]["platforms"]:
        if item["state"] == "released":
            group = original[original.platform == item["platform"]]
            if (group.tests.sum(), group.reject.sum()) != (item["tests"], item["rejections"]):
                raise ValueError("Original pooled counts do not match G2")
    _write(checked, output / "verification.tsv")
    control = checked[checked.template == "scattered"][SECTION + ["size", "rate"]]
    rates = pd.concat([original, stage(False)], ignore_index=True)
    rates = rates.merge(chosen[["template", "role", "sample_id"]], on="template", validate="many_to_one")
    rates = rates.merge(control.rename(columns={"rate": "scattered_rate"}),
                        on=SECTION + ["size"], validate="many_to_one")
    rates["support_changed"] = rates.placed.gt(0) != rates.original_support
    _write(rates, output / "placements.tsv")
    tables = summaries(rates)
    for name, table in tables.items():
        _write(table, output / (name + ".tsv"))
    files = [root / "config.yaml", root / "reports/revision/PLAN.md", gate_path,
             root / "results/E1/tables/shape_templates.parquet", root / "results/E1/tables/clone_geometry.parquet",
             root / "results/E3/tables/masks.parquet", root / "results/E3/tables/clone_metrics.parquet"]
    files += [root / "data/processed" / ds / (s + ".h5ad") for ds, s in cases.groupby(SECTION).groups]
    info = dict(seed=params["seed"], draws=params["mc_draws"], alpha=params["alpha"],
                templates_in_pool=len(full), verified_masks=int(checked.placed.sum()),
                verified_primary_masks=int(original.placed.sum()), verified_tests=int(checked.tests.sum()),
                verified_primary_tests=int(original.tests.sum()), verified_primary_reject=int(original.reject.sum()),
                verified_primary_strata=int(original.original_support.sum()),
                target_sections=len(cases.groupby(SECTION)), placements_per_template=params["null_clones_per_condition"],
                alternate_templates=int((chosen.role == "alternate").sum()),
                alternate_requested=int(rates[rates.role == "alternate"].requested.sum()),
                alternate_placed=int(rates[rates.role == "alternate"].placed.sum()),
                sha256={p.relative_to(root).as_posix(): _sha(p) for p in files})
    (output / "run.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    print(tables["by_size"].to_string(index=False), flush=True)
    return tables


if __name__ == "__main__":
    run()
