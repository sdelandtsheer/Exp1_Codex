"""E2. Descriptive foreign counts and contact-dependent expression.

The neighbour-count slope is a proxy. Shared spatial causes, expression depth
and correlated annotation errors can all change it without molecule transfer.
"""
from __future__ import annotations

from pathlib import Path
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from .census import _ratio


def _types(data):
    labels = data.obs["cell_type"].astype("string").fillna("").str.strip().str.lower()
    return labels.mask(labels.isin(["unknown", "unassigned"]), "").to_numpy(str)


def _counts(data):
    return data.layers["counts"] if "counts" in data.layers else data.X


def _contact(graph, types):
    """Fraction of typed neighbours of another type and two-step interior."""
    i, j = graph.nonzero()
    typed = (types[i] != "") & (types[j] != "")
    other = typed & (types[i] != types[j])
    n = len(types)
    frac = _ratio(np.bincount(i[other], minlength=n), np.bincount(i[typed], minlength=n))
    # Unknown neighbours invalidate the evidence for an interior cell.
    unsafe = np.bincount(i[other | ~typed], minlength=n) > 0
    interior = (~unsafe) & np.isfinite(frac) & ((graph @ unsafe.astype(float)) == 0)
    return frac, interior


def _reference_path(section, name):
    section = Path(section).resolve()
    bases = [section.parent]
    root = next((p.parent for p in section.parents if p.name == "data"), None)
    if root is not None:
        bases.append(root)
    for base in bases:
        p = (base / name).resolve()
        if p.suffix == ".h5ad" and p.is_relative_to(base) and p.is_file():
            return p
    return None


def _profile(reference, genes, target, mask=None, d2=False):
    """Return matched spatial columns, expression means and target detection."""
    types = _types(reference)
    if mask is not None:
        types = np.where(mask, types, "")
    names, counts = np.unique(types, return_counts=True)
    others = [name for name in names if name and name != target]
    if not others or target not in names:
        return None
    if d2 and sum(n >= 200 and t not in ("", "malignant") for t, n in zip(names, counts)) < 3:
        return None
    # Exclude ambiguous duplicate gene symbols, retaining the spatial order.
    rgenes = pd.Index(reference.var_names)
    genes = pd.Index(genes)
    unique = (~rgenes.duplicated(keep=False)).nonzero()[0]
    ref_idx = rgenes[unique].get_indexer(genes)
    idx = np.flatnonzero((ref_idx >= 0) & ~genes.duplicated(keep=False))
    if not len(idx):
        return None
    cols = unique[ref_idx[idx]]
    matrix = _counts(reference)
    means = []
    for name in [target, *others]:
        m = matrix[types == name][:, cols]
        means.append(np.asarray(m.mean(axis=0, dtype=np.float64)).ravel())
        if name == target:
            detection = np.asarray((m > 0).mean(axis=0)).ravel()
    return idx, np.asarray(means), detection, np.asarray(others)


@lru_cache(maxsize=4)
def _external(source, modified, genes, target, d2):
    """Keep summary vectors across sections, releasing large reference matrices."""
    import anndata as ad
    return _profile(ad.read_h5ad(source), genes, target, d2=d2)


def _resolve(data, path):
    types = _types(data)
    targets = np.unique(types[data.obs["eligible"].to_numpy(bool)])
    if len(targets) != 1 or not targets[0] or len(set(types) - {""}) < 2:
        return None, "no_eligible_contrast"
    target = targets[0]
    name = data.uns.get("reference")
    if name:
        source = _reference_path(path, str(name))
        if source is not None:
            match = _external(source, source.stat().st_mtime_ns, tuple(data.var_names),
                              str(target), Path(path).parent.name == "D2")
            if match is not None:
                return match, ""
    _, inside = _contact(data.obsp["spatial_connectivities"], types)
    match = _profile(data, data.var_names, target, mask=inside)
    return match, "reference_in_situ" if match is not None else "no_usable_reference"


def _select(profile, ratio, detect):
    if profile is None:
        return {}
    idx, means, detection, names = profile
    source = means[1:].argmax(axis=0)
    keep = (means[0] < ratio * means[1:].max(axis=0)) & (detection < detect)
    return {str(names[t]): idx[keep & (source == t)] for t in np.unique(source[keep])}


def foreign(adata, path):
    """E3 interface. Return original integer column indices by dominant source."""
    return _select(_resolve(adata, path)[0], .01, .02)


def _slope(x, y):
    x = x - x.mean()
    denom = x @ x
    return float((x @ (y - y.mean())) / denom) if denom else np.nan


def _interval(values):
    finite = values[np.isfinite(values)]
    return np.quantile(finite, [.025, .975]) if len(finite) else (np.nan, np.nan)


def _bootstrap(x, y, draws, seed):
    """OLS slope intervals with a descriptive cell bootstrap.

    Collapsing identically valued count pairs gives the same bootstrap law as
    drawing cell indices with replacement. It reduces memory for sparse genes.
    """
    rng = np.random.default_rng(seed)
    pairs, freq = np.unique(np.column_stack([x, y]), axis=0, return_counts=True)
    if len(np.unique(pairs[:, 0])) < 2:
        return np.nan, np.nan
    u, v = pairs.T
    stats = np.column_stack([u, v, u * u, u * v])
    out = []
    batch = max(1, 1_000_000 // len(pairs))
    for i in range(0, draws, batch):
        w = rng.multinomial(len(x), freq / len(x), min(batch, draws - i))
        sx, sy, sx2, sxy = (w @ stats).T
        out.extend(_ratio(len(x)*sxy - sx*sy, len(x)*sx2 - sx*sx))
    return _interval(np.asarray(out))


def _describe(matrix, graph, eligible, contact, genes):
    y = np.asarray(matrix[:, genes].sum(axis=1, dtype=np.float64)).ravel()
    x = np.asarray(graph @ y).ravel()[eligible]
    tot = np.asarray(matrix.sum(axis=1, dtype=np.float64)).ravel()[eligible]
    y, h = y[eligible], contact[eligible]
    frac = _ratio(y, tot)
    ok = np.isfinite(frac) & np.isfinite(h)
    result = dict(eligible=len(y), typed_nonzero=ok.sum(), foreign_genes=len(genes),
                  foreign_share=y.sum() / tot.sum() if tot.sum() else np.nan,
                  slope=_slope(h[ok], frac[ok]) if ok.any() else np.nan,
                  effective_rho=_slope(x, y))
    return result, x, y, h[ok], frac[ok]


def _dose_curve(frame, draws, seed):
    """Cell-weighted means within contact bins, resampling whole sections."""
    rng = np.random.default_rng(seed)
    groups = ["platform", "segmentation", "bin"]
    for key, part in frame.groupby(groups):
        n = part.n_cells.to_numpy(float)
        total = part.foreign_fraction.to_numpy(float) * n
        low = high = np.nan
        if len(n) >= 2:
            w = rng.multinomial(len(n), np.full(len(n), 1 / len(n)), draws)
            low, high = _interval(w @ total / (w @ n))
        yield dict(zip(groups, key), sections=len(part), n_cells=int(n.sum()),
                   hetero_frac=np.average(part.hetero_frac, weights=n),
                   foreign_fraction=total.sum()/n.sum(), low=low, high=high)


def run(root: Path, config: dict, rows: list[dict]):
    """Summarise every admitted, typed section. Return evaluable released sections."""
    import anndata as ad

    out = root / "results/E2/tables"
    out.mkdir(parents=True, exist_ok=True)
    cfg = config["analysis"]
    draws = config["bootstrap_draws"]
    bins = config["e2"]["bins"]
    seed = config["seed"]
    ratio = cfg["foreign_ratio"]
    ratios = [ratio, *config["e2"]["mean_ratio_sensitivity"]]
    sections, sensitivity, markers, dose, arms = [], [], [], [], []
    for row in rows:
        if row["status"] not in ("admitted", "admitted_with_flags"):
            continue
        dataset = row["dataset"]
        if "no_celltypes" in row["flags"]:
            arms.append(dict(dataset=dataset, arm="foreign", status="skipped", reason="no_celltypes"))
            continue
        for path in sorted((root / "data/processed" / dataset).glob("*.h5ad")):
            data = ad.read_h5ad(path)
            key = dict(dataset=dataset, section_id=str(data.obs["section_id"].iloc[0]),
                       platform=str(data.uns["platform"]))
            profile, flag = _resolve(data, path)
            if profile is None:
                arms.append(dict(**key, arm="foreign", status="skipped", reason=flag))
                continue
            graph = csr_matrix(data.obsp["spatial_connectivities"], copy=True)
            graph.data[:] = 1
            eligible = data.obs["eligible"].to_numpy(bool)
            contact, _ = _contact(graph, _types(data))
            states = {"released": _counts(data)}
            if "nuclear" in data.layers:
                states["nuclear"] = data.layers["nuclear"]
            else:
                arms.append(dict(**key, arm="nuclear", status="skipped", reason="no_nuclear_counts"))
            for r in ratios:
                classes = _select(profile, r, cfg["foreign_detection"])
                if not classes:
                    arms.append(dict(**key, arm="foreign", ratio=r, status="skipped",
                                     reason="no_foreign_genes"))
                    continue
                genes = np.concatenate(list(classes.values()))
                for source, indices in classes.items():
                    markers.extend(dict(**key, ratio=r, source=source, gene=data.var_names[idx],
                                        col=idx, flags=flag) for idx in indices)
                for segmentation, matrix in states.items():
                    result, x, y, h, frac = _describe(matrix, graph, eligible, contact, genes)
                    record = dict(**key, segmentation=segmentation, ratio=r, flags=flag, **result)
                    sensitivity.append(record)
                    if r != ratio:
                        continue
                    rng_seed = seed + len(sections)
                    low, high = _bootstrap(x, y, draws, rng_seed)
                    sections.append(dict(**record, rho_low=low, rho_high=high, seed=rng_seed))
                    bin_id = np.minimum((h * bins).astype(int), bins - 1)
                    for b in np.unique(bin_id):
                        select = bin_id == b
                        dose.append(dict(**key, segmentation=segmentation, bin=b,
                                         n_cells=select.sum(), hetero_frac=h[select].mean(),
                                         foreign_fraction=frac[select].mean()))
    for arm, reason in [("RCTD", "R unavailable"), ("cellAdmix", "R unavailable"),
                        ("ProSeg", "outside permitted install list"),
                        ("Mitchel marker overlap", "dataset-specific lists unavailable")]:
        arms.append(dict(dataset="all", arm=arm, status="skipped", reason=reason))
    common = ["dataset", "section_id", "platform", "segmentation", "ratio", "flags",
              "eligible", "typed_nonzero", "foreign_genes", "foreign_share", "slope", "effective_rho"]
    def save(name, records, columns):
        df = pd.DataFrame(records, columns=columns)
        df.to_csv(out / f"{name}.tsv", sep="\t", index=False)
        return df

    save("spillover", sections, common + ["rho_low", "rho_high", "seed"])
    save("sensitivity", sensitivity, common)
    save("foreign_genes", markers, common[:3] + ["ratio", "source", "gene", "col", "flags"])
    save("arms", arms, common[:3] + ["arm", "ratio", "status", "reason"])
    curve = save("dose_by_section", dose, common[:4] + ["bin", "n_cells", "hetero_frac", "foreign_fraction"])
    save("dose", _dose_curve(curve, draws, seed),
         common[2:4] + ["bin", "sections", "n_cells", "hetero_frac", "foreign_fraction", "low", "high"])
    return int(sum(s["segmentation"] == "released" and np.isfinite(s["slope"])
                   and np.isfinite(s["effective_rho"]) for s in sections))


def figure(root):
    """Draw only panels for which evidence exists. Return None if all are missing."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    tables = root / "results/E2/tables"
    panels = {}
    source = root / "results/E1/tables/clone_geometry.parquet"
    if source.is_file():
        real = pd.read_parquet(source)
        real = real[real.primary.eq(True) & (real.n_cells >= 25)]
        if len(real):
            parts = [real[["dataset", "same_clone_frac", "section_id"]].copy()]
            parts[0]["unit"] = "sections"
            toy_path = root / "results/E0/tables/geometry.parquet"
            if toy_path.is_file():
                toy = pd.read_parquet(toy_path)
                parts.append(pd.DataFrame(dict(dataset="Toy " + toy.generator,
                                               same_clone_frac=toy.same_clone_frac,
                                               section_id=toy.arch + "_" + toy.tissue.astype(str),
                                               unit="tissues")))
            panels["a"] = pd.concat(parts, ignore_index=True).dropna(subset=["same_clone_frac"])
    for key, filename, metric in [("b", "dose", "foreign_fraction"), ("c", "spillover", "effective_rho")]:
        path = tables / (filename + ".tsv")
        if path.is_file():
            frame = pd.read_csv(path, sep="\t").dropna(subset=[metric])
            if len(frame):
                panels[key] = frame
    panels = {k: v for k, v in panels.items() if len(v)}
    if not panels:
        return None
    tables.mkdir(parents=True, exist_ok=True)
    figdir = tables.parent / "figures"
    figdir.mkdir(exist_ok=True)
    rows = len(panels.get("c", []))
    fig = Figure(figsize=(10, 4.4 * len(panels) + .21 * max(rows - 10, 0)), layout="constrained")
    axes = fig.subplots(len(panels), 1, squeeze=False, height_ratios=[
        max(4.4, .21 * rows + 2.3) if k == "c" else 4.4 for k in panels
    ])[:, 0]
    fig.suptitle("Local clustering and foreign expression", fontsize=17, weight="bold")
    for ax, (panel, data) in zip(axes, panels.items()):
        ax.spines[["top", "right"]].set_visible(False)
        if panel == "a":
            groups = list(data.groupby("dataset"))
            labels = []
            for i, (name, group) in enumerate(groups):
                x = group.same_clone_frac
                labels.append(f"{name} · {len(x):,} clones\n{group.section_id.nunique()} {group.unit.iloc[0]}")
                if x.nunique() > 1:
                    artist = ax.violinplot(x, positions=[i], showextrema=False, widths=.8)
                    artist["bodies"][0].set_facecolor("#176595")
                    artist["bodies"][0].set_alpha(.5)
                ax.hlines(x.median(), i - .25, i + .25, color="#183344", lw=2.5)
            ax.set(xticks=range(len(labels)), xticklabels=labels, ylim=(0, 1),
                   ylabel="Same-clone neighbour fraction")
            ax.set_title("a    Clones with at least 25 cells · bars show medians", loc="left")
        elif panel == "b":
            for i, ((platform, state), part) in enumerate(data.groupby(["platform", "segmentation"])):
                lo, hi = part.sections.min(), part.sections.max()
                n = str(lo) if lo == hi else f"{lo}–{hi}"
                line, = ax.plot(part.hetero_frac, part.foreign_fraction, marker="os^DvP"[i % 6],
                                ls="-" if state == "released" else "--",
                                label=f"{platform} {state} · {n} sections per bin")
                ax.fill_between(part.hetero_frac, part.low, part.high, alpha=.12, color=line.get_color())
            ax.set(xlim=(0, 1), xlabel="Fraction of typed neighbours of another type",
                   ylabel="Mean foreign fraction per cell")
            ax.yaxis.set_major_formatter(PercentFormatter(1))
            ax.set_title("b    Contact gradient · 95% section bootstrap bands where estimable", loc="left")
            ax.legend(frameon=False, loc="best", fontsize=9)
        else:
            data = data.sort_values(["dataset", "section_id", "segmentation"])
            ax.axvline(0, color="#8f999f", lw=1, ls="--")
            labels = []
            for i, row in enumerate(data.itertuples()):
                labels.append(f"{row.dataset} · {row.section_id} · {row.segmentation} · {row.eligible:,} cells")
                colour = "#176595" if row.segmentation == "released" else "#725187"
                ax.hlines(i, row.rho_low, row.rho_high, color=colour, lw=1.5)
                ax.plot(row.effective_rho, i, marker="o" if row.segmentation == "released" else "s", color=colour)
            ax.set(yticks=range(len(labels)), yticklabels=labels, xlabel="Slope on adjacent foreign counts")
            ax.set_title("c    Effective ρ · descriptive 95% cell bootstrap intervals", loc="left")
            ax.tick_params(axis="y", labelsize=8)
            ax.invert_yaxis()
    pd.concat([frame.assign(panel=key) for key, frame in panels.items()],
              ignore_index=True).to_csv(tables / "Fig2.tsv", sep="\t", index=False)
    destination = figdir / "Fig2.png"
    fig.savefig(destination, dpi=220)
    return destination
