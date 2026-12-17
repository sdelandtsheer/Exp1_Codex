"""Reproduce the G2 marker endpoints and evaluate the frozen revision plan.

Run with python -m spaceclones.revisit_scores from the project environment.
Only results/revision/scores is written. Outputs are descriptive, with no
feedback into the archived instrument decisions, gates or mask generation.
"""
from __future__ import annotations

from dataclasses import dataclass
import gc
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import yaml

from . import spill, tests
from .benchmark import key
from .clones import Sampler


ROOT = Path(__file__).resolve().parents[2]
SECTION = ["platform", "dataset", "section_id"]
GROUP = ["policy", "platform", "generator", "endpoint"]
GEOMETRIES = ["transplant", "scattered"]
CALLS = ["reject", "strict", "lower"]
THIN_DRAWS = 20


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _verify_counts(raw, nuclear=None):
    for matrix in (raw, nuclear):
        if matrix is None:
            continue
        x = matrix.data
        if not np.isfinite(x).all() or (x < 0).any() or (
                not np.issubdtype(x.dtype, np.integer) and not np.equal(x, np.floor(x)).all()):
            raise ValueError("Counts must be finite nonnegative integers")
    if nuclear is not None and (raw.shape != nuclear.shape or (nuclear > raw).nnz):
        raise ValueError("Nuclear counts must be nested within released counts at every cell and gene")


def _thin(scores, depth, target, seed):
    """Draw exact joint totals for disjoint sources, treating other RNA as residual.

    Sequential univariate hypergeometrics conditional on earlier source
    counts give the multivariate law. Vectorization is over cells only.
    """
    rng = np.random.default_rng(seed)
    remaining = np.asarray(depth, np.int64).copy()
    take = np.asarray(target, np.int64).copy()
    x = np.asarray(scores, np.int64)
    if (x < 0).any() or (x.sum(1) > remaining).any() or (take < 0).any() or (take > remaining).any():
        raise ValueError("Invalid released categories or target depth")
    out = np.zeros_like(x)
    for j, available in enumerate(x.T):
        active = (take > 0) & (available > 0)
        out[active, j] = rng.hypergeometric(available[active], (remaining - available)[active], take[active])
        take -= out[:, j]
        remaining -= available
    if (take < 0).any() or (take > remaining).any():
        raise AssertionError("Invalid residual count after thinning")
    return out


def _overlap(indices, n):
    """Count repeated memberships independently of member order and clone ID."""
    m, size = indices.shape
    ordered = np.sort(indices, axis=1)
    if (indices < 0).any() or (indices >= n).any() or (np.diff(ordered, axis=1) == 0).any():
        raise ValueError("Invalid or repeated member inside a mask")
    counts = np.bincount(indices.ravel(), minlength=n)
    pair_total = (counts * (counts - 1)).sum() // 2
    pairs = m * (m - 1) // 2
    return dict(masks=m, eligible=n, duplicate_sets=m - len(np.unique(ordered, axis=0)),
                distinct_cells=int((counts > 0).sum()), reused_cells=int((counts > 1).sum()),
                maximum_uses=int(counts.max()), pairs=pairs, shared_members=int(pair_total),
                mean_fraction_shared=pair_total / (size * pairs) if pairs else np.nan)


def _sum_columns(x, groups):
    return np.column_stack([np.asarray(x[:, cols].sum(1)).ravel() for cols in groups])


def _fractions(scores, depth):
    return np.divide(scores, depth[:, None], out=np.zeros_like(scores, dtype=float),
                     where=depth[:, None] > 0)


@dataclass
class Panel:
    sampler: Sampler
    names: list
    counts: np.ndarray
    groups: list
    genes: sparse.csr_matrix
    gene_groups: list
    kept: np.ndarray
    depth: np.ndarray
    nuclear: np.ndarray | None
    nuclear_depth: np.ndarray | None
    nuclear_genes: sparse.csr_matrix | None


def _panel(path, config):
    import anndata as ad

    a = ad.read_h5ad(path)
    s = Sampler(a, a.obs.eligible.to_numpy(bool))
    markers = {name: np.asarray(idx, int) for name, idx in spill.foreign(a, path).items() if len(idx)}
    if not markers:
        raise ValueError(f"No sources in a selected G2 section {path.stem}")
    raw = sparse.csr_matrix(a.layers.get("counts", a.X))
    nuclear = sparse.csr_matrix(a.layers["nuclear"]) if "nuclear" in a.layers else None
    _verify_counts(raw, nuclear)
    genes = np.concatenate(list(markers.values()))
    if len(genes) != len(np.unique(genes)):
        raise ValueError("Overlapping source gene sets")
    depth = np.asarray(raw.sum(1, dtype=np.int64)).ravel()[s.ids]
    block = raw[:, genes][s.ids].astype(np.float64)
    parts = np.cumsum([0, *[len(v) for v in markers.values()]])
    groups = [np.arange(i, j) for i, j in zip(parts[:-1], parts[1:])]
    scores = _sum_columns(block, groups).astype(np.int64)
    # Match the released-count individual filter, even for the nuclear arm.
    detected = np.asarray((block > 0).sum(0)).ravel()
    var = np.asarray(block.power(2).sum(0)).ravel() / s.n - np.asarray(block.sum(0)).ravel() ** 2 / s.n**2
    selected = (detected >= config["analysis"]["min_nonzero_eligible"]) & (var > 1e-10)
    position = selected.cumsum() - 1
    gene_groups = [position[ix[selected[ix]]] for ix in groups]
    kept = np.array([j for j, ix in enumerate(gene_groups) if len(ix)], dtype=int)
    if not len(kept):
        raise ValueError("No individually testable marker in a selected section")
    nuclear_scores = nuclear_depth = nuclear_genes = None
    if nuclear is not None:
        nuclear_depth = np.asarray(nuclear.sum(1, dtype=np.int64)).ravel()[s.ids]
        sub = nuclear[:, genes][s.ids]
        nuclear_scores = _sum_columns(sub, groups).astype(np.int64)
        nuclear_genes = sub[:, selected]
    return Panel(s, list(markers), scores, groups, block[:, selected], gene_groups,
                 kept, depth, nuclear_scores, nuclear_depth, nuclear_genes)


class Comparison:
    """E3 tests on fixed masks. All sums use eligible-cell positions."""

    def __init__(self, indices, total, reference=None):
        self.n = indices.shape[1]
        self.observed = tests.membership(indices, total)
        self.reference = None if reference is None else tests.membership(reference, total)

    def evaluate(self, features, method):
        block = sparse.csr_matrix(features, dtype=np.float64)
        obs = tests.dense(self.observed @ block)
        if method == "T1":
            p = tests.sparse_rank(block, self.observed, self.n)
        elif method == "T2" and self.reference is not None:
            p = tests.mc(obs, tests.dense(self.reference @ block))
        else:
            raise ValueError("Missing or unsupported reference test")
        # The complement mean gives the same direction as the population mean.
        lower = obs / self.n < np.asarray(block.sum(0)).ravel() / block.shape[0]
        return np.stack((p <= .05, p <= .01, (p <= .05) & lower), axis=-1)


def _source_mean(calls, groups):
    """Each nonempty source has one vote, regardless of its marker count."""
    return np.stack([calls[:, ix].mean(axis=1) for ix in groups if len(ix)], axis=1)


def _rates(calls):
    tests_count = calls.shape[0] * calls.shape[1]
    rejected, strict, lower = calls.sum(axis=(0, 1))
    return dict(masks=calls.shape[0], features=calls.shape[1], tests=tests_count,
                reject=rejected, strict=strict, lower=lower, rate=rejected / tests_count,
                lower_rate=lower / tests_count, lower_share=lower / rejected if rejected else np.nan)


def _archive(calls, frame, clone_ids, seed):
    """Check every placement individually, including sign and the strict tail."""
    tab = frame.sort_values("clone")
    if (not np.array_equal(tab.clone.to_numpy(), clone_ids) or not (tab.seed == seed).all()
            or not (tab.genes == calls.shape[1]).all()
            or not np.array_equal(calls.sum(axis=1), tab[CALLS].to_numpy())):
        raise ValueError("Archived counts disagree at one or more masks")
    return dict(**_rates(calls), mismatches=0)


def _exact(gate):
    if gate["generator"] != "transplant":
        raise ValueError("This revision was designed for transferred shapes")
    rows = []
    for item in gate["inputs"]["platforms"]:
        if item["state"] != "released":
            continue
        if item["gene_class"] != "score":
            raise ValueError("Primary class changed since the revision plan")
        for stratum in item["exact_strata"]:
            rows.append(dict(platform=item["platform"], **stratum))
    strata = pd.DataFrame(rows)
    if (strata["size"] < 100).any() or strata.duplicated(SECTION + ["size"]).any():
        raise ValueError("G2 does not have unique section-size assignments")
    return strata


def _instrument(info, panel, screen, section_seed, test, draws):
    seed = key(section_seed, "instrument")
    if not (screen.seed == seed).all():
        raise ValueError("Different instrument seed")
    bank_seed = key(seed, "bank")
    sample = panel.sampler
    comparison = Comparison(sample.draw(100, 200, seed), sample.n, sample.draw(100, draws, bank_seed))
    rows = []
    for method in ["T1", "T2"]:
        existing = screen.loc[screen.test == method].iloc[0]
        vals = _rates(comparison.evaluate(panel.counts, method))
        rows.append(dict(**info, test=method, selected=method == test, size=100,
                         instrument_rate=existing.rate, admitted=bool(existing.passed),
                         score_in_band=.03 <= vals["rate"] <= .07,
                         mask_seed=seed, reference_seed=bank_seed, **vals))
    return rows


def _metadata(info, path, panel, tables, section_seed):
    nuclear = panel.nuclear is not None
    tables["libraries"].append(dict(
        **info, eligible=len(panel.depth), released_total=int(panel.depth.sum()),
        empty_released=int((panel.depth == 0).sum()), excluded=0, nuclear_available=nuclear,
        nested=True if nuclear else None,
        nuclear_total=int(panel.nuclear_depth.sum()) if nuclear else None,
        empty_nuclear=int((panel.nuclear_depth == 0).sum()) if nuclear else None,
        sources=len(panel.names), retained_sources=len(panel.kept),
        markers=sum(map(len, panel.groups)), retained_markers=panel.genes.shape[1],
        section_seed=section_seed, sha256=_sha(path)))
    for j, source in enumerate(panel.names):
        counts = len(panel.groups[j])
        retained = len(panel.gene_groups[j])
        tables["sources"].append(dict(**info, source=source, markers=counts, retained=retained,
                                      lost=counts - retained, matched=retained > 0,
                                      detected_cells=int((panel.counts[:, j] > 0).sum())))


def _verified(info, panel, sizes, masks, metrics, screen, section_seed, config, tables):
    """Reconstruct released and nuclear endpoints before testing alternatives."""
    data = {"released": {"score": panel.counts, "foreign": panel.genes}}
    if panel.nuclear is not None:
        data["nuclear"] = {"score": panel.nuclear, "foreign": panel.nuclear_genes}
    verified = []
    methods = set(screen.loc[screen.passed & screen.test.isin(["T1", "T2"]), "test"])
    for n, preferred in zip(sizes["size"], sizes.test):
        n = int(n)
        if preferred != max(methods):
            raise ValueError(f"Different method from independent instrument record in {info}")
        seed = key(section_seed, "reference", n, False)
        bank = panel.sampler.draw(n, config["mc_draws"], seed) if preferred == "T2" else None
        for generator in GEOMETRIES:
            sample = masks[(masks.generator == generator) & (masks["size"] == n)].sort_values("clone")
            if sample.empty or not (sample.seed == seed).all() or sample.clone.duplicated().any():
                raise ValueError(f"Missing masks, duplicate IDs or changed bank for {info}")
            indices = np.stack(sample.indices.to_list())
            if indices.shape[1] != n:
                raise ValueError("Mask length does not match the requested size")
            ids = dict(**info, size=n, generator=generator, reference_seed=seed,
                       mask_seed=key(section_seed, "grid", n, generator))
            tables["overlap"].append(dict(**ids, **_overlap(indices, panel.sampler.n)))
            comparison = Comparison(indices, panel.sampler.n, bank)
            for test in sorted({preferred} | (methods & {"T1"})):
                part = metrics[(metrics.generator == generator) & (metrics["size"] == n) &
                               (metrics.test == test)]
                entries = {}
                for state, endpoints in data.items():
                    for endpoint, matrix in endpoints.items():
                        frame = part[(part.state == state) & (part.gene_class == endpoint)]
                        calls = comparison.evaluate(matrix, test)
                        audit = _archive(calls, frame, sample.clone.to_numpy(), seed)
                        entries[state, endpoint] = calls
                        tables["verification"].append(dict(**ids, test=test, preferred=test == preferred,
                                                           state=state, endpoint=endpoint, **audit))
                policies = (["primary"] if test == preferred else []) + (["all_t1"] if test == "T1" else [])
                verified.append((dict(**ids, test=test), comparison, entries, policies))
    return verified


def _section(info, root, sizes, masks, metrics, screen, config, tables):
    path = root / "data/processed" / info["dataset"] / (info["section_id"] + ".h5ad")
    panel = _panel(path, config)
    seed = key(config["seed"], info["dataset"], info["section_id"])
    _metadata(info, path, panel, tables, seed)
    verified = _verified(info, panel, sizes, masks, metrics, screen, seed, config, tables)
    tables["instrument"].extend(_instrument(info, panel, screen, seed, sizes.test.iloc[0], config["mc_draws"]))
    print(info["dataset"], info["section_id"], "verified", len(verified), "comparisons", flush=True)

    fractions = _fractions(panel.counts, panel.depth)
    selected = _sum_columns(panel.genes, [panel.gene_groups[j] for j in panel.kept])
    all_names = panel.names
    retained = [all_names[j] for j in panel.kept]
    thinned = []
    if panel.nuclear is not None:
        for k in range(THIN_DRAWS):
            thin_seed = key(seed, "R2", "nuclear_depth", k)
            thinned.append((thin_seed, _thin(panel.counts, panel.depth, panel.nuclear_depth, thin_seed)))

    for ids, comparison, entries, policies in verified:
        method = ids["test"]
        full = entries["released", "score"]
        genes = entries["released", "foreign"]
        outcomes = {
            "raw": (full, all_names),
            "fraction": (comparison.evaluate(fractions, method), all_names),
            "library": (comparison.evaluate(panel.depth[:, None], method), ["all"]),
            "full_matched": (full[:, panel.kept], retained),
            "screened": (comparison.evaluate(selected, method), retained),
            "individual": (genes, None),
            "individual_by_source": (_source_mean(genes, panel.gene_groups), retained),
        }
        if thinned:
            nuclear = entries["nuclear", "score"]
            outcomes["nuclear"] = nuclear, all_names
            average = np.zeros_like(full, dtype=float)
            for k, (thin_seed, sample) in enumerate(thinned):
                draw = comparison.evaluate(sample, method)
                average += draw
                for policy in policies:
                    tables["depth_draws"].append(dict(
                        **ids, policy=policy, replicate=k, seed=thin_seed, **_rates(draw),
                        raw_rate=full[:, :, 0].mean(), nuclear_rate=nuclear[:, :, 0].mean()))
            outcomes["thinned"] = average / len(thinned), all_names
        for endpoint, (calls, names) in outcomes.items():
            for policy in policies:
                tables["strata"].append(dict(**ids, policy=policy, endpoint=endpoint, **_rates(calls)))
            # Source-level utilities use the original method only. The gene
            # endpoint is reported by source before equal-source averaging.
            if "primary" not in policies:
                continue
            if names is None:
                for j in panel.kept:
                    tables["source_rates"].append(dict(**ids, endpoint=endpoint, source=all_names[j],
                                                       **_rates(genes[:, panel.gene_groups[j]])))
            else:
                for j, source in enumerate(names):
                    tables["source_rates"].append(dict(**ids, endpoint=endpoint, source=source,
                                                       **_rates(calls[:, j:j+1])))


def _audit_gate(gate, verification, fpr):
    exact = verification[(verification.generator == "transplant") & verification.preferred].copy()
    audit = []
    for item in gate["inputs"]["platforms"]:
        for candidate in item["candidates"]:
            endpoint = candidate["gene_class"]
            data = exact[(exact.endpoint == endpoint) & (exact.platform == item["platform"])
                         & (exact.state == item["state"])]
            fields = ["dataset", "section_id", "size", "test"]
            wanted = pd.DataFrame(candidate["exact_strata"])[fields]
            if (len(data.merge(wanted, on=fields, validate="one_to_one")) != len(data)
                    or len(data) != len(wanted) or data.tests.sum() != candidate["tests"]
                    or data.reject.sum() != candidate["rejections"]):
                raise ValueError("Mismatch with G2 exact strata or original count totals")
            broad = fpr.iloc[candidate["fpr_rows"]]
            audit.append(dict(platform=item["platform"], state=item["state"], endpoint=endpoint,
                              selected=endpoint == item["gene_class"], strata=len(data),
                              masks=data.masks.sum(), tests=data.tests.sum(), reject=data.reject.sum(),
                              rate=data.reject.sum() / data.tests.sum(), gate_rate=candidate["rate"],
                              broad_tests=broad.tests.sum(), broad_reject=broad.positives.sum()))
    return exact, pd.DataFrame(audit)


def _coverage(schedule, overlap):
    """Keep structural failures and unmatched scattered groups visible."""
    keys = SECTION + ["size", "generator"]
    selected = schedule.merge(overlap[SECTION].drop_duplicates(), on=SECTION, validate="many_to_one")
    selected = selected[selected.generator.isin(GEOMETRIES) & (selected["size"] >= 100)]
    data = selected.merge(overlap[keys + ["masks"]], how="outer", on=keys, validate="one_to_one")
    data["included"] = data.masks.notna()
    data["masks"] = data.masks.fillna(0).astype(int)
    if data.planned.isna().any() or ((data.masks != data.placed) & data.included).any():
        raise ValueError("Selected masks differ from E3 placement coverage")
    data["failed"] = data.planned - data.placed
    data["unmatched"] = data.placed - data.masks
    return data


def _interval(values, seed, draws):
    """Conditional section bootstrap. Two sections get direct omissions only."""
    x = np.asarray(values, float)
    if len(x) < 3:
        return dict(low=np.nan, high=np.nan, seed=None)
    simulations = np.random.default_rng(seed).choice(x, (draws, len(x))).mean(axis=1)
    lo, hi = np.quantile(simulations, [.025, .975])
    return dict(low=lo, high=hi, seed=seed)


def _summary(frame, config, level):
    keys = GROUP + (["dataset", "section_id"] if level == "section" else ["size"] if level == "size" else [])
    for fields, rows in frame.groupby(keys, observed=True):
        ids = dict(zip(keys, fields))
        units = rows.groupby(["dataset", "section_id"])[["rate", "lower_rate"]].mean()
        rate = units.rate.mean()
        lower = units.lower_rate.mean()
        seed = key(config["seed"], "R2", "sections", ids["platform"])
        yield dict(**ids, sections=len(units), strata=len(rows), masks=rows.masks.sum(),
                   tests=rows.tests.sum(), reject=rows.reject.sum(), lower=rows.lower.sum(),
                   rate=rate, lower_rate=lower, lower_share=lower / rate if rate else np.nan,
                   pooled_rate=rows.reject.sum() / rows.tests.sum(),
                   **_interval(units.rate, seed, config["bootstrap_draws"]))


def _omissions(section):
    for fields, rows in section.groupby(GROUP, observed=True):
        for item in rows.itertuples():
            other = rows.drop(index=item.Index)
            if other.empty:
                continue
            yield dict(**dict(zip(GROUP, fields)), omitted_dataset=item.dataset,
                       omitted_section=item.section_id, retained_sections=len(other),
                       masks=other.masks.sum(), rate=other.rate.mean(),
                       pooled_rate=other.reject.sum() / other.tests.sum())


def _contrasts(frame, config):
    """Compare only shared section-size strata, never independent label IDs."""
    comparisons = [("raw", "fraction"), ("full_matched", "screened"),
                   ("screened", "individual_by_source"), ("raw", "thinned"),
                   ("thinned", "nuclear"), ("raw", "nuclear")]
    for (policy, platform), group in frame.groupby(["policy", "platform"]):
        keys = ["dataset", "section_id", "size"]
        common = group.pivot(index=keys, columns=["generator", "endpoint"], values="rate")
        pairs = [(("transplant", ep), ("scattered", ep)) for ep in sorted(group.endpoint.unique())]
        pairs += [((gen, a), (gen, b)) for gen in GEOMETRIES for a, b in comparisons]
        for left, right in pairs:
            if left not in common or right not in common:
                continue
            cells = common[[left, right]].dropna()
            sections = cells.groupby(level=[0, 1]).mean()
            if sections.empty:
                continue
            delta = sections[left] - sections[right]
            seed = key(config["seed"], "R2", "sections", platform)
            yield dict(policy=policy, platform=platform, generator_a=left[0], endpoint_a=left[1],
                       generator_b=right[0], endpoint_b=right[1], sections=len(sections),
                       strata=len(cells), rate_a=sections[left].mean(), rate_b=sections[right].mean(),
                       difference=delta.mean(), **_interval(delta, seed, config["bootstrap_draws"]))


def _depth(draws):
    """Keep variability between thinnings separate from tissue uncertainty."""
    groups = ["policy", "platform", "generator"]
    cols = ["raw_rate", "rate", "nuclear_rate"]
    sections = draws.groupby(groups + ["dataset", "section_id", "replicate"])[cols].mean().reset_index()
    platform = sections.groupby(groups + ["replicate"])[cols].mean().reset_index()
    for scope, keys, data in [("section", groups + ["dataset", "section_id"], sections),
                              ("platform", groups, platform)]:
        for fields, rows in data.groupby(keys):
            low, high = rows.rate.quantile([.025, .975])
            yield dict(scope=scope, **dict(zip(keys, fields)), replicates=len(rows),
                       released=rows.raw_rate.mean(), thinned=rows.rate.mean(),
                       nuclear=rows.nuclear_rate.mean(), thinning_sd=rows.rate.std(ddof=1),
                       thinning_low=low, thinning_high=high)


def _load(root, config):
    base = root / "results/E3/tables"
    gate = _read(root / "results/gates/G2.json")
    strata = _exact(gate)
    admission = pd.read_csv(root / "results/admission.tsv", sep="\t", keep_default_na=False)
    keep = admission.status.str.startswith("admitted") & ~admission["flags"].str.contains("no_redistribution")
    if not set(strata.dataset).issubset(set(admission[keep].dataset)):
        raise ValueError("Selected section lacks admission or permits no redistribution")
    filters = [("generator", "in", GEOMETRIES), ("size", ">=", 100),
               ("section_id", "in", strata.section_id.unique().tolist())]
    masks = pd.read_parquet(base / "masks.parquet", filters=filters + [("state", "==", "released")])
    metrics = pd.read_parquet(base / "clone_metrics.parquet", filters=filters + [
        ("test", "in", ["T1", "T2"]), ("gene_class", "in", ["score", "foreign"])])
    screen = pd.read_csv(base / "instrument_check.tsv", sep="\t")
    tables = {name: [] for name in ("sources", "libraries", "instrument", "overlap", "verification",
                                     "depth_draws", "strata", "source_rates")}
    for fields, sizes in strata.groupby(SECTION, sort=False):
        info = dict(zip(SECTION, fields))
        def part(data):
            return data[(data.dataset == info["dataset"]) & (data.section_id == info["section_id"])
                        & (data.platform == info["platform"])]
        _section(info, root, sizes, part(masks), part(metrics), part(screen), config, tables)
        gc.collect()
    return gate, {name: pd.DataFrame(rows) for name, rows in tables.items()}


def _write(frame, path):
    partial = path.with_suffix(".partial")
    frame.to_csv(partial, sep="\t", index=False)
    partial.replace(path)


def run(root=ROOT):
    out = root / "results/revision/scores"
    out.mkdir(parents=True, exist_ok=True)
    config = yaml.safe_load((root / "config.yaml").read_text(encoding="utf-8"))
    if config["mc_draws"] != 199 or config["alpha"] != .05:
        raise ValueError("This revision requires the original simulation grid")
    gate, tables = _load(root, config)
    fpr = pd.read_parquet(root / "results/E3/tables/fpr.parquet")
    exact, audit = _audit_gate(gate, tables["verification"], fpr)
    tables.update(exact_strata=exact, gate_audit=audit)
    schedule = root / "results/E3/tables/placement_coverage.tsv"
    tables["coverage"] = _coverage(pd.read_csv(schedule, sep="\t"), tables["overlap"])
    rates = tables["strata"]
    for level in ("section", "size", "platform"):
        tables[level] = pd.DataFrame(_summary(rates, config, level))
    tables["omissions"] = pd.DataFrame(_omissions(tables["section"]))
    tables["contrasts"] = pd.DataFrame(_contrasts(rates, config))
    tables["depth"] = pd.DataFrame(_depth(tables["depth_draws"]))
    for name, frame in tables.items():
        _write(frame, out / f"{name}.tsv")
    inputs = [root / "config.yaml", root / "reports/revision/PLAN.md", schedule,
              root / "results/gates/G2.json", root / "results/admission.tsv"]
    inputs += [root / "results/E3/tables" / f for f in (
        "clone_metrics.parquet", "fpr.parquet", "masks.parquet", "instrument_check.tsv")]
    manifest = dict(seed=config["seed"], reference_draws=config["mc_draws"],
                    bootstrap_draws=config["bootstrap_draws"], thinnings_per_section=THIN_DRAWS,
                    inputs={p.relative_to(root).as_posix(): _sha(p) for p in inputs},
                    outputs={name: len(frame) for name, frame in tables.items()})
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(audit.to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
