"""Exploratory placement moments on the archived, released G2 score strata.

Run python -m spaceclones.revisit_selection after revisit_scores. No new masks,
source panels, model choices or gates. Tests are replayed before aggregation.
"""
from __future__ import annotations

from itertools import combinations, product
import gc
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import rankdata
import yaml

from .revisit_scores import _fractions, _panel, _sha, _write


ROOT = Path(__file__).resolve().parents[2]
SECTION = ["platform", "dataset", "section_id"]
STRATUM = SECTION + ["size", "generator", "test"]
GROUP = ["platform", "generator", "endpoint"]
ENDPOINTS = ("raw", "fraction", "library")
GENERATORS = ("transplant", "scattered")
CALLS = ["reject", "strict", "lower"]
MOMENTS = ["M", "V", "B"]
DIAGNOSTICS = ["library_ratio", "effective_fraction"]


def _weights(ix, eligible):
    """Empirical probability of a cell given a uniform placement, then member."""
    if ix.ndim != 2 or ix.dtype.kind not in "iu" or len(ix) < 2 or not 0 < ix.shape[1] < eligible:
        raise ValueError("Need at least two valid fixed-size masks")
    if (ix < 0).any() or (ix >= eligible).any() or (np.diff(np.sort(ix, axis=1), axis=1) == 0).any():
        raise ValueError("Unknown or repeated cell within a mask")
    return np.bincount(ix.ravel(), minlength=eligible) / ix.size


def _diagnostics(weights, depth):
    if depth.mean() <= 0 or len(weights) != len(depth) or not np.isclose(weights.sum(), 1):
        raise ValueError("Invalid inclusion weights or no eligible counts")
    return {"library_ratio": float((depth @ weights) / depth.mean()),
            "effective_fraction": float(1 / (len(weights) * (weights @ weights)))}


def _standardize(x, ix, method):
    """Standardize sums by the exact variance under sampling without replacement."""
    if method not in ("T1", "T2") or x.ndim != 2 or not np.isfinite(x).all():
        raise ValueError("Unexpected method or feature panel")
    n, k = len(x), ix.shape[1]
    score = rankdata(x, axis=0, method="average") if method == "T1" else x.astype(float)
    active = np.ptp(score, axis=0) > 0
    centered = score - score.mean(axis=0)
    sd = np.sqrt((k * (n - k) / n) * centered.var(axis=0, ddof=1))
    # NaN marks a constant feature, including constants with a nonzero mean.
    unit = np.divide(centered, sd, out=np.full_like(centered, np.nan), where=active)
    return unit[ix].sum(axis=1), unit


def _decisions(x, ix, method, z, bank=None):
    """Independent dense replay of the archived test. Count ties in both tails."""
    observed = x[ix].sum(axis=1, dtype=float)
    if method == "T1":
        p = 2 * ndtr(-np.abs(np.nan_to_num(z, nan=0.0)))
    elif method == "T2" and bank is not None:
        reference = x[bank].sum(axis=1, dtype=float)
        lo = 1 + np.sum(reference[:, None] <= observed[None, :], axis=0)
        hi = 1 + np.sum(reference[:, None] >= observed[None, :], axis=0)
        p = np.minimum(1, 2 * np.minimum(lo, hi) / (len(bank) + 1))
    else:
        raise ValueError("Missing empirical draws or unknown method")
    lower = observed / ix.shape[1] < x.mean(axis=0)
    return np.stack((p <= .05, p <= .01, (p <= .05) & lower), axis=2)


def _moments(z):
    """Per-feature estimate of second moment, variance and signed correction."""
    if z.ndim != 2 or len(z) < 2 or not np.isfinite(z).all():
        raise ValueError("Use finite, nonconstant scores on at least two placements")
    m = np.mean(z * z, axis=0)
    v = np.var(z, axis=0, ddof=1)
    b = m - v
    # Direct mean pair product from the off-diagonal entries of z z^T.
    pair = (z.sum(axis=0)**2 - (z*z).sum(axis=0)) / (len(z) * (len(z)-1))
    np.testing.assert_allclose(b, pair, atol=1e-11, rtol=1e-11)
    return np.column_stack((m, v, b))


def _enumerate():
    """Two cells from four. All triples of independent masks, including repeats."""
    x = np.array([[0.], [0.], [1.], [5.]])
    masks = np.array(list(combinations(range(len(x)), 2)))
    triples = np.array(list(product(range(len(masks)), repeat=3)))
    rows = []
    for method in ("T1", "T2"):
        z, _ = _standardize(x, masks, method)
        samples = z[triples]
        simulated = np.array([_moments(group)[0] for group in samples])
        pairs = np.array([np.mean([a*b for i, a in enumerate(group[:, 0])
                                   for j, b in enumerate(group[:, 0]) if i != j])
                          for group in samples])
        np.testing.assert_allclose(simulated[:, 2], pairs, atol=1e-12)
        mean = simulated.mean(axis=0)
        np.testing.assert_allclose(mean, [1, 1, 0], atol=1e-12)
        rows.append(dict(test=method, cells=len(x), size=2, masks=len(masks),
                         independent_triples=len(triples), **dict(zip(MOMENTS, mean)),
                         maximum_pair_error=float(np.max(abs(pairs - simulated[:, 2])))))
    return pd.DataFrame(rows)


def _archive(calls, frame, sample):
    """Match the original E3 released score counts mask by mask."""
    archived = frame.sort_values("clone")
    if (not np.array_equal(sample.clone, archived.clone) or sample.clone.duplicated().any()
            or not np.array_equal(sample.seed, archived.seed)
            or not archived.genes.eq(calls.shape[1]).all()
            or not np.array_equal(calls.sum(axis=1), archived[CALLS].to_numpy())):
        raise ValueError("Released count, tail or direction differs from E3")


def _read_inputs(root):
    base = root / "results/revision/scores"
    def read(name):
        return pd.read_csv(base / (name + ".tsv"), sep="\t")
    exact = read("exact_strata")
    exact = exact[exact.preferred & exact.state.eq("released") & exact.endpoint.eq("score")]
    if (len(exact) != 14 or exact.duplicated(SECTION + ["size"]).any()
            or not exact.generator.eq("transplant").all() or not exact.mismatches.eq(0).all()):
        raise ValueError("This plan requires the original 14 released strata")
    adm = pd.read_csv(root / "results/admission.tsv", sep="\t", keep_default_na=False)
    admitted = adm.status.str.startswith("admitted") & ~adm["flags"].str.contains("no_redistribution")
    if not set(exact.dataset).issubset(set(adm[admitted].dataset)):
        raise ValueError("Missing admission for a contributing section")
    filters = [("generator", "in", list(GENERATORS)), ("state", "==", "released"),
               ("size", "in", exact["size"].unique().tolist()),
               ("section_id", "in", exact.section_id.unique().tolist())]
    e3 = root / "results/E3/tables"
    masks = pd.read_parquet(e3 / "masks.parquet", filters=filters)
    counts = pd.read_parquet(e3 / "clone_metrics.parquet",
                             filters=filters + [("gene_class", "==", "score"), ("test", "in", ["T1", "T2"])])
    select = exact[SECTION + ["size", "test"]]
    masks = masks.merge(select, on=SECTION + ["size"], validate="many_to_one")
    counts = counts.merge(select, on=SECTION + ["size", "test"], validate="many_to_one")
    return exact, masks, counts, read("libraries"), read("source_rates"), read("platform")


def _replay(root, config, exact, masks, counts, libraries):
    """Reconstruct the outcomes before interpreting standardized differences."""
    audit, measurements = [], []
    archived = {key: part for key, part in counts.groupby(STRATUM)}
    for section, sub in masks.groupby(SECTION):
        _, dataset, name = section
        path = root / "data/processed" / dataset / (name + ".h5ad")
        known = libraries.set_index(SECTION).loc[section]
        if _sha(path) != known.sha256:
            raise ValueError(f"Different processed section {name}")
        panel = _panel(path, config)
        if panel.sampler.n != known.eligible or panel.depth.sum() != known.released_total:
            raise ValueError(f"Different eligible library for {name}")
        arrays = (panel.counts, _fractions(panel.counts, panel.depth), panel.depth[:, None])
        for key, unsorted in sub.groupby(STRATUM):
            ids = dict(zip(STRATUM, key))
            sample = unsorted.sort_values("clone")
            seed = exact.set_index(SECTION + ["size"]).loc[key[:4], "reference_seed"]
            if not sample.seed.eq(seed).all():
                raise ValueError("Reference seed changed")
            ix = np.stack(sample.indices.to_list())
            if ix.shape[1] != ids["size"]:
                raise ValueError("Unexpected mask size")
            weights = _weights(ix, panel.sampler.n)
            test = ids["test"]
            bank = panel.sampler.draw(ids["size"], config["mc_draws"], int(seed)) if test == "T2" else None
            for endpoint, x in zip(ENDPOINTS, arrays, strict=True):
                names = ["all"] if endpoint == "library" else panel.names
                z, unit = _standardize(x, ix, test)
                calls = _decisions(x, ix, test, z, bank)
                if endpoint == "raw":
                    _archive(calls, archived[key], sample)
                # Inclusion-weighted mean independently reconstructs the z centre.
                weighted = ix.shape[1] * (weights @ unit)
                np.testing.assert_allclose(weighted, z.mean(axis=0), rtol=1e-10, atol=1e-10)
                for j, source in enumerate(names):
                    audit.append(dict(**ids, endpoint=endpoint, source=source, reference_seed=seed,
                                      masks=len(ix), **dict(zip(CALLS, calls[:, j].sum(axis=0)))))
                measurements.append((dict(**ids, endpoint=endpoint, masks=len(ix),
                                          eligible=panel.sampler.n, **_diagnostics(weights, panel.depth)),
                                     names, z))
        del panel, arrays
        gc.collect()
    return pd.DataFrame(audit), measurements


def _verify(observed, exact, source_rates, platform):
    """Verify all 3 endpoints against the prior source and platform tables."""
    keys = STRATUM + ["endpoint", "source", "reference_seed"]
    compare = source_rates[source_rates.endpoint.isin(ENDPOINTS)]
    merged = observed.merge(compare[keys + ["masks", *CALLS]], on=keys, how="outer",
                            validate="one_to_one", suffixes=("", "_archive"))
    for field in ("masks", *CALLS):
        if not merged[field].eq(merged[field + "_archive"]).all():
            invalid = merged.loc[merged[field].ne(merged[field + "_archive"]), keys]
            raise ValueError(f"Disagreement in {field} at {invalid.head().to_dict('records')}")
    raw = observed[observed.generator.eq("transplant") & observed.endpoint.eq("raw")]
    totals = raw.groupby(STRATUM)[CALLS].sum().sort_index()
    pd.testing.assert_frame_equal(totals, exact.set_index(STRATUM)[CALLS].sort_index(),
                                  check_dtype=False)
    check = observed.groupby(GROUP).agg(tests=("masks", "sum"), reject=("reject", "sum"),
                                        lower=("lower", "sum")).sort_index()
    expected = platform[platform.policy.eq("primary") & platform.endpoint.isin(ENDPOINTS)]
    pd.testing.assert_frame_equal(check, expected.set_index(GROUP)[check.columns].sort_index(),
                                  check_dtype=False)
    return check.reset_index()


def _sources(measurements):
    for ids, names, z in measurements:
        active = np.isfinite(z).all(axis=0)
        if not (active | np.isnan(z).all(axis=0)).all():
            raise ValueError("A feature has only partly defined moments")
        terms = np.full((len(names), 3), np.nan)
        terms[active] = _moments(z[:, active])
        for j, name in enumerate(names):
            yield dict(**ids, source=name, status="valid" if active[j] else "constant",
                       mean_z=z[:, j].mean(), **dict(zip(MOMENTS, terms[j])))


def _aggregate(source):
    """One vote per valid source, then per size, then per section."""
    frame = source.assign(valid_sources=source.status.eq("valid"),
                          constant_sources=source.status.eq("constant"))
    keys = STRATUM + ["endpoint"]
    shared = {"masks": "first", "eligible": "first", **dict.fromkeys(DIAGNOSTICS, "first")}
    terms = dict.fromkeys(["mean_z", *MOMENTS], "mean")
    counts = {"valid_sources": "sum", "constant_sources": "sum"}
    strata = frame.groupby(keys, as_index=False).agg({**shared, **terms, **counts})
    strata["strata"] = 1
    strata["valid_strata"] = strata.valid_sources.gt(0).astype(int)
    agg = {**terms, **dict.fromkeys(DIAGNOSTICS, "mean"), **counts, "masks": "sum",
           "strata": "sum", "valid_strata": "sum"}
    section = strata.groupby(SECTION + ["generator", "endpoint"], as_index=False).agg(agg)
    section["sections"] = 1
    platform = section.groupby(GROUP, as_index=False).agg({**agg, "sections": "sum"})
    for group in (strata, section, platform):
        np.testing.assert_allclose(group.M, group.B + group.V, atol=1e-10)
    return strata, section, platform


def run(root=ROOT):
    out = root / "results/revision/selection"
    out.mkdir(parents=True, exist_ok=True)
    cfg = yaml.safe_load((root / "config.yaml").read_text(encoding="utf-8"))
    if cfg["mc_draws"] != 199 or cfg["alpha"] != .05:
        raise ValueError("The score audit used 199 draws and a nominal 5 percent level")
    state = {"design_sha256": _sha(root / "reports/revision/selection_design.md"),
             "master_seed": cfg["seed"], "draws": cfg["mc_draws"], "alpha": cfg["alpha"],
             "post_hoc": True, "gate_change": False}
    def progress(step):
        state["step"] = step
        stage = out / "state.partial"
        stage.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
        stage.replace(out / "state.json")

    progress("enumeration")
    _write(_enumerate(), out / "enumeration.tsv")
    progress("replay")
    exact, masks, counts, lib, rates, reference = _read_inputs(root)
    audit, measurements = _replay(root, cfg, exact, masks, counts, lib)
    verified = _verify(audit, exact, rates, reference)
    state.update(mask_checks=len(masks), source_checks=len(audit), primary_strata=len(exact),
                 mismatches=0)
    _write(audit, out / "decisions.tsv")
    _write(verified, out / "verification.tsv")
    progress("moments")
    sources = pd.DataFrame(_sources(measurements))
    strata, sections, platforms = _aggregate(sources)
    for name, data in zip(("sources", "strata", "section", "platform"),
                          (sources, strata, sections, platforms), strict=True):
        _write(data, out / f"{name}.tsv")
    inputs = ["config.yaml", "results/admission.tsv", "results/E3/tables/masks.parquet",
              "results/E3/tables/clone_metrics.parquet"]
    inputs.extend(f"results/revision/scores/{name}.tsv" for name in
                  ("libraries", "exact_strata", "source_rates", "platform"))
    state.update(inputs={name: _sha(root / name) for name in inputs},
                 constant_source_records=int(sources.status.eq("constant").sum()))
    progress("done")
    print(platforms.to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
