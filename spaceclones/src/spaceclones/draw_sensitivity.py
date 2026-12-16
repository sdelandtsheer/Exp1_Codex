"""Section 9 sensitivity to Monte Carlo resolution, conditional on paired masks.

The released G2 strata identify masks, not a gene class. Both resolutions
use E4's complete filtered individual-gene panel. Reuse E4's observed counts
at B=199 and check the nested prefix of B=399 before measuring transitions.
Neither power nor null selection is recomputed.

The descriptive score endpoint reuses those same draw matrices for E3's
section-specific sums of foreign markers, including individually sparse
genes. Both score resolutions condition on successful extension to B=399.

The paired bootstrap resamples sections, falling back to whole clones for
fewer than three sections. Its intervals condition on the realized draws,
including the N0/N1 banks shared by masks in a section and size stratum.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import sparse

from . import nulls, spill
from .benchmark import key
from .clones import PlacementError
from .tests import _gather


BASE = 199
EXTENDED = 2 * (BASE + 1) - 1
METHODS = ("N0", "N1", "N2", "N3", "N4")
SECTION = ["platform", "dataset", "section_id"]
MASK = [*SECTION, "size", "generator", "clone"]
ALPHAS = ((.05, "hits"), (.01, "strict"))
PANEL_FIELDS = [*SECTION, "column", "score", "markers", "detected_cells"]


class _ScorePanel:
    """Unfiltered E3 marker sums in eligible-cell order, one column per source."""

    def __init__(self, path):
        import anndata as ad

        data = ad.read_h5ad(path)
        self.ids = np.flatnonzero(data.obs.eligible.to_numpy(bool))
        markers = spill.foreign(data, path)
        matrix = data.layers.get("counts", data.X)
        raw = matrix if sparse.isspmatrix_csc(matrix) else sparse.csr_matrix(matrix)
        columns, self.description = [], []
        for source, indices in markers.items():
            if not len(indices):
                continue
            # Match benchmark.Section.features("released") before restricting
            # rows. No individual detection or variance filter applies here.
            score = sparse.csr_matrix(raw[:, np.asarray(indices, int)].sum(1))[self.ids]
            self.description.append(dict(column=len(columns), score="sum_" + str(source),
                                         markers=len(indices), detected_cells=score.count_nonzero()))
            columns.append(score)
        self.x = sparse.hstack(columns, format="csr") if columns else None
        self.shared_draws = self.shared_totals = None

    def totals(self, draws):
        if draws is self.shared_draws:
            return self.shared_totals
        # E3 accumulates score totals in double precision, including for
        # matrices with integer storage. Keep that arithmetic for tied ranks.
        sums = np.zeros((len(draws), self.x.shape[1]), dtype=np.float64)
        _gather(self.x.indices, self.x.indptr, self.x.data, draws, sums)
        return sums

    def cache(self, draws):
        self.shared_totals = self.totals(draws)
        self.shared_draws = draws


def _targets(gate, masks):
    """Keep the winning released G2 exact strata, without expanding candidates."""
    generator = gate.get("generator")
    strata = [
        (r["platform"], s["dataset"], s["section_id"], int(s["size"]))
        for r in gate.get("inputs", {}).get("platforms", []) if r["state"] == "released"
        for s in r.get("exact_strata", []) if int(s["size"]) >= 100
    ]
    if not strata or not generator or masks.empty:
        return pd.DataFrame()
    fields = [*SECTION, "size"]
    strata = pd.DataFrame(strata, columns=fields).drop_duplicates()
    raw = masks[(masks.state == "released") & (masks.generator == generator)]
    targets = raw.merge(strata, on=fields, validate="many_to_one")
    if targets.duplicated(MASK).any():
        raise ValueError("Duplicate E3 mask in released G2 stratum")
    return targets[[*MASK, "indices"]]


def _baseline(targets, metrics):
    """Retain the full mask × method grid, including unavailable comparisons."""
    grid = targets.merge(pd.DataFrame({"null": METHODS}), how="cross")
    fields = [*MASK, "null"]
    values = ["reason", "seed", "draw_seed", "tests", "hits", "strict", "hist", "actual_size"]
    if metrics.empty:
        archived = pd.DataFrame(columns=fields + values)
    else:
        archived = metrics[metrics.scenario == "base"]
        if "origin" in archived:
            archived = archived[archived.origin == "E3"]
        archived = archived.reindex(columns=fields + values)
    frame = grid.merge(archived, on=fields, how="left", validate="one_to_one")
    frame["reason"] = frame.reason.astype("string").fillna("missing baseline")
    return frame


def _paired(exp, row):
    """Extend the same reference stream and compare decisions gene by gene."""
    members = np.asarray(row.indices, dtype=np.int32)
    if len(members) != row.actual_size or exp.x.shape[1] != row.tests or not row.tests:
        return dict(status="mismatch", reason="different target size or gene count")
    seed = key(key(exp.seed, int(row.size), row.generator, "base"), int(row.clone))
    shared = row.null in ("N0", "N1")
    draw_seed = key(exp.seed, row.null, False, len(members)) if shared else key(seed, row.null)
    if seed != row.seed or draw_seed != row.draw_seed:
        return dict(status="mismatch", reason="different simulation seed")
    if shared:
        draws, reference, _ = exp._bank(exp.s, exp.x, row.null, False, len(members))
    else:
        if row.null == "N4":
            draws = exp._paired(members, draw_seed, exp.s, exp.grid, False)
        else:
            draws = exp.grid.draw(exp.s.xy[members], EXTENDED, draw_seed,
                                  row.null == "N3", exp.attempts)
        reference = nulls.sums(exp.x, draws)
    observed = nulls.sums(exp.x, members[None, :])[0]
    original = nulls._ranks(observed, reference[:BASE])
    hist = np.bincount(original, minlength=BASE + 2)
    if not np.array_equal(hist, row.hist):
        return dict(status="mismatch", reason="different 199-draw rank histogram")
    extended = nulls._ranks(observed, reference)
    result = dict(status="matched", reason="")
    for alpha, label in ALPHAS:
        before = original <= alpha * (BASE + 1)
        after = extended <= alpha * (EXTENDED + 1)
        if before.sum() != getattr(row, label):
            return dict(status="mismatch", reason="different 199-draw rejection count")
        result[f"{label}_399"] = int(after.sum())
        result[f"{label}_gained"] = int((after & ~before).sum())
        result[f"{label}_lost"] = int((before & ~after).sum())
    panel = getattr(exp, "score_panel", None)
    if panel is not None:
        totals = panel.totals(draws)
        observed_scores = panel.totals(members[None, :])[0]
        result["score_rank_199"] = nulls._ranks(observed_scores, totals[:BASE])
        result["score_rank_399"] = nulls._ranks(observed_scores, totals)
    return result


def _batch(exp, group, pool, deadline, unavailable):
    """Precompute shared regrowth and scattered banks before parallel reads."""
    method = group.null.iloc[0]
    candidates = group[group.reason == ""]
    bank_error = ""
    if exp is not None and method in ("N0", "N1") and len(candidates) and time.monotonic() < deadline:
        try:
            draws, _, _ = exp._bank(exp.s, exp.x, method, False, len(candidates.indices.iloc[0]))
            if exp.score_panel is not None:
                exp.score_panel.cache(draws)
        except PlacementError as exc:
            bank_error = str(exc)

    def one(row):
        record = {field: getattr(row, field) for field in [*MASK, "null", "seed", "draw_seed", "tests"]}
        record.update(hits_199=row.hits, strict_199=row.strict)
        if row.reason:
            status = "base_missing" if row.reason in ("missing baseline", "budget") else "base_failure"
            return dict(**record, status=status, reason=row.reason)
        if unavailable:
            return dict(**record, status="unavailable", reason=unavailable)
        if bank_error:
            return dict(**record, status="extended_failure", reason=bank_error)
        if time.monotonic() >= deadline:
            return dict(**record, status="budget", reason="budget")
        try:
            return dict(**record, **_paired(exp, row))
        except PlacementError as exc:
            return dict(**record, status="extended_failure", reason=str(exc))

    return list(pool.map(one, group.itertuples(index=False)))


def _evaluate(root, config, frame, admitted, use_foreign, deadline):
    records, panels = [], []
    with ThreadPoolExecutor(max_workers=5) as pool:
        for (platform, dataset, section), cohort in frame.groupby(SECTION, observed=True, sort=False):
            path = root / "data/processed" / dataset / f"{section}.h5ad"
            exp = None
            unavailable = ""
            if dataset not in admitted:
                unavailable = "not admitted"
            elif not path.exists():
                unavailable = "missing section"
            elif (cohort.reason == "").any() and time.monotonic() < deadline:
                print("B sensitivity", dataset, section, len(cohort), "mask-method pairs", flush=True)
                # Read ahead of Experiment, which drops the original layers.
                # Only the small score matrix survives the first read.
                panel = _ScorePanel(path) if use_foreign else None
                exp = nulls.Experiment(path, dict(config, mc_draws=EXTENDED), use_foreign)
                exp.score_panel = panel if panel is not None and panel.description else None
                if exp.score_panel is not None:
                    if not np.array_equal(panel.ids, exp.s.ids):
                        raise ValueError("Score and E4 eligible-cell orders differ")
                    panels.extend(dict(platform=platform, dataset=dataset, section_id=section, **row)
                                  for row in panel.description)
                del panel
            for _, group in cohort.groupby(["size", "null"], observed=True):
                records.extend(_batch(exp, group, pool, deadline, unavailable))
            del exp
    diagnostic = pd.DataFrame(records)
    for _, label in ALPHAS:
        for field in ("399", "gained", "lost"):
            name = f"{label}_{field}"
            if name not in diagnostic:
                diagnostic[name] = np.nan
    return diagnostic, pd.DataFrame(panels, columns=PANEL_FIELDS)


def _score_records(results):
    """Keep the original mask support and mark sections without marker panels."""
    records = []
    fields = [*MASK, "null", "seed", "draw_seed", "status", "reason"]
    for row in results.itertuples(index=False):
        record = {field: getattr(row, field) for field in fields}
        record["tests"] = 0
        if row.status == "matched":
            first = getattr(row, "score_rank_199", None)
            if not isinstance(first, np.ndarray):
                record.update(status="unavailable", reason="no marker score panel")
            else:
                second = row.score_rank_399
                record.update(tests=len(first), rank_199=first, rank_399=second)
                for alpha, label in ALPHAS:
                    before, after = first <= alpha * (BASE + 1), second <= alpha * (EXTENDED + 1)
                    record[f"{label}_199"] = int(before.sum())
                    record[f"{label}_399"] = int(after.sum())
                    record[f"{label}_gained"] = int((after & ~before).sum())
                    record[f"{label}_lost"] = int((before & ~after).sum())
        records.append(record)
    return pd.DataFrame(records)


def _summaries(frame, config):
    """Paired differences in pooled test rates, weighted as in E4."""
    levels = [("section_size", [*SECTION, "size"]), ("section", SECTION),
              ("platform_size", ["platform", "size"]), ("platform", ["platform"])]
    for scope, fields in levels:
        group = [*fields, "generator", "null"]
        for labels, rows in frame.groupby(group, observed=True):
            paired = rows[rows.status == "matched"].copy()
            counts = rows.status.value_counts()
            ids = dict(zip(group, labels))
            tests = int(paired.tests.sum())
            info = dict(scope=scope, **ids, targets=len(rows), matched=len(paired), tests=tests,
                        base_failure=int(counts.get("base_failure", 0)),
                        base_missing=int(counts.get("base_missing", 0)),
                        extended_failure=int(counts.get("extended_failure", 0)),
                        mismatch=int(counts.get("mismatch", 0)),
                        unavailable=int(counts.get("unavailable", 0)), budget=int(counts.get("budget", 0)))
            for alpha, label in ALPHAS:
                if paired.empty:
                    yield dict(**info, alpha=alpha, positives_199=np.nan, positives_399=np.nan,
                               rate_199=np.nan, rate_399=np.nan, difference=np.nan, gained=np.nan,
                               lost=np.nan, changed_fraction=np.nan, low=np.nan, high=np.nan,
                               sections=0, clones=0, unit="", seed=np.nan)
                    continue
                before, after = paired[f"{label}_199"], paired[f"{label}_399"]
                paired["delta"] = after - before
                seed = key(config["seed"], "B", scope, *labels, alpha)
                interval = nulls._ci(paired, "delta", "tests", config, seed)
                gained, lost = (int(paired[f"{label}_{change}"].sum()) for change in ("gained", "lost"))
                yield dict(**info, alpha=alpha, positives_199=int(before.sum()),
                           positives_399=int(after.sum()), rate_199=before.sum() / tests,
                           rate_399=after.sum() / tests, difference=paired.delta.sum() / tests,
                           gained=gained, lost=lost, changed_fraction=(gained + lost) / tests,
                           **interval)


def run(root: Path, config, seconds=None):
    """Write paired diagnostics only. Return a controller-compatible status and note."""
    start = time.monotonic()
    deadline = start + .98 * seconds if seconds is not None else np.inf
    output = root / "results/E4/tables"
    gate_path = root / "results/gates/G2.json"
    masks_path = root / "results/E3/tables/masks.parquet"
    metrics_path = output / "clone_metrics.parquet"
    admissions = root / "results/admission.tsv"
    if config["mc_draws"] != BASE:
        return "skipped", "Requires E4 baseline B=199"
    for path in (gate_path, masks_path, metrics_path, admissions):
        if not path.is_file():
            return "skipped", f"Missing {path.relative_to(root)}"
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    targets = _targets(gate, pd.read_parquet(masks_path))
    if targets.empty:
        return "skipped", "No released E3 masks in the primary G2 strata"
    admitted = pd.read_csv(admissions, sep="\t", keep_default_na=False)
    admitted = set(admitted[admitted.status.str.startswith("admitted")].dataset)
    state_path = root / "state.json"
    state = json.loads(state_path.read_text(encoding="utf-8")) if state_path.exists() else {}
    use_foreign = not state.get("flags", {}).get("no_foreign_genes", False)
    if pq.read_metadata(metrics_path).num_rows:
        metrics = pd.read_parquet(metrics_path, filters=[("scenario", "==", "base"),
                                  ("generator", "==", gate["generator"]), ("size", ">=", 100)])
    else:
        metrics = pd.DataFrame()
    frame = _baseline(targets, metrics)
    results, panels = _evaluate(root, config, frame, admitted, use_foreign, deadline)
    scores = _score_records(results)
    results = results.drop(columns=["score_rank_199", "score_rank_399"], errors="ignore")
    results.to_parquet(output / "draw_sensitivity_masks.parquet", index=False)
    failures = results[results.status != "matched"]
    failures.groupby([*SECTION, "size", "generator", "null", "status", "reason"], observed=True).size().rename(
        "clones").to_csv(output / "draw_sensitivity_failures.tsv", sep="\t")
    summary = pd.DataFrame(_summaries(results, config))
    summary.to_csv(output / "draw_sensitivity.tsv", sep="\t", index=False)
    panels.to_csv(output / "score_sensitivity_panels.tsv", sep="\t", index=False)
    scores.to_parquet(output / "score_sensitivity_masks.parquet", index=False)
    score_summary = pd.DataFrame(_summaries(scores, config))
    score_summary["support"] = ("Descriptive E3 marker sums conditional on successful 199 and 399 draws. "
                                "Marker panels and matched masks vary by section and masks vary by method.")
    score_summary.to_csv(output / "score_sensitivity.tsv", sep="\t", index=False)
    paired = int((results.status == "matched").sum())
    incomplete = results.status.isin(["mismatch", "unavailable", "budget", "base_missing"]).any()
    status = "partial" if incomplete else "done"
    note = (f"B=199 vs 399 on {len(targets)} released primary masks, "
            f"{paired}/{len(results)} matched mask-method pairs in {time.monotonic() - start:.1f} s. "
            "Rates conditional on matched masks. See draw_sensitivity_failures.tsv.")
    return status, note
