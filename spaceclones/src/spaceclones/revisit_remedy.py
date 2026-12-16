"""Post hoc paired calibration and spike detection. Never modifies original gates.

Run from the project directory with python -m spaceclones.revisit_remedy.
See reports/revision/remedy_design.md for the analysis plan.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import gc
import hashlib
import json
from pathlib import Path
import time

from numba import njit
import numpy as np
import pandas as pd
from scipy import sparse
import yaml

from . import nulls
from .benchmark import key
from .clones import PlacementError
from .draw_sensitivity import MASK, METHODS, _ScorePanel, _targets


EFFECTS = (5, 10, 20, 40)
PANELS = ("intrinsic", "score")
METHODS_SPATIAL = METHODS[1:]
ROOT = Path(__file__).resolve().parents[2]


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _json(path, values):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(values, indent=2, allow_nan=False, default=lambda x: x.item()) + "\n", encoding="utf-8")
    tmp.replace(path)


def _sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _tsv(frame, path):
    frame.to_csv(path, sep="\t", index=False)


def audit(selection):
    """Keep gaps separate from fully observed exceptions to calibration."""
    data = pd.DataFrame(selection["rows"])
    data["outside_3_7"] = data.rate.notna() & ~data.rate.between(.03, .07)
    data["outside_2_10"] = data.rate.notna() & ~data.rate.between(.02, .10)
    rows = []
    for method in (*METHODS, "N5"):
        part = data[data.null == method]
        complete = part[part.complete]
        rows.append(dict(null=method, quality=selection["quality"][method],
                         observed=int(part.rate.notna().sum()), scheduled=len(part),
                         complete=len(complete), incomplete=len(part)-len(complete),
                         outside_3_7=int(part.outside_3_7.sum()),
                         outside_2_10=int(part.outside_2_10.sum()),
                         complete_outside_3_7=int(complete.outside_3_7.sum()),
                         complete_outside_2_10=int(complete.outside_2_10.sum()),
                         minimum_complete_rate=complete.rate.min(),
                         maximum_complete_rate=complete.rate.max()))
    return data, pd.DataFrame(rows)


@njit(nogil=True)
def _decisions(draws, reference, observed, members, cells, extra):
    """Boolean calls for the same features at zero and all injected effects."""
    calls = np.zeros((1 + len(extra), len(observed)), np.bool_)
    denom = len(reference) + 1
    calls[0] = nulls._ranks(observed, reference) * 20 <= denom
    owner = np.full(cells, -1, np.int32)
    for j in range(len(members)):
        owner[members[j]] = j
    for effect in range(len(extra)):
        current = reference.copy()
        for i in range(len(draws)):
            for cell in draws[i]:
                a = owner[cell]
                if a >= 0:
                    for gene in range(len(observed)):
                        current[i, gene] += extra[effect, a, gene]
        target = observed + extra[effect].sum(axis=0)
        calls[effect + 1] = nulls._ranks(target, current) * 20 <= denom
    return calls


def _counts(calls):
    baseline = calls[0]
    metrics = dict(tests=len(baseline), before=int(baseline.sum()))
    for j, effect in enumerate(EFFECTS, start=1):
        metrics[f"after_{effect}"] = int(calls[j].sum())
        metrics[f"gained_{effect}"] = int((calls[j] & ~baseline).sum())
        metrics[f"lost_{effect}"] = int((~calls[j] & baseline).sum())
    return metrics


def _prepare(path, config):
    # Read unfiltered E3 score panels before loading the E4 experiment. Only
    # the small sparse sum matrix stays in memory during the second read.
    scores = _ScorePanel(path)
    exp = nulls.Experiment(path, config, True)
    if not np.array_equal(exp.s.ids, scores.ids):
        raise ValueError(f"Different eligible-cell order in {path.name}")
    exp._spikes(np.array([0]), exp.seed)  # cache E4's exact smoothed means before threading
    matrix = exp.x[:, exp.selected]
    exp.score_means = None
    if scores.x is not None:
        if not np.array_equal(scores.x.data, scores.x.data.astype(np.int32)):
            raise ValueError("Non-integer score counts")
        x = scores.x.astype(np.int32)
        adj = exp.s.graph.astype(np.float32)
        adj.setdiag(1.)
        exp.score_means = ((adj @ x).toarray() / np.asarray(adj.sum(1))).astype(np.float32)
        matrix = sparse.hstack([matrix, x], format="csr")
    exp.focus = matrix.tocsr()
    return exp, scores.description


def _transfer(exp, path, config):
    """Two fresh mask cohorts per held-out section. Never refill a failed draw."""
    n = 100
    count = config["null_clones_per_condition"]
    cohorts = []
    for generator, delta in (("fpp", 0.), ("fpp25", .25)):
        seed = key(exp.seed, "remedy", "masks", generator, n)
        reason = ""
        try:
            masks = exp.s.draw(n, count, seed, generator, delta=delta)
        except PlacementError as exc:
            reason = str(exc)
            masks = [np.empty(0, np.int32)] * count
        cohorts.append(pd.DataFrame(dict(
            dataset="D2", section_id=path.stem, platform=str(exp.a.uns["platform"]),
            size=n, generator=generator, clone=np.arange(count), mask_seed=seed,
            indices=list(masks), reason=reason, status="generation_failure" if reason else "ready")))
    return pd.concat(cohorts, ignore_index=True)


def _original(root, base):
    """Recover every primary mask and the prior availability decisions."""
    results = root / "results"
    e4 = results / "E4/tables"
    targets = _targets(_read(results / "gates/G2.json"), pd.read_parquet(results / "E3/tables/masks.parquet"))
    scores = pd.read_parquet(e4 / "score_sensitivity_masks.parquet")
    labels = [*MASK, "null"]
    records = targets.merge(pd.DataFrame({"null": METHODS}), how="cross")
    records = records.merge(scores[labels + ["status", "reason", "rank_199", "seed", "draw_seed"]],
                            on=labels, validate="one_to_one", how="left")
    if records.status.isna().any() or len(records) != len(scores):
        raise ValueError("Primary masks disagree with the archived score sensitivity")
    records = records.merge(base[labels + ["power_hits", "spike_genes"]], on=labels,
                            how="left", validate="one_to_one")
    return records


def _failed(ids, status, reason):
    return [dict(**ids, panel=panel, tests=0, status=status, reason=reason) for panel in PANELS]


def _cohort(exp, frame, study, pool):
    """Use one bank per N0/N1 section-size pair as in E4. Mask seeds are shared."""
    method = frame.null.iloc[0]
    n = int(frame["size"].iloc[0])
    gen = frame.generator.iloc[0]
    shared = method in ("N0", "N1")
    bank = None
    bank_error = ""
    if shared and frame.status.isin(["ready", "matched"]).any():
        try:
            bank = exp._bank(exp.s, exp.focus, method, False, n)
        except PlacementError as exc:
            bank_error = str(exc)

    def evaluate(row):
        clone_seed = key(key(exp.seed, n, gen, "base"), int(row.clone))
        draw_seed = key(exp.seed, method, False, n) if shared else key(clone_seed, method)
        spike_seed = key(clone_seed, "power")
        score_seed = key(clone_seed, "remedy", "score")
        metadata = {k: getattr(row, k) for k in MASK}
        ids = dict(**metadata, study=study, null=method, clone_seed=clone_seed,
                   draw_seed=draw_seed, spike_seed=spike_seed, score_seed=score_seed)
        if row.status not in ("matched", "ready"):
            return _failed(ids, row.status, row.reason)
        members = np.asarray(row.indices, dtype=np.int32)
        if len(members) != n:
            raise ValueError("Inconsistent target size")
        if study == "original" and (row.seed != clone_seed or row.draw_seed != draw_seed):
            raise ValueError(f"Seed drift in {metadata}")
        try:
            if bank_error:
                raise PlacementError(bank_error)
            if shared:
                draws, reference, _ = bank
            else:
                if method == "N4":
                    draws = exp._paired(members, draw_seed, exp.s, exp.grid, False)
                else:
                    draws = exp.grid.draw(exp.s.xy[members], exp.b, draw_seed,
                                          method == "N3", exp.attempts)
                reference = nulls.sums(exp.focus, draws)
        except PlacementError as exc:
            if study == "original":
                raise ValueError(f"Archived comparison could not be reproduced in {metadata}") from exc
            return _failed(ids, "placement_failure", str(exc))

        observed = nulls.sums(exp.focus, members[None, :])[0]
        extra = exp._spikes(members, spike_seed)
        if exp.score_means is not None:
            expectation = np.array(nulls.EFFECTS)[:, None, None] * exp.score_means[members]
            addition = np.random.default_rng(score_seed).poisson(expectation).astype(np.int32)
            extra = np.concatenate((extra, addition), axis=2)
        calls = _decisions(draws, reference, observed, members, exp.s.n, extra)
        split = len(exp.selected)
        if study == "original":
            if row.spike_genes != split or not np.array_equal(calls[1:, :split].sum(1), row.power_hits):
                raise ValueError(f"E4 spike detection drift in {metadata}")
            ranks = nulls._ranks(observed[split:], reference[:, split:])
            if not np.array_equal(ranks, row.rank_199):
                raise ValueError(f"Archived score rank drift in {metadata}")
        records = []
        for panel, subset in zip(PANELS, (calls[:, :split], calls[:, split:])):
            available = subset.shape[1] > 0
            records.append(dict(**ids, panel=panel, **_counts(subset),
                                status="ok" if available else "unavailable",
                                reason="" if available else "No testable features"))
        return records

    return [record for rows in pool.map(evaluate, frame.itertuples(index=False)) for record in rows]


def _focus(root, config, original, sections, output, fingerprint):
    """Cache per section inside this extension, never inside data or E4."""
    targets = {(ds, sid): ("original", group) for (ds, sid), group in
               original.groupby(["dataset", "section_id"], observed=True, sort=False)}
    used = set(sections.loc[sections.dataset == "D2", "section_id"])
    for path in sorted((root / "data/processed/D2").glob("*.h5ad")):
        if path.stem not in used:
            targets["D2", path.stem] = "transfer", None
    admission = pd.read_csv(root / "results/admission.tsv", sep="\t", keep_default_na=False)
    ok = admission.status.str.startswith("admitted") & ~admission["flags"].str.contains("no_redistribution")
    if not {ds for ds, _ in targets}.issubset(set(admission[ok].dataset)):
        raise ValueError("An analysis dataset lacks admission or permits no redistribution")
    folder = output / "sections"
    folder.mkdir(exist_ok=True)
    complete = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        for (ds, sid), (study, frame) in targets.items():
            path = root / "data/processed" / ds / f"{sid}.h5ad"
            prefix = folder / f"{ds}_{sid}"
            info = prefix.with_suffix(".json")
            data = prefix.with_suffix(".parquet")
            digest = _sha(path)
            progress = _read(info) if info.exists() else {}
            if (progress.get("inputs") == fingerprint and progress["h5ad"] == digest
                    and data.exists() and progress["counts"] == _sha(data)):
                complete.append(data)
                continue
            start = time.monotonic()
            print(study, ds, sid, flush=True)
            exp, panel = _prepare(path, config)
            if study == "original":
                archived = sections[(sections.dataset == ds) & (sections.section_id == sid)].iloc[0]
                if ",".join(exp.names) != archived.spike_genes or exp.seed != archived.seed:
                    raise ValueError(f"Section gene panel drift in {sid}")
            else:
                generated = _transfer(exp, path, config)
                generated.to_parquet(prefix.with_suffix(".masks.parquet"), index=False)
                frame = generated.merge(pd.DataFrame({"null": METHODS}), how="cross")
            rows = []
            for _, group in frame.groupby(["size", "generator", "null"], observed=True):
                rows.extend(_cohort(exp, group, study, pool))
            tab = pd.DataFrame(rows)
            tab.to_parquet(data, index=False)
            elapsed = time.monotonic() - start
            _json(info, dict(study=study, dataset=ds, section_id=sid, eligible=int(exp.s.n),
                             seed=int(exp.seed), genes=exp.names, scores=panel, inputs=fingerprint,
                             h5ad=digest, counts=_sha(data), elapsed_seconds=elapsed))
            complete.append(data)
            print("  completed", len(tab), "records in", round(elapsed, 2), "s", flush=True)
            del exp, rows, tab
            gc.collect()
    return pd.concat([pd.read_parquet(p) for p in complete], ignore_index=True)


def _base(root):
    columns = [*MASK, "null", "reason", "tests", "hits", "spike_genes", "power_hits"]
    return pd.read_parquet(root / "results/E4/tables/clone_metrics.parquet", columns=columns,
                           filters=[("scenario", "==", "base"), ("origin", "==", "E3")])


def simulate(root=ROOT):
    """Run the two focused experiments with content-bound section checkpoints."""
    config = yaml.safe_load((root / "config.yaml").read_text(encoding="utf-8"))
    if (config["mc_draws"] != 199 or config["alpha"] != .05 or
            tuple(config["analysis"]["power_effects"]) != nulls.EFFECTS):
        raise ValueError("The fixed analysis configuration is required")
    output = root / "results/revision/remedy"
    output.mkdir(exist_ok=True, parents=True)
    e4 = root / "results/E4/tables"
    source = Path(__file__)
    paths = [root / "config.yaml", root / "reports/revision/remedy_design.md",
             root / "results/gates/G2.json", root / "results/E3/tables/masks.parquet",
             e4 / "sections.tsv", e4 / "clone_metrics.parquet", e4 / "score_sensitivity_masks.parquet",
             *[source.with_name(f"{name}.py") for name in
               ("benchmark", "nulls", "clones", "spill", "placement", "draw_sensitivity")]]
    inputs = {path.relative_to(root).as_posix(): _sha(path) for path in paths}
    # Reporting changes have no bearing on the cached Monte Carlo streams.
    code = source.read_bytes().replace(b"\r\n", b"\n").split(b"\n\ndef _base(root):")[0]
    inputs["simulation_source"] = hashlib.sha256(code).hexdigest()
    fingerprint = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    _json(output / "inputs.json", dict(seed=config["seed"], draws=config["mc_draws"],
                                       bootstrap_draws=config["bootstrap_draws"], inputs=inputs,
                                       fingerprint=fingerprint))
    sections = pd.read_csv(e4 / "sections.tsv", sep="\t")
    original = _original(root, _base(root))
    gc.collect()
    tab = _focus(root, config, original, sections, output, fingerprint)
    keys = ["study", "panel", *MASK, "null"]
    if tab.duplicated(keys).any():
        raise ValueError("Duplicate method and target in the new comparison")
    _tsv(tab.groupby(["study", "platform", "dataset", "section_id", "size", "generator",
                      "null", "panel", "status", "reason"], observed=True).size()
         .rename("masks").reset_index(), output / "coverage.tsv")
    return tab


def _pairs(frame):
    """Exact joins retain empty conditions as explicit denominator rows."""
    keys = ["study", "panel", *MASK]
    fields = [k for k in frame if k not in keys + ["null"]]
    columns = {k: "n0_" + k for k in fields}
    if frame.duplicated(keys + ["null"]).any():
        raise ValueError("Nonunique method-mask key")
    success = (frame.status == "ok").groupby([frame[k] for k in keys], observed=True).transform("sum")
    comparator = frame[frame.null == "N0"][keys + fields].rename(columns=columns)
    for method in METHODS_SPATIAL:
        part = frame.loc[frame.null == method, keys + fields].copy()
        part["all_success"] = success.loc[part.index].to_numpy() == len(METHODS)
        pair = part.merge(comparator, on=keys, validate="one_to_one", how="left")
        if len(pair) != len(comparator) or pair.n0_status.isna().any():
            raise ValueError("Incomplete planned grid of target and comparator records")
        matched = (pair.status == "ok") & (pair.n0_status == "ok")
        if (pair.loc[matched, "tests"] != pair.loc[matched, "n0_tests"]).any():
            raise ValueError("Different numbers of tested features on the same mask")
        for support, eligible in (("pair", matched), ("all_five", pair.all_success)):
            yield method, support, pair.assign(matched=eligible)


def _grid_audit(base):
    """Original grid only. The unspiked and spiked denominators differ."""
    data = base.copy()
    data["study"], data["panel"] = "grid", "all_filtered"
    ok = (data.reason == "") & (data.spike_genes > 0) & data.power_hits.notna()
    data["status"] = np.where(ok, "ok", "missing")
    data["detection"] = np.nan
    data.loc[ok, "detection"] = np.stack(data.loc[ok, "power_hits"])[:, 2]
    data = data.drop(columns=["reason", "power_hits"])
    for method, support, records in _pairs(data):
        for scope, keys in [("all", []), ("size", ["size"]), ("platform", ["platform"]),
                            ("stratum", ["platform", "size", "generator"])]:
            groups = records.groupby(keys, observed=True) if keys else [((), records)]
            for labels, rows in groups:
                paired = rows[rows.matched]
                result = dict(scope=scope, **dict(zip(keys, labels)), null=method, support=support,
                              targets=len(rows), matched=len(paired), tests=int(paired.tests.sum()),
                              spike_tests=int(paired.spike_genes.sum()))
                if len(paired):
                    if (paired.spike_genes != paired.n0_spike_genes).any():
                        raise ValueError("Different numbers of E4 spike features")
                    detection = paired.detection.sum() / result["spike_tests"]
                    reference = paired.n0_detection.sum() / result["spike_tests"]
                    result.update(fpr=paired.hits.sum() / result["tests"],
                                  n0_fpr=paired.n0_hits.sum() / result["tests"],
                                  detection=detection, n0_detection=reference,
                                  at_least_half_n0=bool(detection >= .5 * reference))
                yield result


def _rates(counts):
    tests, base, n0_base, detected, n0_detected = counts.T
    return dict(fpr=base / tests, n0_fpr=n0_base / tests, detection=detected / tests,
                n0_detection=n0_detected / tests, lift=(detected - base) / tests,
                n0_lift=(n0_detected - n0_base) / tests, fpr_gap=(base - n0_base) / tests,
                lift_gap=(detected - base - n0_detected + n0_base) / tests,
                half_margin=(detected - .5 * n0_detected) / tests)


def _intervals(paired, columns, draws, seed):
    """Keep the Poisson injections, masks, methods and test denominators paired."""
    sections = paired.groupby(["dataset", "section_id"], observed=True)[columns].sum()
    blocks, unit = sections, "section"
    if paired.study.iloc[0] == "transfer":
        animals = paired.groupby(paired.section_id.str.split("-").str[0])[columns].sum()
        if len(animals) >= 3:
            blocks, unit = animals, "animal"
    if len(blocks) < 3:
        blocks, unit = paired[columns], "mask"
    data = blocks.to_numpy(dtype=np.float64)
    # Sampling identical count vectors with their observed frequencies gives
    # exactly the multinomial bootstrap of the original units.
    values, frequency = np.unique(data, axis=0, return_counts=True)
    rng = np.random.default_rng(seed)
    indices = rng.multinomial(len(blocks), frequency / len(blocks), draws)
    resampled = indices @ values
    total = data.sum(axis=0, keepdims=True)
    return unit, len(blocks), total, resampled, sections


def _summaries(frame, config):
    summaries, omissions = [], []
    columns = ["tests", "before", "n0_before"]
    for effect in EFFECTS:
        columns.extend([f"after_{effect}", f"n0_after_{effect}"])
    for method, support, pairs in _pairs(frame):
        for scope, extra in [("platform", []), ("platform_size", ["size"]),
                             ("section", ["dataset", "section_id"])]:
            group = ["study", "platform", "generator", "panel", *extra]
            for labels, rows in pairs.groupby(group, observed=True):
                matched = rows.loc[rows.matched]
                metadata = dict(scope=scope, null=method, support=support, **dict(zip(group, labels)),
                                targets=len(rows), matched=len(matched), tests=int(matched.tests.sum()),
                                sections=len(matched[["dataset", "section_id"]].drop_duplicates()))
                if not len(matched):
                    summaries.extend(dict(**metadata, effect=effect / 100) for effect in EFFECTS)
                    continue
                seed = key(config["seed"], "revision", "remedy", scope, support, method, *labels)
                unit, n, totals, replicates, sections = _intervals(
                    matched, columns, config["bootstrap_draws"], seed)
                for j, effect in enumerate(EFFECTS):
                    selected = [0, 1, 2, 3 + j * 2, 4 + j * 2]
                    obs = {k: float(v[0]) for k, v in _rates(totals[:, selected]).items()}
                    limits = {}
                    for metric, series in _rates(replicates[:, selected]).items():
                        limits[metric + "_low"], limits[metric + "_high"] = np.quantile(series, [.025, .975])
                    record = dict(**metadata, seed=seed, unit=unit, units=n,
                                  effect=effect / 100, **obs, **limits,
                                  within_3_7=.03 <= obs["fpr"] <= .07,
                                  at_least_half_n0=obs["half_margin"] >= 0)
                    for col in ("before", "n0_before", f"after_{effect}", f"n0_after_{effect}",
                                f"gained_{effect}", f"lost_{effect}", f"n0_gained_{effect}", f"n0_lost_{effect}"):
                        record[col.removesuffix(f"_{effect}")] = int(matched[col].sum())
                    summaries.append(record)
                    if effect == 20 and len(sections) > 1:
                        omitted = _rates((totals - sections.to_numpy())[:, selected])
                        for k, (ds, section) in enumerate(sections.index):
                            omissions.append(dict(**metadata, omitted_dataset=ds, omitted_section=section,
                                                  retained_tests=int(totals[0, 0] - sections.iloc[k, 0]),
                                                  **{name: value[k] for name, value in omitted.items()}))
    return pd.DataFrame(summaries), pd.DataFrame(omissions)


def _figure(summary, output):
    """Keep N0 once per group. All five methods share exactly the same masks."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    data = summary[(summary.scope == "platform_size") & (summary.platform == "MERFISH/MERSCOPE")
                   & (summary.support == "all_five") & (summary.effect == .2)]
    design = [
        ("transplant", 100, "Transferred shape"),
        ("transplant", 400, "Transferred shape"),
        ("fpp", 100, "Fresh growth"),
        ("fpp25", 100, "Dispersed growth"),
    ]
    methods = ["N0  Scrambling", "N1  Regrowth", "N2  Relocation", "N3  Shift", "N4  Matching"]
    colors = ["#b65606", "#4886b0", "#115a89", "#353c77", "#007267"]
    markers = ["o", "^", "s", "D", "P"]
    plotted = []
    for i, (generator, size, name) in enumerate(design):
        subset = data[(data.generator == generator) & (data["size"] == size)]
        for panel in PANELS:
            part = subset[subset.panel == panel].set_index("null")
            if len(part) != len(METHODS_SPATIAL) or (part.matched == 0).any():
                return
            for j, method in enumerate(METHODS):
                row = part.loc[method if j else "N1"]
                prefix = "" if j else "n0_"
                for metric in ("fpr", "lift"):
                    plotted.append(dict(panel=panel, metric=metric, group=name, size=size,
                                        generator=generator, method=method, matched=int(row.matched),
                                        targets=int(row.targets), unit=row.unit, units=int(row.units),
                                        seed=int(row.seed), value=row[prefix + metric],
                                        low=row[prefix + metric + "_low"], high=row[prefix + metric + "_high"],
                                        y=19 - 5 * i - j))
    table = pd.DataFrame(plotted)
    _tsv(table, output / "paired_d2.tsv")
    fig = Figure(figsize=(14, 8.8), facecolor="white")
    axs = fig.subplots(1, 4)
    fig.subplots_adjust(left=.234, right=.985, bottom=.12, top=.845, wspace=.12)
    ink = "#142d44"
    fig.text(.017, .956, "Detection above the unspiked baseline in D2", color=ink,
             fontsize=18, fontweight="bold")
    fig.text(.017, .914, "Same masks and features for all five methods within each group. "
             "The increase is the rejection rate after a 20% spike minus the unspiked rate.",
             color=ink, fontsize=11)
    labels = ["Intrinsic genes", "Summed markers"]
    group_ys = np.arange(17, 0, -5)
    for j, ax in enumerate(axs):
        metric = "fpr" if j % 2 == 0 else "lift"
        part = table[(table.panel == PANELS[j // 2]) & (table.metric == metric)]
        for y in (14.5, 4.5):
            ax.axhspan(y - 5, y, color="#f0f5f8", zorder=-3)
        if metric == "fpr":
            ax.axvspan(.03, .07, color="#c1dfed", alpha=.58, zorder=-2)
            ax.axvline(.05, color="#385166", ls="--", lw=1, zorder=-1)
            ax.set_xlim(-.01, .37)
            ax.set_xticks([0., .1, .2, .3])
            ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.set_title(labels[j // 2] + "\nFalse-positive rate", fontsize=11, color=ink, fontweight="bold")
        else:
            ax.axvline(0., color="#607889", ls="--", lw=1, zorder=-1)
            ax.set_xlim(-.03, .195)
            ax.set_xticks([0., .05, .1, .15], ["0", "5", "10", "15"])
            ax.set_title(labels[j // 2] + "\nIncrease (points)", fontsize=11, color=ink, fontweight="bold")
        if part.low.min() < ax.get_xlim()[0] or part.high.max() > ax.get_xlim()[1]:
            ax.set_xlim(min(ax.get_xlim()[0], part.low.min() - .01),
                        max(ax.get_xlim()[1], part.high.max() + .01))
        for i, method in enumerate(METHODS):
            m = part[part.method == method]
            ax.hlines(m.y, m.low, m.high, color=colors[i], lw=1.6)
            ax.scatter(m.value, m.y, marker=markers[i], s=40, c=colors[i],
                       edgecolor="white", linewidth=.45, zorder=3)
        ax.set_ylim(-.5, 19.5)
        ax.set_yticks(range(19, -1, -1), labels=methods * 4 if not j else [""] * 20)
        ax.tick_params(axis="both", colors=ink, labelsize=9.5, length=0, pad=5)
        ax.spines[:].set_visible(False)
    for y, (gen, size, title) in zip(group_ys, design):
        item = table[(table.generator == gen) & (table["size"] == size)].iloc[0]
        yf = .12 + .725 * (y + .5) / 20
        fig.text(.017, yf + .026, title, fontsize=10.4, fontweight="bold", color=ink)
        fig.text(.017, yf - .005, f"{size} cells\n{item.matched:,}/{item.targets:,} masks",
                 fontsize=9.5, va="center", color=ink)
        fig.text(.017, yf - .047, f"{item.units} {item.unit}s", fontsize=9.5, color=ink)
    fig.text(.017, .04, "Shading marks 3–7% around the nominal 5% rate. "
             "Whiskers show paired 95% bootstrap intervals over the units at left. "
             "The original sections share one mouse.", fontsize=10, color=ink)
    fig.savefig(output / "paired_d2.png", dpi=210)


def run(root=ROOT):
    config = yaml.safe_load((root / "config.yaml").read_text(encoding="utf-8"))
    output = root / "results/revision/remedy"
    output.mkdir(exist_ok=True, parents=True)
    selection = _read(root / "results/E4/tables/selection.json")
    rows, counts = audit(selection)
    _tsv(rows, output / "original_calibration.tsv")
    _tsv(counts, output / "original_coverage.tsv")
    _json(output / "original_gate.json", dict(
        null_quality=selection["null_quality"], selected_null=selection["selected_null"],
        evaluated_candidates=selection["evaluated_candidates"],
        h4=_read(root / "results/gates/G3.json")["verdicts"]["H4"],
        too_conservative=_read(root / "state.json")["flags"]["too_conservative"]))
    data = simulate(root)
    print("Paired bootstrap", flush=True)
    summary, omitted = _summaries(data, config)
    _tsv(summary, output / "paired_rates.tsv")
    _tsv(omitted, output / "omitted_sections.tsv")
    _tsv(summary[(summary.effect == .2) & (summary.scope == "platform")], output / "paired_20.tsv")
    _figure(summary, output)
    _tsv(pd.DataFrame(_grid_audit(_base(root))), output / "original_power.tsv")
    cohorts = data[data.panel == "intrinsic"]
    counts = cohorts.groupby("study", observed=True).agg(
        method_masks=("clone", "size"), checked=("status", lambda x: (x == "ok").sum()))
    counts["targets"] = counts.method_masks // len(METHODS)
    counts["sections"] = cohorts.drop_duplicates(["study", "dataset", "section_id"]).groupby("study").size()
    _tsv(counts.reset_index(), output / "cohorts.tsv")
    print(counts.to_string(), flush=True)


if __name__ == "__main__":
    run()
