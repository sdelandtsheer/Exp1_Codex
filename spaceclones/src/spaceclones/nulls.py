"""E4. Geometry-aware Monte Carlo tests and synthetic spike-in power.

Calibration and power share E3 masks. Additional step 2 masks are used only
when the chosen E3 design omits a required generator. Work is checkpointed
by condition.
Integer sufficient statistics retain ties exactly. Given fixed group sizes,
ranking sums is equivalent to ranking clone-minus-complement means. For N4,
selecting one member of each pair is equivalent to flipping difference signs.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
import time

import numpy as np
import pandas as pd
from numba import njit
from scipy import sparse

from .benchmark import LEVELS, key
from .clones import PlacementError, Sampler
from .placement import Grid
from .spill import _contact, _reference_path, _types, foreign

EFFECTS = (.05, .10, .20, .40)


@njit(nogil=True)
def _sums(idx, ptr, values, n_columns, indices):
    results = np.zeros((len(indices), n_columns), dtype=np.int32)
    for r in range(len(indices)):
        for i in indices[r]:
            for k in range(ptr[i], ptr[i + 1]):
                results[r, idx[k]] += values[k]
    return results


def sums(x, indices):
    """Raw integer totals for rows of a 2D array of masks."""
    return _sums(x.indices, x.indptr, x.data, x.shape[1], indices)


@njit(nogil=True)
def _ranks(observed, references):
    """Store doubled, inclusive lower/upper-tail ranks over denominator B+1."""
    low = np.ones(len(observed), np.int32)
    high = np.ones(len(observed), np.int32)
    for j in range(len(references)):
        for g in range(len(observed)):
            low[g] += references[j, g] <= observed[g]
            high[g] += references[j, g] >= observed[g]
    return np.minimum(len(references) + 1, 2 * np.minimum(low, high))


@njit(nogil=True)
def _power(draws, reference, obs, members, n, extra):
    # A relocated clone may overlap the spike. Update its null statistic too.
    where = np.full(n, -1, np.int32)
    for j in range(len(members)):
        where[members[j]] = j
    hits = np.zeros(len(extra), np.int32)
    for j in range(len(extra)):
        with_spike = reference.copy()
        for i in range(len(draws)):
            for cell in draws[i]:
                a = where[cell]
                if a >= 0:
                    for g in range(len(obs)):
                        with_spike[i, g] += extra[j, a, g]
        ranks = _ranks(obs + extra[j].sum(axis=0), with_spike)
        hits[j] = np.sum(ranks * 20 <= (len(reference) + 1))
    return hits


def corrupt(members, a, seed, fraction=.10):
    """Disjoint swaps across the boundary, conditional on feasible edges."""
    rng = np.random.default_rng(seed)
    target = int(np.floor(len(members) * fraction + .5))
    sub = a[members].tocoo()
    allowed = np.ones(a.shape[0], bool)
    allowed[members] = False
    used = np.zeros(len(members), bool)
    result = members.copy()
    for k in rng.permutation(np.flatnonzero(allowed[sub.col])):
        i, j = sub.row[k], sub.col[k]
        if not used[i] and allowed[j]:
            used[i] = True
            allowed[j] = False
            result[i] = j
            target -= 1
            if target == 0:
                return result
    raise PlacementError("Too few distinct boundary swaps")


def changed_eligibility(a):
    types = _types(a)
    initial = a.obs.eligible.to_numpy(bool)
    labels = pd.Series(types)
    inside = labels[initial & (types != "")].value_counts()
    outside = labels[~initial & (types != "")].value_counts()
    change = initial.copy()
    removed, added = "", ""
    if len(inside) > 1:
        removed = str(inside.index[-1])
        change[types == removed] = False
    if len(outside):
        added = str(outside.index[0])
        change[types == added] = True
    return change, removed, added


@njit(nogil=True)
def _pair(members, xy, step, width, height, ptr, idx, cov, radius):
    """Greedy disjoint matching over the complete distance band."""
    excluded = np.zeros(len(xy), np.bool_)
    excluded[members] = True
    match = np.empty_like(members)
    for t, i in enumerate(members):
        x, y = xy[i]
        best, distance, index = np.inf, np.inf, -1
        for b in range(max(int((y-radius)/step), 0), min(int((y+radius)/step)+1, height)):
            for a in range(max(int((x-radius)/step), 0), min(int((x+radius)/step)+1, width)):
                block = b * width + a
                for pos in range(ptr[block], ptr[block + 1]):
                    j = idx[pos]
                    if excluded[j]:
                        continue
                    d = (xy[j, 0] - x)**2 + (xy[j, 1] - y)**2
                    if d > radius**2:
                        continue
                    error = (cov[j, 0] - cov[i, 0])**2 + (cov[j, 1] - cov[i, 1])**2
                    if error < best or (error == best and d < distance):
                        best, distance, index = error, d, j
        if index < 0:
            return match, t
        match[t] = index
        excluded[index] = True
    return match, len(members)


class Experiment:
    """One released section with fixed intrinsic genes and smoothed means."""
    def __init__(self, path, config, use_foreign):
        import anndata as ad

        self.seed = key(key(config["seed"], path.parent.name, path.stem), "E4")
        self.b = config["mc_draws"]
        self.radius = config["analysis"]["local_control_radius_median_nn"]
        self.attempts = config["analysis"]["transplant_attempts"]
        self.a = ad.read_h5ad(path)
        self.s = Sampler(self.a, self.a.obs.eligible.to_numpy(bool))
        self.grid = Grid(self.s)
        raw = sparse.csr_matrix(self.a.layers.get("counts", self.a.X))
        markers = foreign(self.a, path) if use_foreign else {}
        # Match the E3 sparse detection and variance filter in row chunks.
        # E4 does not need Moran's I or its full neighbour-expression matrix.
        detected = np.zeros(raw.shape[1], dtype=np.int64)
        total, squares = np.zeros((2, raw.shape[1]))
        for start in range(0, self.s.n, 4096):
            block = raw[self.s.ids[start:start + 4096]].astype(float)
            detected += np.asarray((block > 0).sum(axis=0)).ravel()
            total += np.asarray(block.sum(axis=0)).ravel()
            squares += np.asarray(block.power(2).sum(axis=0)).ravel()
        variance = squares/self.s.n - (total/self.s.n)**2
        genes = np.flatnonzero((detected >= config["analysis"]["min_nonzero_eligible"]) &
                               (variance > 1e-10))
        self.raw = raw[:, genes].astype(np.int32, copy=False)
        self.x = self.raw if self.s.n == self.a.n_obs else self.raw[self.s.ids]
        self.bank = {}
        self.change = changed_eligibility(self.a)
        self.alt = None
        intrinsic = np.flatnonzero(~np.isin(genes, np.concatenate(list(markers.values()) or [[]])))
        n = config["analysis"]["spike_genes"]
        self.selected = np.random.default_rng(self.seed).choice(
            intrinsic, min(n, len(intrinsic)), replace=False)
        self.names = self.a.var_names[genes[self.selected]].tolist()
        self.means = None
        self.cov = None
        if markers:
            graph = self.a.obsp["spatial_connectivities"]
            frac = _contact(graph, _types(self.a))[0]
            counts = np.asarray(raw[:, np.concatenate(list(markers.values()))].sum(1)).ravel()
            score = graph @ counts
            values = np.column_stack([frac, score])
            self.cov_all = values / np.maximum(np.nanstd(values[self.s.ids], axis=0), 1e-10)
            self.cov = self.cov_all[self.s.ids]
        # All downstream work uses the filtered matrix. Drop the raw count
        # references and optional layers before allocating simulation buffers.
        self.a.layers.clear(keep_x=False)

    def _paired(self, members, seed, s, g, changed):
        if self.cov is None:
            raise PlacementError("No neighbouring foreign score")
        if len(members) * 2 > s.n:
            raise PlacementError("Too few distinct controls")
        cov = self.alt_cov if changed else self.cov
        match, count = _pair(members, g.xy, g.step, g.width, g.height, g.ptr,
                             g.idx, cov, self.radius * s.pitch)
        if count != len(members):
            raise PlacementError("Incomplete disjoint local matches")
        flips = np.random.default_rng(seed).integers(2, size=(self.b, len(members)), dtype=np.int8)
        return np.where(flips, match, members)

    def _spikes(self, members, seed):
        if self.means is None:
            adj = self.s.graph.copy().astype(np.float32)
            adj.setdiag(1.)
            smoothed = (adj @ self.x[:, self.selected]).toarray()
            self.means = (smoothed / np.asarray(adj.sum(1))).astype(np.float32)
        rng = np.random.default_rng(seed)
        return rng.poisson(np.array(EFFECTS)[:, None, None] * self.means[members]).astype(np.int32)

    def _alter(self):
        eligible, removed, added = self.change
        if not (removed or added):
            raise PlacementError("No alternative cell type")
        if self.alt is None:
            s = Sampler(self.a, eligible)
            index = np.full(self.a.n_obs, -1, int)
            index[s.ids] = np.arange(s.n)
            self.alt = s, Grid(s), self.raw[s.ids], index[self.s.ids]
            self.alt_cov = self.cov_all[s.ids] if self.cov is not None else None
        return self.alt

    def _bank(self, s, x, method, changed, n):
        bank_key = method, changed, n
        if bank_key not in self.bank:
            seed = key(self.seed, *bank_key)
            draws = s.draw(n, self.b, seed, "scattered" if method == "N0" else "fpp")
            # Recreating this deterministic bank for a later scenario saves
            # hundreds of MB on high-dimensional sections.
            if sum(v[1].nbytes for v in self.bank.values()) >= 64 * 2**20:
                self.bank.clear()
            self.bank[bank_key] = draws.astype(np.int32), sums(x, draws), seed
        return self.bank[bank_key]

    def evaluate(self, method, members, scenario, seed):
        members = np.asarray(members, dtype=np.int32)
        changed = scenario == "eligibility"
        s, grid, x = self.s, self.grid, self.x
        if scenario == "corrupt":
            members = corrupt(members, s.graph, key(seed, "corruption"))
        if changed:
            s, grid, x, index = self._alter()
            members = index[members]
            if np.any(members < 0):
                raise PlacementError("Observed members excluded by eligibility change")
        draw_seed = key(seed, method)
        if method in ("N0", "N1"):
            draws, ref, draw_seed = self._bank(s, x, method, changed, len(members))
        else:
            if method == "N4":
                draws = self._paired(members, draw_seed, s, grid, changed)
            elif method in ("N2", "N3"):
                draws = grid.draw(s.xy[members], self.b, draw_seed, method == "N3", self.attempts)
            else:
                raise ValueError(method)
            ref = sums(x, draws)
        obs = sums(x, members[None, :])[0]
        ranks = _ranks(obs, ref)
        hist = np.bincount(ranks, minlength=self.b + 2)
        power = None
        if scenario == "base" and len(self.selected):
            extra = self._spikes(members, key(seed, "power"))
            power = _power(draws, np.ascontiguousarray(ref[:, self.selected]), obs[self.selected],
                           members, s.n, extra)
        return dict(seed=seed, draw_seed=draw_seed, hist=hist.astype(np.uint32),
                    hits=int(np.sum(ranks <= .05 * (self.b + 1))),
                    strict=int(np.sum(ranks <= .01 * (self.b + 1))), tests=len(obs),
                    spike_genes=len(self.selected), power_hits=None if power is None else power.tolist())


def _ci(frame, numerator, denominator, config, seed):
    """Cluster bootstrap by section, falling back to whole clones."""
    blocks = frame.groupby(["dataset", "section_id"])[[numerator, denominator]].sum()
    pool = blocks if len(blocks) >= 3 else frame
    data = pool[[numerator, denominator]].to_numpy(float)
    stats, counts = np.unique(data, axis=0, return_counts=True)
    rng = np.random.default_rng(seed)
    estimates = []
    for start in range(0, config["bootstrap_draws"], 100):
        size = min(100, config["bootstrap_draws"] - start)
        w = rng.multinomial(len(pool), counts / len(pool), size)
        x, y = (w @ stats).T
        estimates.extend(x / y)
    low, high = np.quantile(estimates, [.025, .975])
    return dict(low=float(low), high=float(high), sections=len(blocks), clones=len(frame),
                unit="section" if len(blocks) >= 3 else "clone", seed=seed)


def _rate(frame, config, seed):
    ranked = np.stack(frame["hist"]).sum(0, dtype=np.int64)
    p = np.arange(len(ranked)) / (len(ranked) - 1)
    cdf = ranked.cumsum() / ranked.sum()
    ks = np.maximum(cdf - p, p - (cdf - ranked / ranked.sum())).max()
    for alpha, col in [(.05, "hits"), (.01, "strict")]:
        interval = _ci(frame, col, "tests", config, seed)
        yield dict(alpha=alpha, positives=int(frame[col].sum()), tests=int(frame.tests.sum()),
                   rate=float(frame[col].sum()/frame.tests.sum()), ks=float(ks), **interval)


def choose(quality, power, config, reduced):
    """Choose within the better calibration tier, using absolute power ties."""
    ties = config["e4"]["ties"] if not reduced else ["N2"]
    for level in ("calibrated", "approximate"):
        eligible = [n for n in ties if quality.get(n) == level and n in power]
        if eligible:
            maximum = max(power[n] for n in eligible)
            for n in eligible:
                if maximum - power[n] <= config["e4"]["ties_power_absolute"] + 1e-12:
                    return n, level
    return None, "none"


def summarise(out, results, masks, config, reduced, completed):
    """Save both pooled and stratified diagnostics, including failed placements."""
    group = ["platform", "null", "size", "generator", "scenario"]
    if "origin" not in masks:
        masks = masks.assign(origin="E3")
    seed = config["seed"]
    successful = results[results.reason == ""].copy()
    coverage = results.assign(evaluable=results.reason == "").groupby(group, observed=True)
    coverage = coverage.evaluable.agg(["sum", "size"]).reset_index(names=[
        "platform", "null", "requested_size", "generator", "scenario"])
    coverage.rename(columns={"sum": "evaluable", "size": "attempted",
                              "requested_size": "size"}).to_csv(out / "coverage.tsv", sep="\t", index=False)
    failed = results[results.reason != ""].groupby(group + ["reason"], observed=True).size()
    failed.rename("clones").to_csv(out / "failures.tsv", sep="\t")
    rates, power = [], []
    for groups, frame in successful.groupby(group, observed=True):
        info = dict(zip(group, groups))
        for row in _rate(frame, config, key(seed, *groups)):
            rates.append(dict(**info, **row))
        if info["scenario"] != "base":
            continue
        cohort = frame[frame.spike_genes > 0].copy()
        if not len(cohort):
            continue
        hits = np.stack(cohort.power_hits.values)
        for j, effect in enumerate(EFFECTS):
            cohort["power_hit"] = hits[:, j]
            interval = _ci(cohort, "power_hit", "spike_genes", config, key(seed, *groups, effect))
            tests = cohort.spike_genes.sum()
            power.append(dict(**info, effect=effect, hits=int(hits[:, j].sum()), tests=int(tests),
                              power=float(hits[:, j].sum()/tests), **interval))
    rates = pd.DataFrame(rates, columns=group + ["alpha", "positives", "tests", "rate", "ks",
                                                "low", "high", "sections", "clones", "unit", "seed"])
    calibration = rates[rates.scenario == "base"]
    calibration.to_parquet(out / "calibration.parquet", index=False)
    misspec = rates[(rates.scenario != "base") | rates.generator.isin(["transplant", "fpp25"])].copy()
    misspec.loc[misspec.scenario == "base", "scenario"] = misspec.generator
    misspec.to_parquet(out / "misspecification.parquet", index=False)
    power = pd.DataFrame(power, columns=group + ["effect", "hits", "tests", "power", "low", "high",
                                                "sections", "clones", "unit", "seed"])
    power["support"] = "conditional on successful evaluation of E3 clones"
    power.to_parquet(out / "power.parquet", index=False)
    qq = []
    for method, frame in successful[successful.scenario == "base"].groupby("null"):
        freq = np.stack(frame["hist"]).sum(0, dtype=np.int64)
        for i in np.flatnonzero(freq):
            qq.append(dict(null=method, p=i/(len(freq)-1), frequency=int(freq[i]),
                           cdf=float(freq[:i+1].sum()/freq.sum()), clones=len(frame),
                           sections=len(frame[["dataset", "section_id"]].drop_duplicates())))
    pd.DataFrame(qq, columns=["null", "p", "frequency", "cdf", "clones", "sections"]).to_csv(
        out / "qq.tsv", sep="\t", index=False)
    pooled, quality, power20 = [], {}, {}
    scenarios = ["base"] if reduced else ["base", *config["e4"]["misspecification"]]
    for method in (["N2", "N0"] if reduced else config["e4"]["method_priority"]):
        seen = successful[successful.null == method]
        estimates = []
        # A lower-priority method exhausting the budget cannot invalidate
        # completed tests for another method.
        complete = True
        for platform, expected in masks.groupby("platform"):
            part = seen[seen.platform == platform]
            for scenario in scenarios:
                if scenario in ("transplant", "fpp25"):
                    subset = part[(part.generator == scenario) & part.scenario.isin(["base", scenario])]
                    count = int((expected.generator == scenario).sum())
                else:
                    subset = part[part.scenario == scenario]
                    count = int((expected.origin == "E3").sum() if scenario == "base"
                                else (expected.generator == "fpp").sum())
                info = dict(platform=platform, null=method, scenario=scenario, expected=count,
                            evaluable=len(subset), complete=bool(count and len(subset) == count))
                if not info["complete"]:
                    complete = False
                if len(subset):
                    stats = next(_rate(subset, config, key(seed, method, platform, scenario)))
                    estimates.append(stats["rate"])
                    pooled.append(dict(**info, **stats))
                else:
                    pooled.append(info)
        if not len(seen):
            reached = ((results.null == method) & (results.reason != "budget")).any()
            quality[method] = "unavailable" if reached else "not_run"
        elif not complete:
            quality[method] = "incomplete"
        elif all(.03 <= rate <= .07 for rate in estimates):
            quality[method] = "calibrated"
        elif all(.02 <= rate <= .10 for rate in estimates):
            quality[method] = "approximate"
        else:
            quality[method] = "outside"
        subset = power[(power.null == method) & (power["size"] == 100) & (power.effect == .2)]
        if len(subset):
            power20[method] = float(subset.hits.sum()/subset.tests.sum())
    quality["N5"] = "not_run"
    selected, level = choose(quality, power20, config, reduced)
    candidates = ["N2"] if reduced else config["e4"]["ties"]
    evaluated = [n for n in candidates if quality.get(n) in ("calibrated", "approximate", "outside")]
    relevant = [selected] if selected else evaluated
    summary = dict(null_quality=level, selected_null=selected, quality=quality, power20=power20,
                   reduced=reduced, completed=completed, rows=pooled, seed=seed,
                   evaluated_candidates=evaluated,
                   power_support="Conditional on successfully evaluated E3 clones with intrinsic genes",
                   n3_scope="Single binary clone field per mask",
                   power_condition={"size": 100, "effect": .20}, calibration=[.03, .07],
                   approximate=[.02, .10], tie_margin=config["e4"]["ties_power_absolute"],
                   borderline=any(r["low"] <= t <= r["high"] for r in pooled
                                  if "low" in r and r["null"] in relevant
                                  for t in [.02, .03, .07, .10]))
    (out / "selection.json").write_text(json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8")
    return summary


def _design(masks, level, reduced):
    """Include new step 2 cohorts only for generators absent by design.

    An infeasible E3 condition stays missing. L1 uses fpp in lieu of transplant
    when no templates exist. Reuse those masks instead of generating them again.
    """
    masks = masks.assign(origin="E3", mask_reason="")
    if reduced or level == "L3":
        return masks
    _, generators, count, _ = LEVELS[level]
    extra = []
    fields = ["dataset", "section_id", "platform", "size"]
    for keys, frame in masks.groupby(fields, sort=False, observed=True):
        existing = set(frame.generator)
        for generator in ("fpp25", "fpp"):
            if generator in generators or generator in existing:
                continue
            if generator == "fpp" and "transplant" not in existing:
                continue
            extra.append(pd.DataFrame(dict(**dict(zip(fields, keys)), generator=generator,
                                           clone=np.arange(count), origin="E4", mask_reason="",
                                           state="released", indices=None)))
    return pd.concat([masks, *extra], ignore_index=True)


def _write(frame, dest):
    tmp = dest.with_suffix(".partial")
    frame.to_parquet(tmp, index=False)
    tmp.replace(dest)


def _supplement(exp, cohort, dest):
    """Generate a deterministic cohort shared by all methods and perturbations."""
    if dest.exists():
        return pd.read_parquet(dest)
    cohort = cohort.copy()
    n, gen = int(cohort["size"].iloc[0]), cohort.generator.iloc[0]
    seed = key(exp.seed, "misspecification", n, gen)
    cohort["seed"] = seed
    try:
        masks = exp.s.draw(n, len(cohort), seed, gen, delta=.25 if gen == "fpp25" else 0.)
        cohort["indices"] = list(masks)
        cohort["actual_size"] = n
    except PlacementError as exc:
        cohort["indices"] = [np.empty(0, dtype=np.int32) for _ in range(len(cohort))]
        cohort["actual_size"] = 0
        cohort["mask_reason"] = str(exc)
    _write(cohort, dest)
    return cohort


def _digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _fingerprint(masks, level, config, reduced, use_foreign):
    """Bind checkpoints to the exact E3 mask file, settings and simulation code."""
    sources = ["nulls.py", "benchmark.py", "clones.py", "placement.py", "spill.py"]
    settings = {k: config[k] for k in ("seed", "mc_draws", "analysis", "e4")}
    inputs = [level, settings, reduced, use_foreign, _digest(masks),
              *[_digest(Path(__file__).with_name(name)) for name in sources]]
    return hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()


def _section_key(path, fingerprint, use_foreign, references):
    import h5py

    content = [fingerprint, _digest(path)]
    if use_foreign:
        with h5py.File(path) as handle:
            if "uns/reference" in handle:
                name = handle["uns/reference"].asstr()[()]
                source = _reference_path(path, name)
                if source is not None:
                    if source not in references:
                        references[source] = _digest(source)
                    content.append(references[source])
    return hashlib.sha256("".join(content).encode()).hexdigest()


@dataclass
class Condition:
    section: int
    method: str
    scenario: str
    ids: dict
    cohort: pd.DataFrame
    path: Path
    folder: Path

    @property
    def dest(self):
        return self.folder / f"{self.method}_{self.scenario}_{self.ids['size']}_{self.ids['generator']}.parquet"

    @property
    def supplement(self):
        return self.folder / f"masks_{self.ids['size']}_{self.ids['generator']}.parquet"

    @property
    def weight(self):
        return len(self.cohort) * self.ids["size"]


def _plan(root, working, design, methods, reduced, fingerprint, use_foreign):
    references = {}
    sections = design.groupby(["dataset", "section_id"], sort=False, observed=True)
    for j, ((dataset, section), group) in enumerate(sections):
        path = root / "data/processed" / dataset / f"{section}.h5ad"
        digest = _section_key(path, fingerprint, use_foreign, references)
        folder = working / dataset / section / digest[:24]
        folder.mkdir(parents=True, exist_ok=True)
        specs = [("base", group[group.origin == "E3"])]
        if not reduced:
            specs += [("fpp25", group[(group.origin == "E4") & (group.generator == "fpp25")]),
                      ("corrupt", group[group.generator == "fpp"]),
                      ("eligibility", group[group.generator == "fpp"])]
        for method in methods:
            for scenario, part in specs:
                for (n, gen), cohort in part.groupby(["size", "generator"], observed=True):
                    ids = dict(dataset=dataset, section_id=section, platform=group.platform.iloc[0],
                               size=int(n), generator=gen, origin=cohort.origin.iloc[0])
                    yield Condition(j, method, scenario, ids, cohort, path, folder)


def _condition(exp, method, ids, scenario, group, pool, deadline):
    """Create shared banks before worker threads start. Never fill a failed draw."""
    seed = key(exp.seed, ids["size"], ids["generator"], scenario)
    changed = scenario == "eligibility"
    rows = list(group.itertuples())
    common = dict(**ids, null=method, scenario=scenario)
    error = ""
    try:
        if rows[0].mask_reason:
            raise PlacementError(rows[0].mask_reason)
        s, _, x, _ = exp._alter() if changed else (exp.s, exp.grid, exp.x, None)
        if method in ("N0", "N1"):
            exp._bank(s, x, method, changed, len(rows[0].indices))
        if scenario == "base" and exp.means is None and len(exp.selected):
            exp._spikes(np.array([0]), exp.seed)
    except PlacementError as exc:
        error = str(exc)

    def test(row):
        row_seed = key(seed, row.clone)
        record = dict(**common, clone=row.clone, actual_size=len(row.indices), seed=row_seed)
        try:
            if error:
                raise PlacementError(error)
            if time.monotonic() >= deadline:
                raise PlacementError("budget")
            record.update(exp.evaluate(method, row.indices, scenario, row_seed))
            record["reason"] = ""
        except PlacementError as exc:
            record["reason"] = str(exc).split(" before ")[-1] if str(exc).startswith("Only ") else str(exc)
        return record

    return pd.DataFrame(pool.map(test, rows))


def _pending(job):
    """Only a budget interruption, never a statistical failure, permits resumption."""
    return not job.dest.exists() or pd.read_parquet(job.dest, columns=["reason"]).reason.eq("budget").any()


def _resume(job, exp, pool, deadline):
    cohort = job.cohort
    if job.ids["origin"] == "E4":
        cohort = _supplement(exp, cohort, job.supplement)
    saved = None
    if job.dest.exists():
        saved = pd.read_parquet(job.dest)
        saved = saved[saved.reason != "budget"]
        cohort = cohort[~cohort.clone.isin(saved.clone)]
        if cohort.empty:
            return
    result = _condition(exp, job.method, job.ids, job.scenario, cohort, pool, deadline)
    if saved is not None and len(saved):
        result = pd.concat([saved, result], ignore_index=True).sort_values("clone")
    _write(result, job.dest)


def _prioritise(pending, methods):
    """Complete one method across sections before starting lower priorities."""
    pending.sort(key=lambda job: (methods.index(job.method), job.scenario != "base", job.section))


def _execute(plan, methods, config, use_foreign, start, deadline):
    # With ample time, load each section only once. Monitor elapsed work per
    # clone cell, switching to method-first execution if the projection exceeds
    # the remaining allowance. Spike tests use the same draws as calibration.
    pending = [job for job in plan if _pending(job)]
    remaining = sum(job.weight for job in pending)
    pressure = False
    elapsed = processed = 0
    cold = True
    current = exp = None
    with ThreadPoolExecutor(max_workers=5) as pool:
        while pending and time.monotonic() < deadline:
            job = pending.pop(0)
            if job.section != current:
                del exp
                current = job.section
                print("E4", job.path.parent.name, job.path.stem, job.method,
                      round(time.monotonic() - start, 1), flush=True)
                exp = Experiment(job.path, config, use_foreign)
                info = dict(dataset=job.ids["dataset"], section_id=job.ids["section_id"],
                            platform=job.ids["platform"], fingerprint=job.folder.name,
                            seed=exp.seed, genes=exp.x.shape[1], spike_genes=",".join(exp.names),
                            removed=exp.change[1], added=exp.change[2], eligible=exp.s.n,
                            amended=int(exp.change[0].sum()))
                (job.folder / "metadata.json").write_text(json.dumps(info), encoding="utf-8")
            before = time.monotonic()
            if before >= deadline:
                break
            _resume(job, exp, pool, deadline)
            now = time.monotonic()
            remaining -= job.weight
            if cold:
                # The first cohort also compiles the Numba kernels. Charge
                # that time once, without scaling it to every clone cell.
                cold = False
                projected = now - before
            else:
                processed += job.weight
                elapsed += now - before
                projected = elapsed * remaining / processed
            if not pressure and projected >= deadline - now:
                pressure = True
                _prioritise(pending, methods)
                print("E4 switching to method priority", methods, flush=True)
    return pressure


def run(root: Path, config, rows, reduced=False, seconds=None, use_foreign=True):
    """Evaluate every available E3 mask. Finish summaries even on budget limits."""
    start = time.monotonic()
    deadline = start + (seconds * .98 if seconds is not None else float("inf"))
    out = root / "results/E4/tables"
    out.mkdir(exist_ok=True, parents=True)
    working = root / "data/processed/nulls" / config.get("cache_tag", "")
    source = root / "results/E3/tables/masks.parquet"
    masks = pd.read_parquet(source)
    allowed = {r["dataset"] for r in rows if r["status"].startswith("admitted")}
    if not set(masks.dataset) <= allowed:
        raise ValueError("A mask refers to an unadmitted substrate")
    scale = source.with_name("scale.json")
    level = json.loads(scale.read_text(encoding="utf-8"))["level"] if scale.exists() else "L3"
    design = _design(masks, level, reduced)
    methods = ["N2", "N0"] if reduced else config["e4"]["method_priority"]
    fingerprint = _fingerprint(source, level, config, reduced, use_foreign)
    plan = list(_plan(root, working, design, methods, reduced, fingerprint, use_foreign))
    pressure = _execute(plan, methods, config, use_foreign, start, deadline)

    folders = dict.fromkeys(job.folder for job in plan)
    metadata = [json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
                for folder in folders if (folder / "metadata.json").exists()]
    pd.DataFrame(metadata).to_csv(out / "sections.tsv", sep="\t", index=False)
    extra = dict.fromkeys(job.supplement for job in plan if job.ids["origin"] == "E4"
                          and job.supplement.exists())
    supplements = (pd.concat([pd.read_parquet(path) for path in extra], ignore_index=True)
                   if extra else design.iloc[:0])
    supplements.to_parquet(out / "misspecification_masks.parquet", index=False)
    jobs = [job.dest for job in plan if job.dest.exists()]
    columns = ["dataset", "section_id", "platform", "generator", "null", "scenario", "reason", "origin"]
    frame = (pd.concat([pd.read_parquet(job) for job in jobs], ignore_index=True)
             if jobs else pd.DataFrame(columns=columns + ["size"]))
    completed = len(jobs) == len(plan) and not frame.reason.eq("budget").any()
    for column in columns:
        frame[column] = frame[column].astype("category")
    frame.to_parquet(out / "clone_metrics.parquet", index=False)
    decision = summarise(out, frame, design, config, reduced, bool(completed and jobs))
    if not jobs:
        return "failed", "No E4 masks within budget"
    note = (f"{len(metadata)} sections, {decision['null_quality']}. "
            f"{len(supplements)} E4-only step 2 masks requested. "
            f"Method priority under budget pressure: {pressure}. "
            "See coverage.tsv and failures.tsv. N5 not run.")
    return ("done" if completed else "partial"), note


def figure(root):
    """Draw QQ steps, calibration intervals and power on comparable axes."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    tables = root / "results/E4/tables"
    if not (tables / "selection.json").exists():
        return None
    selected = json.loads((tables / "selection.json").read_text())
    frame = pd.DataFrame(selected["rows"])
    qq = pd.read_csv(tables / "qq.tsv", sep="\t")
    power = pd.read_parquet(tables / "power.parquet")
    if qq.empty or frame.empty:
        return None
    labels = dict(N0="Scrambled", N1="Regrowth", N2="Relocation",
                  N3="Binary shift", N4="Matched")
    colours = dict(N0="#c65b07", N1="#69a3cd", N2="#136198", N3="#283d74", N4="#117681")
    markers = dict(N0="o", N1="v", N2="s", N3="D", N4="^")
    methods = sorted(qq.null.unique())
    scenarios = [s for s in ["base", "fpp25", "transplant", "corrupt", "eligibility"]
                 if s in set(frame.scenario)]
    platforms = sorted(frame.platform.unique())
    curve = power[power["size"] == 100].copy()
    if curve.empty:
        curve = power
    group = ["generator", "effect", "null"]
    trend = curve.groupby(group, as_index=False)[["hits", "tests", "clones"]].sum()
    trend["power"] = trend.hits / trend.tests
    generators = sorted(trend.generator.unique())
    ncol = min(3, len(platforms))
    nrow = (len(platforms) + ncol - 1) // ncol
    height = 3.35 * nrow
    heights = [height, 3.4] if generators else [height]
    fig = Figure(figsize=(14.5, sum(heights)+.9), layout="constrained")
    layout = fig.add_gridspec(len(heights), 1, height_ratios=heights)
    top = layout[0].subgridspec(1, 2, width_ratios=[1, 2.45])
    qa = fig.add_subplot(top[0])
    qa.plot([0, 1], [0, 1], lw=1, ls="--", color="#6e7578")
    for name in methods:
        g = qq[qq.null == name]
        qa.step(np.r_[0, g.cdf], np.r_[g.p.iloc[0], g.p], where="pre", color=colours[name],
                label=f"{name} {labels[name]} · {g.clones.iloc[0]:,} labels", marker=markers[name],
                markersize=4, markevery=max(len(g)//8, 1))
    qa.set(xlim=(0, 1), ylim=(0, 1), xlabel="Uniform quantile", ylabel="Observed p-value")
    qa.set_title("A   Null quantiles", loc="left")
    qa.set_box_aspect(1)
    qa.legend(loc="upper left", bbox_to_anchor=(0, -.19), ncol=1, fontsize=9, frameon=False)
    grid = top[1].subgridspec(nrow,ncol)
    abbrev = dict(base="All",fpp25="Disperse",transplant="Shape",corrupt="Swap",eligibility="Types")
    limit = max(.1,np.ceil(float(frame.high.max())*10)*.10)
    for i, platform in enumerate(platforms):
        ca = fig.add_subplot(grid[i//ncol,i%ncol])
        ca.axhspan(.03, .07, color="#e2eff7")
        ca.axhline(.05, lw=1.1, ls="--", color="#667780")
        xticks = []
        for j, scenario in enumerate(scenarios):
            part = frame[(frame.platform == platform) & (frame.scenario == scenario)]
            xticks.append(f"{abbrev[scenario]}\n{int(part.expected.max()):,}")
            for idx, method in enumerate(methods):
                row = part[part.null == method]
                if row.empty or row.rate.isna().all():
                    continue
                x = j + (idx - (len(methods)-1)/2) * .16
                r = row.iloc[0]
                ca.vlines(x, r.low, r.high, color=colours[method], lw=1.1)
                ca.plot(x, r.rate, marker=markers[method], mec=colours[method], ms=5,
                        mfc=colours[method] if r.evaluable == r.expected else "white")
        ca.set(xlim=(-.48,len(xticks)-.52),ylim=(0,limit),xticks=np.arange(len(xticks)),xticklabels=xticks)
        ca.tick_params(axis="x",labelsize=8,pad=5)
        ca.tick_params(axis="y",labelsize=9)
        ca.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ca.set_title(("B   " if i==0 else "")+platform,fontsize=11)
        if i%ncol==0:
            ca.set_ylabel("Rejection rate")
        else:
            ca.tick_params(labelleft=False)
    if generators:
        bottom = layout[1].subgridspec(1,len(generators))
        top_power = max(.1,np.ceil(trend.power.max()*10)*.1)
        for j, generator in enumerate(generators):
            ax = fig.add_subplot(bottom[j])
            counts = []
            for name, g in trend[trend.generator == generator].groupby("null"):
                ax.plot(g.effect, g.power, color=colours[name], marker=markers[name], lw=1.6, ms=5)
                counts.extend(g.clones)
            unit = f"{min(counts):,}" if min(counts) == max(counts) else f"{min(counts):,}–{max(counts):,}"
            ax.set(ylim=(0,top_power), xlabel="Added signal", xticks=list(EFFECTS))
            names = dict(fpp="Growth", scattered="Scattered", transplant="Transferred shape")
            ax.set_title(("C   " if j==0 else "")+names.get(generator,generator)+f"   /   {unit} labels", fontsize=11)
            ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            if j == 0:
                support = "100-cell labels" if set(curve["size"]) == {100} else "all sizes"
                ax.set_ylabel(f"Detection among evaluable\n{support}")
            else:
                ax.tick_params(labelleft=False)
            ax.grid(axis="y", alpha=.2)
    for ax in fig.axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Monte Carlo calibration and spike detection\n"
                 "Panel B shows scheduled label counts. Open symbols indicate incomplete coverage.", fontsize=13)
    pd.concat([qq.assign(panel="a"), frame.assign(panel="b"), trend.assign(panel="c")],
              ignore_index=True).to_csv(tables / "Fig5.tsv", sep="\t", index=False)
    target = tables.parent / "figures/Fig5.png"
    target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target, dpi=220)
    fig.savefig(target.with_suffix(".pdf"))
    return target
