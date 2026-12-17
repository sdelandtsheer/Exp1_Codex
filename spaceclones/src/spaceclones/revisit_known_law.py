"""Exploratory calibration with the known E3 transplant sampler.

Run python -m spaceclones.revisit_known_law in the pinned environment.
New output is confined to results/revision/known_law. No gate consumes it.
"""
from __future__ import annotations

from dataclasses import dataclass
import gc
import hashlib
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import yaml

from . import nulls
from .benchmark import Section, key
from .clones import PlacementError
from .draw_sensitivity import MASK, SECTION, _targets
from .revisit_remedy import _counts, _json, _prepare, _read, _sha, _tsv
from .tests import membership


ROOT = Path(__file__).resolve().parents[2]
STRATUM = [*SECTION, "size"]
REQUESTS = 200
DRAWS = 199
MAX_BATCHES = 50
EFFECT = 0.20


def _digest(masks):
    return hashlib.sha256(np.asarray(masks, dtype="<i4").tobytes()).hexdigest()


def _collect(section_seed, n, place, max_batches=MAX_BATCHES):
    """Keep the first 199 successes, logging full requests even in the final batch."""
    records, chunks = [], []
    need = DRAWS
    for batch in range(max_batches):
        seed = key(section_seed, "known_law", n, batch)
        try:
            offered = place(seed)
            reason = ""
        except PlacementError as exc:
            offered = np.empty((0, n), dtype=np.int32)
            reason = str(exc)
        if offered.ndim != 2 or offered.shape[1] != n or len(offered) > REQUESTS:
            raise ValueError("Unexpected placement shape")
        used = min(need, len(offered))
        chunks.append(offered[:used])
        need -= used
        records.append(dict(batch=batch, seed=seed, requested=REQUESTS, placed=len(offered),
                            failed=REQUESTS-len(offered), retained=used, excess=len(offered)-used,
                            reason=reason, sha256=_digest(offered)))
        if not need:
            break
    return np.vstack(chunks) if not need else None, records


@dataclass
class Bank:
    totals: np.ndarray
    incidence: sparse.csc_matrix

    @classmethod
    def build(cls, scores, draws, totals=None):
        if len(draws) != DRAWS or (draws < 0).any() or (draws >= scores.shape[0]).any():
            raise ValueError("Invalid reference bank")
        ordered = np.sort(draws, axis=1)
        if (np.diff(ordered, axis=1) == 0).any():
            raise ValueError("Repeated cell within a reference placement")
        incidence = membership(draws, scores.shape[0]).astype(np.int32).tocsc()
        direct = np.asarray((incidence @ scores).toarray(), dtype=np.int64)
        if totals is not None and not np.array_equal(totals, direct):
            raise ValueError("N0 score totals changed")
        return cls(direct, incidence)

    def ranks(self, observed, members, extra):
        """Add each target's increments to precisely the overlapping bank cells."""
        common = self.incidence[:, members]
        overlap = np.asarray(common.sum(axis=1)).ravel()
        updates = common @ extra.transpose(1, 0, 2).reshape(len(members), -1)
        updates = updates.reshape(DRAWS, len(extra), len(observed))
        labels = observed + extra.sum(axis=1, dtype=np.int64)
        baseline = nulls._ranks(observed, self.totals)
        changed = [nulls._ranks(value, self.totals + updates[:, i]) for i, value in enumerate(labels)]
        return np.stack([baseline, *changed]), overlap


def _calls(ranks):
    return ranks * 20 <= DRAWS + 1


def synthetic_checks():
    """Enumerate all tied targets and check sparse injection by rebuilding the field."""
    tied = np.array([0] * 2 + [1] * 37 + [2], dtype=np.int64)
    results = []
    for i, value in enumerate(tied):
        refs = np.delete(tied, i)[:, None]
        rank = nulls._ranks(tied[i:i+1], refs)[0]
        direct = min(len(tied), 2*min(np.sum(tied <= value), np.sum(tied >= value)))
        if rank != direct:
            raise ValueError("Tied rank enumeration disagrees")
        results.append(rank)
    if np.sum(np.array(results)*20 <= len(tied)) != 1:
        raise ValueError("Incorrect inclusion of the 5% boundary")
    # A two-cell target with a spike only on member 0 shares tied high
    # counts with many references. A spike on both cells ranks uniquely.
    members = np.array([0, 1], np.int32)
    draws = np.array(list(combinations(range(21), 2))[1:DRAWS+1], np.int32)
    scores = np.zeros((21, 2), np.int64)
    extra = np.array([[[3, 1], [0, 1]]], np.int32)
    bank = Bank.build(sparse.csr_matrix(scores), draws)
    ranks, overlap = bank.ranks(scores[members].sum(0), members, extra)
    scores[members] += extra[0]
    direct = nulls._ranks(scores[members].sum(0), scores[draws].sum(1))
    if (not np.array_equal(direct, ranks[1]) or not np.array_equal(_calls(ranks[1]), [False, True])
            or _calls(ranks[0]).any()):
        raise ValueError("Sparse and direct post-injection tests disagree")
    return dict(tied_targets=len(tied), tied_rejections=1, overlapping_references=int(overlap.sum()),
                direct_ranks=direct.tolist(), sparse_ranks=ranks[1].tolist())


def _load_targets(root):
    result = root / "results"
    gate = _read(result / "gates/G2.json")
    if gate["generator"] != "transplant":
        raise ValueError("Known-law design requires original transfer labels")
    masks = pd.read_parquet(result / "E3/tables/masks.parquet",
                            filters=[("state", "==", "released"), ("generator", "==", "transplant"),
                                     ("size", ">=", 100)])
    selected = _targets(gate, masks)
    if len(selected) != 2453 or len(selected[STRATUM].drop_duplicates()) != 14:
        raise ValueError("Original primary support changed")
    admission = pd.read_csv(result / "admission.tsv", sep="\t", keep_default_na=False)
    ok = admission.status.str.startswith("admitted") & ~admission["flags"].str.contains("no_redistribution")
    if not set(selected.dataset).issubset(set(admission[ok].dataset)):
        raise ValueError("Unadmitted or restricted dataset")
    ranks = pd.read_parquet(result / "E4/tables/score_sensitivity_masks.parquet",
                            filters=[("null", "==", "N0")])
    if len(ranks) != len(selected) or not (ranks.status == "matched").all():
        raise ValueError("Incomplete N0 score sensitivity")
    merged = selected.merge(ranks[MASK + ["rank_199"]], on=MASK, validate="one_to_one")
    if len(merged) != len(selected):
        raise ValueError("N0 masks do not align with E3 targets")
    return merged


def _score_spikes(seed, means):
    """Draw all effects in the order frozen for the previous remedy analysis."""
    expectation = np.array(nulls.EFFECTS)[:, None, None] * means
    return np.random.default_rng(seed).poisson(expectation).astype(np.int32)


def _score_record(row, bank, method, observed, members, extra):
    pre_and_post, overlap = bank.ranks(observed, members, extra)
    calls = _calls(pre_and_post)
    index = tuple(nulls.EFFECTS).index(EFFECT) + 1
    before, after = calls[0], calls[index]
    if method == "N0":
        if (not np.array_equal(pre_and_post[0], row.rank_199)
                or any(getattr(row, name) != count for name, count in _counts(calls).items())):
            raise ValueError(f"N0 rank or call mismatch at {row.section_id}, {row.size}, {row.clone}")
    return dict(method=method, status="ok", tests=len(before), before=int(before.sum()),
                after=int(after.sum()), gained=int((after & ~before).sum()), lost=int((before & ~after).sum()),
                shared_cells=int(overlap.sum()), same_set=int((overlap == len(members)).sum()),
                rank_before=pre_and_post[0], rank_after=pre_and_post[index])


def _evaluate(frame, exp, scores, templates, section_seed, tables):
    info = frame[STRATUM].iloc[0].to_dict()
    n = int(info["size"])
    frame = frame.sort_values("clone")
    members = np.stack(frame.indices.to_list()).astype(np.int32)
    if (members.shape != (len(frame), n) or (np.diff(np.sort(members, axis=1), axis=1) == 0).any()
            or not np.array_equal(frame.clone, np.arange(len(frame)))):
        raise ValueError(f"Incorrect target identities in {info}")

    def place(seed):
        # Reuse the exact E3 request, including all template retries. The
        # transplant branch of Section.place consumes only the sampler s.
        return Section.place(exp, templates, n, "transplant", REQUESTS, seed)

    original_seed = key(section_seed, "grid", n, "transplant")
    if not np.array_equal(place(original_seed), members):
        raise ValueError(f"E3 target replay differs in {info}")
    draws, totals, n0_seed = exp._bank(exp.s, scores, "N0", False, n)
    banks = {"N0": Bank.build(scores, draws, totals)}
    fresh, batches = _collect(section_seed, n, place)
    used_seeds = [original_seed, n0_seed, *[b["seed"] for b in batches]]
    if len(used_seeds) != len(set(used_seeds)):
        raise ValueError("Shared seeds across independent reference streams")
    if fresh is not None:
        banks["known_law"] = Bank.build(scores, fresh)
    tables["batches"].extend(dict(**info, **row) for row in batches)
    candidates = templates[templates.n_cells >= n]
    chosen = candidates[candidates.n_cells == candidates.n_cells.min()]
    tables["coverage"].append(dict(
        **info, template="|".join(chosen.clone_id.astype(str)), template_cells=int(chosen.n_cells.iloc[0]),
        section_seed=section_seed, target_seed=original_seed, n0_seed=n0_seed,
        target_requested=REQUESTS, targets=len(members), target_failed=REQUESTS-len(members),
        batches=len(batches), requested=sum(b["requested"] for b in batches),
        placed=sum(b["placed"] for b in batches), failed=sum(b["failed"] for b in batches),
        excess=sum(b["excess"] for b in batches), used=0 if fresh is None else len(fresh),
        status="unavailable" if fresh is None else "ok", target_sha256=_digest(members),
        n0_sha256=_digest(draws), known_law_sha256="" if fresh is None else _digest(fresh)))
    observed = nulls.sums(scores, members).astype(np.int64)
    for row, ix, value in zip(frame.itertuples(index=False), members, observed):
        clone_seed = key(key(exp.seed, n, "transplant", "base"), int(row.clone))
        score_seed = key(clone_seed, "remedy", "score")
        if row.score_seed != score_seed or row.clone_seed != clone_seed or row.draw_seed != n0_seed:
            raise ValueError(f"Seed drift in {info}")
        extra = _score_spikes(score_seed, exp.score_means[ix])
        ids = dict(**info, clone=row.clone, score_seed=score_seed)
        for method, bank in banks.items():
            stats = _score_record(row, bank, method, value, ix, extra)
            tables["masks"].append(dict(**ids, **stats))
        if fresh is None:
            tables["masks"].append(dict(**ids, method="known_law", status="unavailable",
                                        tests=0, before=0, after=0, gained=0, lost=0,
                                        shared_cells=0, same_set=0))
    tables["verification"].append(dict(**info, target_replays=len(frame), n0_replays=len(frame),
                                       tests=int(frame.tests.sum()), effects=len(nulls.EFFECTS),
                                       target_mismatches=0, n0_rank_mismatches=0, n0_call_mismatches=0))
    print(info["section_id"], n, "verified", len(frame), "masks,", len(batches), "batches", flush=True)


def _section(root, config, frame, templates, tables, files):
    ds, sid = frame.dataset.iloc[0], frame.section_id.iloc[0]
    path = root / "data/processed" / ds / f"{sid}.h5ad"
    folder = root / "results/revision/remedy/sections"
    audit = folder / f"{ds}_{sid}.json"
    archived = folder / f"{ds}_{sid}.parquet"
    files.extend([path, audit, archived])
    info = _read(audit)
    if info["study"] != "original" or _sha(path) != info["h5ad"] or _sha(archived) != info["counts"]:
        raise ValueError(f"Input hashes disagree in {sid}")
    prior = pd.read_parquet(archived, filters=[("panel", "==", "score"), ("null", "==", "N0")])
    merged = frame.merge(prior, on=MASK, validate="one_to_one")
    if len(merged) != len(prior) or len(prior) != len(frame) or not (merged.status == "ok").all():
        raise ValueError(f"Archived remedy comparison incomplete in {sid}")
    exp, panel = _prepare(path, config)
    if (not panel or panel != info["scores"] or exp.seed != info["seed"]
            or exp.s.n != info["eligible"]):
        raise ValueError(f"Section or score panel drift in {sid}")
    ids = frame[SECTION].iloc[0].to_dict()
    tables["panels"].extend(dict(**ids, **entry) for entry in panel)
    section_seed = key(config["seed"], ds, sid)
    scores = exp.focus[:, len(exp.selected):].astype(np.int64)
    if scores.shape != (exp.s.n, len(panel)) or (scores.data < 0).any():
        raise ValueError(f"Invalid panel or counts in {sid}")
    for _, group in merged.groupby("size", sort=True):
        _evaluate(group, exp, scores, templates, section_seed, tables)


def _summary(masks, keys):
    for fields, part in masks.groupby([*keys, "method"], sort=True):
        ids = dict(zip([*keys, "method"], fields))
        ok = part[part.status == "ok"]
        counts = {col: int(ok[col].sum()) for col in ["tests", "before", "after", "gained", "lost"]}
        net = counts["gained"] - counts["lost"]
        if net != counts["after"] - counts["before"]:
            raise ValueError("Inconsistent transition counts")
        rates = {name+"_rate": count/counts["tests"] if counts["tests"] else np.nan
                 for name, count in dict(**counts, net=net).items() if name != "tests"}
        yield dict(**ids, targets=len(part), available=len(ok), unavailable=len(part)-len(ok),
                   sections=len(ok[SECTION].drop_duplicates()), strata=len(ok[STRATUM].drop_duplicates()),
                   **counts, net=net, **rates, same_set=int(ok.same_set.sum()),
                   shared_fraction=(ok.shared_cells / (DRAWS*ok["size"])).mean())


def run(root=ROOT):
    checks = synthetic_checks()
    print("Synthetic checks passed", checks, flush=True)
    config = yaml.safe_load((root / "config.yaml").read_text(encoding="utf-8"))
    if (config["mc_draws"] != DRAWS or config["alpha"] != .05
            or tuple(nulls.EFFECTS) != (.05, .1, .2, .4)):
        raise ValueError("Requires the frozen 199-draw, 5% design and all original effects")
    out = root / "results/revision/known_law"
    out.mkdir(exist_ok=True, parents=True)
    files = [root / name for name in [
        "config.yaml", "reports/revision/known_law_design.md", "results/admission.tsv",
        "results/gates/G2.json", "results/E3/tables/masks.parquet",
        "results/E4/tables/score_sensitivity_masks.parquet", "results/E1/tables/shape_templates.parquet"]]
    templates = pd.read_parquet(files[-1])
    files.extend(Path(__file__).with_name(name+".py") for name in (
        "revisit_known_law", "benchmark", "nulls", "revisit_remedy", "draw_sensitivity",
        "clones", "spill", "tests", "placement"))
    targets = _load_targets(root)
    tables = {name: [] for name in ("batches", "coverage", "masks", "verification", "panels")}
    for _, frame in targets.groupby(SECTION, sort=True):
        _section(root, config, frame, templates, tables, files)
        gc.collect()
    tables = {name: pd.DataFrame(items) for name, items in tables.items()}
    masks = tables.pop("masks")
    for name, keys in [("strata", STRATUM), ("section", SECTION), ("size", ["platform", "size"]),
                       ("platform", ["platform"])]:
        tables[name] = pd.DataFrame(_summary(masks, keys))
    if tables["batches"].seed.duplicated().any():
        raise ValueError("Repeated known-law batch seed")
    masks.to_parquet(out / "masks.parquet", index=False)
    for name, tab in tables.items():
        _tsv(tab, out / f"{name}.tsv")
    outputs = [out / "masks.parquet", *[out / f"{name}.tsv" for name in tables]]
    _json(out / "manifest.json", dict(
        seed=config["seed"], bank=DRAWS, batches_max=MAX_BATCHES, batch_requests=REQUESTS,
        nominal=config["alpha"], effect=EFFECT, synthetic=checks,
        inputs={p.relative_to(root).as_posix(): _sha(p) for p in files},
        outputs={p.name: _sha(p) for p in outputs}))
    print(tables["platform"].to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
