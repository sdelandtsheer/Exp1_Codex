"""Post-review independent replay. Only aggregate outputs are written here."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.special import log_ndtr, ndtr


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / "results"
LOCAL = ROOT / "local"
METHODS = ("N0", "N0z", "Regrow", "Oracle", "Rigid", "Native", "Reflect", "Field")
EFFECTS = (0, 5, 10, 20, 40)
ALPHA = 0.05
SIZE = 100
N = 200


def stream(*items):
    key = "|".join(map(str, (20261218, *items))).encode("utf-8")
    return np.random.default_rng(int(hashlib.sha256(key).hexdigest()[:16], 16))


def checksum(a):
    return hashlib.sha256(a.tobytes(order="C")).hexdigest()


def directed_ranks(obs, refs):
    """Last axis indexes reference draws. Signs -1 and +1 denote rejecting tails."""
    refs = np.asarray(refs)
    if not refs.shape[-1]:
        raise ValueError("No reference draws")
    v = np.asarray(obs)[..., None]
    below = np.count_nonzero(refs <= v, axis=-1)
    above = np.count_nonzero(refs >= v, axis=-1)
    b = refs.shape[-1]
    p = np.minimum(1.0, 2 * (1 + np.minimum(below, above)) / (b + 1))
    sign = np.where(p <= ALPHA, np.where(below < above, -1, 1), 0)
    return p, sign, below, above


def randomized_ranks(below, above, b, rng):
    """Random tie slot and exact probability of rejection conditional on the tied slots."""
    lo, hi = b - above, below
    r = rng.integers(lo, hi + 1)
    p = np.minimum(1.0, 2 * (1 + np.minimum(r, b - r)) / (b + 1))
    # 2*(slot+1)/(b+1) <= 1/20. Endpoints are inclusive.
    end = (b + 1) // 40 - 1
    left = np.maximum(0, np.minimum(hi, end) - lo + 1)
    right = np.maximum(0, hi - np.maximum(lo, b - end) + 1)
    return p, (left + right) / (hi - lo + 1)


def normal(z):
    """Return probabilities on ordinary and log10 scales, and signed nominal decisions."""
    z = np.asarray(z)
    logp = np.log(2.0) + log_ndtr(-np.abs(z))
    sign = np.where(logp <= np.log(ALPHA), np.sign(z), 0).astype(int)
    return 2 * ndtr(-np.abs(z)), logp / np.log(10.0), sign


def breast(section):
    """Use CSC feature-by-barcode counts, independent of the primary CSR reader."""
    _, gsm = section.split("/")
    (matrix,) = (LOCAL / "geo").glob(gsm + "*.h5")
    (coords,) = (LOCAL / "geo").glob(gsm + "*.parquet.gz")
    with h5py.File(matrix, "r") as f:
        g = f["matrix"]
        names = g["features/name"].asstr()[:]
        labels = ["EPCAM", "KRT8", "CD4", "CD8A", "MS4A1"]
        idx = [np.flatnonzero(names == gene).item() for gene in labels]
        assert np.all(g["features/feature_type"].asstr()[:][idx] == "Gene Expression")
        x = sparse.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                              shape=tuple(g["shape"][:]))[idx].toarray().T
        ids = g["barcodes"].asstr()[:]
    with gzip.open(coords, "rb") as f:
        frame = pd.read_parquet(io.BytesIO(f.read()), columns=["cell_id", "x_centroid", "y_centroid"])
    frame.index = frame.cell_id.astype(str)
    assert pd.Index(ids).is_unique and frame.index.is_unique
    keep = (x[:, :2] > 0).any(axis=1)
    xy = frame.loc[ids[keep], ["x_centroid", "y_centroid"]].to_numpy(float)
    distances, neighbors = cKDTree(xy).query(xy, k=8)
    assert np.all(distances[:, 1] > 0) and np.all(distances[:, 6] < distances[:, 7])
    genes = x[keep, 2:].astype(np.int64)
    smooth = genes[neighbors[:, :7]].mean(axis=1)
    return genes.sum(axis=1), smooth, float(np.median(distances[:, 1]))


def targets(section, generator, n_cells, placements):
    path = LOCAL / "jobs" / section / f"base_100_{generator}.npy"
    arr = np.load(path, allow_pickle=False)
    assert arr.shape == (1000, 200 if generator == "compact" else 100)
    assert 0 <= arr.min() and arr.max() < n_cells
    assert np.all(np.diff(np.sort(arr, axis=1), axis=1) > 0)
    keys = placements.query("section == @section and generator == @generator").sort_values("rep")
    np.testing.assert_array_equal(keys.rep, np.arange(1000))
    assert keys.status.eq("ok").all()
    members = np.sort(arr.reshape(1000, -1, SIZE), axis=-1).astype("<i4")
    assert keys["hash"].tolist() == [checksum(row) for row in members]
    return arr[:, :SIZE]


def primary(row, panel, placements, batches, m1):
    section = row.section
    bank = []
    for k in range(5):
        rng = stream(section, "base", SIZE, "N0", "M1", k)
        bank.append(np.array([panel[rng.choice(len(panel), SIZE, replace=False)].sum()
                              for _ in range(999)]))
    output = []
    for g in ("scatter", "compact"):
        masks = targets(section, g, len(panel), placements)
        z = panel[masks].sum(axis=1).reshape(5, N)
        p, signs, low, high = directed_ranks(z, np.array(bank)[:, None, :])
        randomized, expected = [], []
        for i in range(5):
            r, e = randomized_ranks(low[i], high[i], 999, stream(section, "base", SIZE, g, "ties", i))
            randomized.append(r)
            expected.append(e)
        ties = low + high - 999
        src = batches.query("section == @section and generator == @g").sort_values("batch")
        np.testing.assert_array_equal(src.rejected, (p <= ALPHA).sum(axis=1))
        assert src.placed.eq(N).all()
        (v,) = m1.query("section == @section and generator == @g and feature == 'panel'").itertuples()
        rp = np.asarray(randomized)
        assert v.placed == 1000 and v.rejected == np.count_nonzero(signs)
        np.testing.assert_allclose([v.rate, v.randomized, v.ties],
                                   [(p <= ALPHA).mean(), (rp <= ALPHA).mean(), ties.mean()/999],
                                   rtol=0, atol=1e-12)
        output.append(dict(split=row.split, donor=row.donor, generator=g, tested=z.size,
                           lower=int((signs < 0).sum()), upper=int((signs > 0).sum()),
                           rejected=int(np.count_nonzero(signs)), rate=float(np.mean(signs != 0)),
                           tied_targets=int((ties > 0).sum()), tie_fraction=float(ties.mean()/999),
                           randomized=int((rp <= ALPHA).sum()), expected_random_rate=np.mean(expected)))
    return output, masks[:N]


def primary_tables(rows, boot):
    donor = pd.DataFrame(rows)
    out, estimates = [], {}
    source = pd.read_csv(RESULTS / "geometry.tsv", sep="\t")
    for (split, g), t in donor.groupby(["split", "generator"]):
        counts = t[["tested", "lower", "upper", "rejected", "tied_targets", "randomized"]].sum()
        out.append(dict(split=split, generator=g, donors=len(t), **counts.to_dict(),
                        rate=t.rate.mean(), lower_share=counts.lower/counts.rejected,
                        tie_fraction=t.tie_fraction.mean(), randomized_rate=counts.randomized/counts.tested,
                        expected_random_rate=t.expected_random_rate.mean()))
    for sp, t in donor.groupby("split"):
        a = t.pivot(index="donor", columns="generator", values="rate")
        delta = (a.compact-a.scatter).to_numpy()
        idx = stream("donor", len(delta)).integers(len(delta), size=(boot, len(delta)))
        lo, hi = np.percentile(delta[idx].mean(axis=1), [2.5, 97.5])
        ref = source.query("split==@sp and feature=='panel' and metric=='rate' and generator=='delta'")
        np.testing.assert_allclose(ref[["mean", "lo", "hi"]].to_numpy(), [[delta.mean(), lo, hi]],
                                   rtol=0, atol=1e-12)
        estimates[sp] = dict(donors=len(delta), mean=delta.mean(), low=lo, high=hi,
                             positive=int((delta > 0).sum()))
    return donor, pd.DataFrame(out), estimates


def overlap_totals(positions, refs, add, baseline):
    """A member can enter many reference rows. Scatter each addition into all those rows."""
    row, col = np.nonzero(positions[refs] >= 0)
    totals = np.broadcast_to(baseline[:, None], (len(refs), len(add))).copy()
    np.add.at(totals, row, add[:, positions[refs[row, col]]].T)
    return totals


def replay(row, panel, smooth, masks, scores, moves):
    section = row.section
    refs = np.stack([stream(section, "base", SIZE, "scatter", "reference-N0", i).choice(
        len(panel), SIZE, replace=False) for i in range(199)]).astype("<i4")
    meta = moves.query("section==@section and method=='N0'")
    assert len(meta) == N and meta.draw_hash.eq(checksum(refs)).all()
    baseline = panel[refs].sum(axis=1)
    fields = [f"panel_{e}" for e in EFFECTS]
    by_method = {}
    for method in ("N0", "N0z"):
        q = scores.query("method==@method and section==@section").sort_values("rep")
        np.testing.assert_array_equal(q.rep, np.arange(N))
        by_method[method] = q[fields].to_numpy()
    positions = np.full(len(panel), -1, dtype=int)
    effects = np.array(EFFECTS, dtype=float) / 100
    n0, n0z, logp, tied, random, additions = [], [], [], [], [], []
    signs = {k: [] for k in by_method}
    for i, mask in enumerate(masks):
        rng = stream(section, "base", SIZE, "compact", "injection", i)
        rate = effects[:, None, None] * smooth[mask]
        add = rng.poisson(rate).sum(axis=2)
        delta = add.sum(axis=1)
        observed = panel[mask].sum() + delta
        positions[mask] = np.arange(SIZE)
        ref = overlap_totals(positions, refs, add, baseline)
        positions[mask] = -1
        assert np.all(observed - ref >= observed[0] - ref[:, :1])
        p, sign, low, high = directed_ranks(observed, ref.T)
        n0.append(p)
        signs["N0"].append(sign)
        tied.append((low[0] + high[0] - len(refs)) / len(refs))
        tie_rng = stream(section, "base", SIZE, "compact", "tie", i)
        random.append(randomized_ranks(low[0], high[0], len(refs), tie_rng)[0])
        mu = panel.mean() * SIZE + delta * (SIZE / len(panel))
        rms = np.sqrt(np.mean(np.square(ref - mu), axis=0))
        assert (rms > 0).all()
        pz, logs, direction = normal((observed-mu)/rms)
        n0z.append(pz)
        logp.append(logs)
        signs["N0z"].append(direction)
        additions.append([observed[0], rate[3].sum(), delta[3]])
    np.testing.assert_array_equal(n0, by_method["N0"])
    floored = np.asarray(n0z) == 0
    np.testing.assert_array_equal(floored, by_method["N0z"] == np.nextafter(0., 1.))
    np.testing.assert_allclose(np.asarray(n0z)[~floored], by_method["N0z"][~floored],
                               rtol=1e-11, atol=0)
    q = scores.query("method=='N0' and section==@section").sort_values("rep")
    np.testing.assert_array_equal(random, q.randomized)
    np.testing.assert_allclose(tied, q.tied)
    logs = np.asarray(logp)
    np.testing.assert_array_equal(logs <= np.log10(ALPHA), by_method["N0z"] <= ALPHA)
    base, expected, actual = np.asarray(additions).T
    inject = dict(donor=row.donor, split=row.split, n=len(masks), zero=int((actual == 0).sum()),
                  expected_added=expected.mean(), actual_added=actual.mean(),
                  expected_ratio=expected.sum()/base.sum(), actual_ratio=actual.sum()/base.sum())
    return {k: np.array(v) for k, v in signs.items()}, inject, logs


def transition(baseline, inject, before=None, after=None):
    """Signed changes, using the monotonicity of each overlap-adjusted permutation contrast."""
    hit0 = np.asarray(baseline) <= ALPHA
    hit1 = np.asarray(inject) <= ALPHA
    gain = ~hit0 & hit1
    loss = hit0 & ~hit1
    out = dict(baseline=int(hit0.sum()), post=int(hit1.sum()), gains=int(gain.sum()),
               losses=int(loss.sum()), gain_upper=int(gain.sum()), gain_lower=0,
               loss_lower=int(loss.sum()), loss_upper=0)
    if before is not None:
        np.testing.assert_array_equal(before != 0, hit0)
        np.testing.assert_array_equal(after != 0, hit1)
        out.update(gain_upper=int((gain & (after > 0)).sum()),
                   gain_lower=int((gain & (after < 0)).sum()),
                   loss_lower=int((loss & (before < 0)).sum()),
                   loss_upper=int((loss & (before > 0)).sum()),
                   base_lower=int((before < 0).sum()), base_upper=int((before > 0).sum()),
                   post_lower=int((after < 0).sum()), post_upper=int((after > 0).sum()),
                   lower_to_upper=int(((before < 0) & (after > 0)).sum()))
    assert out["post"]-out["baseline"] == out["gains"]-out["losses"]
    return out


def boundary(p, injected):
    """Exact 5% empirical ROC interpolation using integer ranks, including endpoint ties."""
    a = np.asarray(p)
    b = np.asarray(injected)
    if not len(a) or len(a) != len(b):
        raise ValueError("A nonempty paired sample is required")
    threshold = np.sort(a)[(len(a)-1)//20]
    below = int((a < threshold).sum())
    equal = int((a == threshold).sum())
    weight = (len(a)-20*below)/(20*equal)
    assert 0 < weight <= 1
    return dict(cut=threshold, weight=weight, interpolated=int(weight < 1),
                distinct=len(np.unique(a)), boundary_n=equal, strict=below/len(a),
                through=(below+equal)/len(a), step=equal/len(a),
                matched=((b < threshold).sum()+weight*(b == threshold).sum())/len(b))


def direction_tables(sections, scores, signs):
    effects = [f"panel_{e}" for e in EFFECTS]
    details, resolution = [], []
    for row in sections.itertuples():
        donor = row.donor
        data = scores[scores.donor == donor].sort_values("rep")
        # A mask must have one score in every arm for the common-support comparison.
        eligible = data.groupby("rep").method.nunique()
        common = set(eligible.index[eligible == len(METHODS)])
        for method in METHODS:
            sub = data[data.method == method]
            for scope in ("available", "common"):
                q = sub if scope == "available" else sub[sub.rep.isin(common)]
                meta = dict(split=row.split, donor=donor, method=method, scope=scope,
                            planned=N, usable=len(q), missing=N-len(q))
                if not len(q):
                    resolution.append(meta)
                    for e in EFFECTS[1:]:
                        details.append(dict(**meta, effect=e))
                    continue
                p = q[effects].to_numpy()
                empirical = boundary(p[:, 0], p[:, 3])
                tie = {}
                if method != "N0z":
                    tie = dict(any_tie=q.tied.gt(0).mean(), tie_fraction=q.tied.mean(),
                               randomized=q.randomized.le(ALPHA).mean(), p_floor=2/200)
                resolution.append(dict(**meta, **empirical, **tie))
                s = signs[donor][method][q.rep.to_numpy()] if method in signs[donor] else None
                for j, e in enumerate(EFFECTS[1:], 1):
                    bounds = () if s is None else (s[:, 0], s[:, j])
                    rec = transition(p[:, 0], p[:, j], *bounds)
                    if method == "N0":
                        assert rec["gain_lower"] == rec["loss_upper"] == 0
                    details.append(dict(**meta, effect=e, **rec,
                                        baseline_rate=rec["baseline"]/len(q), post_rate=rec["post"]/len(q),
                                        gain_rate=rec["gains"]/len(q), loss_rate=rec["losses"]/len(q)))
    changes = pd.DataFrame(details)
    boundaries = pd.DataFrame(resolution)
    keys = ["split", "scope", "method"]
    amounts = ["planned", "usable", "missing", "baseline", "post", "gains", "losses",
               "gain_upper", "gain_lower", "loss_lower", "loss_upper", "base_lower",
               "base_upper", "post_lower", "post_upper", "lower_to_upper"]
    rates = ["baseline_rate", "post_rate", "gain_rate", "loss_rate"]
    g = changes.groupby(keys + ["effect"])
    summary = g[amounts].sum(min_count=1).join(g[rates].mean())
    summary["planned_donors"] = g.size()
    summary["donors"] = g.post.count()
    summary["net_rate"] = summary.post_rate - summary.baseline_rate
    h = boundaries.groupby(keys)
    metrics = ["distinct", "strict", "through", "step", "matched", "any_tie", "tie_fraction", "randomized"]
    res = h[metrics].mean().join(h[["planned", "usable", "missing", "interpolated"]].sum())
    res["donors"] = h.cut.count()
    res["planned_donors"] = h.size()
    res["min_usable"] = h.usable.min()
    res["min_step"] = h.step.min()
    res["max_step"] = h.step.max()
    res["min_cut"] = h.cut.min()
    res["max_cut"] = h.cut.max()
    return changes, summary.reset_index(), boundaries, res.reset_index()


def compare_outputs(changes, boundaries):
    curves = pd.read_csv(RESULTS / "curves.tsv", sep="\t")
    curves = curves.query("feature=='panel' and arm=='method' and effect > 0")
    keys = ["donor", "split", "method", "scope"]
    exact = changes[changes.usable > 0].merge(curves, on=keys+["effect"], validate="1:1",
                                              suffixes=("", "_source"))
    assert len(exact) == len(curves) == changes.usable.gt(0).sum()
    for k in ("gains", "losses", "usable"):
        np.testing.assert_array_equal(exact[k], exact[k+"_source"])
    np.testing.assert_array_equal(exact.post, exact.positive)
    cuts = boundaries[boundaries.usable > 0].merge(curves[curves.effect == 20], on=keys,
                                                  validate="1:1", suffixes=("", "_source"))
    assert len(cuts) == boundaries.usable.gt(0).sum()
    np.testing.assert_allclose(cuts[["matched", "cut", "weight"]].to_numpy(),
                               cuts[["matched_source", "match_cut", "match_weight"]].to_numpy(),
                               rtol=0, atol=1e-12)
    roc = pd.read_csv(RESULTS / "roc.tsv", sep="\t")
    roc = roc[np.isclose(roc.alpha, ALPHA)]
    comparison = cuts.query("scope=='common' and split=='test'").merge(
        roc, on=["method", "donor"], validate="1:1")
    assert len(comparison) == len(roc)
    np.testing.assert_array_equal(comparison.usable, comparison.targets)
    np.testing.assert_allclose(comparison.matched, comparison.detection, atol=1e-12, rtol=0)


def check_probabilities(scores, replay_logp):
    columns = [f"{g}_{e}" for g in ("panel", "CD4", "CD8A", "MS4A1") for e in EFFECTS]
    fields = columns + ["randomized", "frozen20"]
    out = []
    for method, frame in scores.groupby("method"):
        x = frame[fields].to_numpy()
        if not (np.isfinite(x).all() and (x > 0).all() and (x <= 1).all()):
            raise ValueError(f"Invalid probabilities for {method}")
        floored = x == np.nextafter(0., 1.)
        np.testing.assert_array_equal(floored.sum(axis=1), frame.tail_underflows)
        z = int(floored.sum())
        normal_tail = method == "N0z"
        if not normal_tail:
            assert z == 0
        else:
            subset = frame.query("split!='context' and rule=='base' and generator=='compact'")
            primary = subset[[f"panel_{e}" for e in EFFECTS]].to_numpy()
            assert z == int((primary == np.nextafter(0., 1.)).sum()) and np.isfinite(replay_logp).all()
        out.append(dict(method=method, scope="all", evaluated_rows=len(frame),
                        probabilities=x.size, zeros=int((x == 0).sum()), floored=z,
                        minimum_positive=x.min(),
                        floor_columns=",".join(frame[fields].columns[floored.any(axis=0)]),
                        min_primary_log10_p=replay_logp.min() if normal_tail else np.nan,
                        changed_nominal_calls=0 if normal_tail else np.nan))
    return pd.DataFrame(out)


def run():
    lock = json.loads((ROOT / "design/lock.json").read_text(encoding="utf-8"))
    assert lock["m1"] == [1000, 999, 5] and lock["m2"] == [N, 199]
    assert lock["alpha"] == ALPHA and lock["seed"] == 20261218
    np.testing.assert_allclose(lock["effects"], np.array(EFFECTS)/100)
    assert lock["markers"] == ["CD4", "CD8A", "MS4A1"]
    sections = pd.read_csv(RESULTS / "sections.tsv", sep="\t").query("split!='context'")
    assert set(zip(sections.section, sections.donor, sections.split)) == {
        (s, d, k) for s, d, _, k in lock["sections"] if k != "context"}
    assert sections.donor.is_unique and len(sections) == 17
    placements = pd.read_parquet(RESULTS / "placements.parquet")
    m1 = pd.read_csv(RESULTS / "m1.tsv", sep="\t")
    batches = pd.read_csv(RESULTS / "banks.tsv", sep="\t")
    scores = pd.read_parquet(RESULTS / "scores.parquet")
    moves = pd.read_parquet(RESULTS / "moves.parquet")
    keys = ["section", "rule", "generator", "rep", "method"]
    paired = scores[keys].merge(moves.loc[moves.status == "ok", keys], on=keys, how="outer",
                                validate="1:1", indicator=True)
    assert paired["_merge"].eq("both").all()
    selector = "split!='context' and rule=='base' and generator=='compact' and method in @METHODS"
    data = scores.query(selector)
    meta = moves.query(selector)
    assert data.donor.isin(sections.donor).all()
    assert len(meta) == len(sections)*N*len(METHODS) and meta.rep.between(0, N-1).all()
    assert meta.loc[meta.status == "ok", "draws"].eq(199).all()
    rows, signs, injections, logs = [], {}, [], []
    for row in sections.itertuples():
        panel, smooth, pitch = breast(row.section)
        assert len(panel) == row.eligible and np.isclose(pitch, row.pitch)
        summary, masks = primary(row, panel, placements, batches, m1)
        rows.extend(summary)
        signs[row.donor], added, logp = replay(row, panel, smooth, masks, data, meta)
        injections.append(added)
        logs.append(logp)
    m1_donor, m1_summary, paired = primary_tables(rows, lock["bootstrap"])
    m2_donor, m2, by_donor, resolution = direction_tables(sections, data, signs)
    compare_outputs(m2_donor, by_donor)
    numerical = check_probabilities(scores, np.stack(logs))
    injection_data = pd.DataFrame(injections)
    grouped = injection_data.groupby("split")
    means = ["expected_added", "actual_added", "expected_ratio", "actual_ratio"]
    injection_summary = grouped[["n", "zero"]].sum().join(grouped[means].mean())
    injection_summary["zero_rate"] = injection_summary.zero/injection_summary.n
    injection_summary["donors"] = grouped.size()
    outputs = {"m1_donor": m1_donor, "m1": m1_summary, "m2_donor": m2_donor, "m2": m2,
               "resolution_donor": by_donor, "resolution": resolution,
               "injections": injection_data, "injection_summary": injection_summary.reset_index(),
               "underflow": numerical}
    for name, table in outputs.items():
        for k in ("baseline", "post", "gains", "losses", "gain_upper", "gain_lower", "loss_lower",
                  "loss_upper", "base_lower", "base_upper", "post_lower", "post_upper", "lower_to_upper",
                  "distinct", "interpolated", "boundary_n", "changed_nominal_calls"):
            if k in table and (k != "distinct" or name == "resolution_donor"):
                table[k] = table[k].astype("Int64")
        table.to_csv(HERE / f"{name}.tsv", index=False, sep="\t", lineterminator="\n", float_format="%.14g")
    report = dict(m1_paired=paired, m1_verified=int(m1_donor.tested.sum()),
                  m1_batches=5*len(m1_donor), m2_replayed_masks=N*len(sections),
                  m2_replayed_panel_probabilities=2*N*len(sections)*len(EFFECTS),
                  m2_all_scored_rows=len(scores), m2_checked_probabilities=int(numerical.probabilities.sum()),
                  m2_table_checks=["nominal", "gains", "losses", "5% boundary", "5% ROC"],
                  decision="Descriptive audit. Locked tests and criteria retained.")
    (HERE / "verification.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8", newline="\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    run()
