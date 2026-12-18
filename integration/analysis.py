"""Aggregate inference by paired donor, not by subsampled cells or masks."""

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from bank import RES, LOCK, rng

SHIFTS = LOCK["holm"]
METHODS = ["N0", "N0z", "Regrow", "Oracle", "Rigid", "Native", "Reflect", "Field"]
KEY = ["section", "rule", "generator", "rep"]
FEATURES = ["panel", "CD4", "CD8A", "MS4A1"]
EFFECTS = [0, 5, 10, 20, 40]


def save(frame, name):
    frame = pd.DataFrame(frame)
    frame.to_csv(RES / (name + ".tsv"), sep="\t", index=False, lineterminator="\n")


def quantile_rule(values, weights=None, alpha=0.05):
    """First crossing, with a randomized boundary that attains the exact size."""
    x = np.asarray(values, float)
    if not len(x):
        return np.nan, np.nan
    w = np.ones(len(x)) if weights is None else np.asarray(weights, float)
    assert np.isfinite(x).all() and (w > 0).all()
    z, inv = np.unique(x, return_inverse=True)
    F = np.cumsum(np.bincount(inv, weights=w)) / w.sum()
    i = np.searchsorted(F, alpha)
    prev = F[i - 1] if i else 0
    return z[i], min(1.0, (alpha - prev) / (F[i] - prev))


def call(x, h):
    if np.isnan(h[0]):
        return np.full(len(x), np.nan)
    return (x < h[0]).astype(float) + h[1] * (x == h[0])


def ci(x, alpha=0.05):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 3:
        return np.nan, np.nan
    indices = rng("donor", len(x)).integers(len(x), size=(LOCK["bootstrap"], len(x)))
    return np.quantile(x[indices].mean(1), [alpha / 2, 1 - alpha / 2])


def estimate(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    lo, hi = ci(x)
    return dict(
        mean=x.mean() if len(x) else np.nan,
        lo=lo,
        hi=hi,
        donors=len(x),
        worst_high=max(x, default=np.nan),
        worst_low=min(x, default=np.nan),
    )


def adjust(p):
    p = np.asarray(p)
    order = np.argsort(p)
    out = np.zeros(len(p))
    out[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return out


def describe():
    s = pd.read_csv(RES / "sections.tsv", sep="\t")
    m = pd.read_csv(RES / "m1.tsv", sep="\t")
    p = pd.read_parquet(RES / "placements.parquet")
    assert not p.duplicated(KEY + ["size"]).any()
    assert p.loc[p.status == "ok", "hash"].str.len().eq(64).all()
    out = (
        p.groupby(["section", "donor", "rule", "generator", "size", "status"])
        .size()
        .reset_index(name="attempts")
    )
    save(out, "attrition")
    save(p.groupby(["generator", "size", "status"]).size().reset_index(name="attempts"), "failures")
    base = s.query("rule=='base'")
    count = [
        dict(
            subset=k,
            sections=len(v),
            eligible=v.eligible.sum(),
            total=v.total.sum(),
            donors=v[v.donor != "unknown"].donor.nunique(),
            unresolved=(v.donor == "unknown").sum(),
            platforms=v.assay.nunique(),
        )
        for k, v in [("all", base), *base.groupby("split"), *base.groupby("assay")]
    ]
    count[0].update(requests=len(p), placed=int((p.status == "ok").sum()))
    save(count, "inventory")
    main = m.query("rule=='base' and size==100 and generator in ['scatter','compact']")
    for split in ["train", "test"]:
        z = main[main.split == split]
        assert z.query("feature=='panel'").placed.eq(1000).all()
    rows = []
    for (sp, f, test), grp in main[main.split != "context"].groupby(["split", "feature", "test"]):
        for stat in [
            "rate",
            "randomized",
            "absolute",
            "same",
            "variance_ratio",
            "bias2",
            "moran",
            "ties",
            "boundary",
        ]:
            a = grp.pivot(index="donor", columns="generator", values=stat)
            for gen, x in [
                ("compact", a.compact),
                ("scatter", a.scatter),
                ("delta", a.compact - a.scatter),
            ]:
                if x.notna().any():
                    rows.append(
                        dict(
                            split=sp,
                            feature=f,
                            test=test,
                            metric=stat,
                            generator=gen,
                            **estimate(x),
                        )
                    )
    save(rows, "geometry")
    pairs = (
        main.query("feature=='panel'")
        .pivot(index=["split", "assay", "donor", "section"], columns="generator", values="rate")
        .reset_index()
    )
    pairs["delta"] = pairs.compact - pairs.scatter
    save(pairs, "paired_sections")
    test = pairs.query("split=='test'")
    save(
        [dict(omitted=k, delta=test.loc[test.donor != k, "delta"].mean()) for k in test.donor],
        "leaveout_geometry",
    )
    b = pd.read_csv(RES / "banks.tsv", sep="\t").query(
        "split=='test' and generator in ['compact','scatter']"
    )
    b["rate"] = b.rejected / b.placed
    b = b.pivot(index=["donor", "batch"], columns="generator", values="rate").reset_index()
    b["diff"] = b.compact - b.scatter
    save(b, "monte_carlo")
    save(
        [
            dict(
                mc_se=np.sqrt((b.groupby("donor")["diff"].var() / 5).sum()) / test.donor.nunique(),
                positive=int((test.delta > 0).sum()),
            )
        ],
        "precision",
    )
    return m


def strata(scores, moves, p):
    assert not scores.duplicated(KEY + ["method"]).any()
    assert not moves.duplicated(KEY + ["method"]).any()
    assert len(scores) == (moves.status == "ok").sum()
    assert (scores.panel_0 > 0).all() and (scores.panel_0 <= 1).all()
    sel = moves[KEY + ["method", "status", "draws"]]
    z = scores.merge(sel, how="left", on=KEY + ["method"], validate="one_to_one")
    assert z.status.eq("ok").all()
    assert z.loc[z.method != "Native", "draws"].eq(199).all()
    check = p.query("size==100")[KEY + ["status"]]
    assert (
        z.merge(check, on=KEY, how="left", suffixes=("", "_observed"))
        .status_observed.eq("ok")
        .all()
    )
    group = ["section", "donor", "split", "rule", "generator", "method"]
    a = moves.assign(n=moves.status.eq("ok").astype(int), none=moves.draws.eq(0).astype(int))
    summ = (
        a.groupby(group)
        .agg(
            generated=("n", "size"),
            usable=("n", "sum"),
            zero_draws=("none", "sum"),
            attempts=("attempts", "sum"),
            returned=("draws", "sum"),
            pre_far=("pre_far", "sum"),
            post_far=("post_far", "sum"),
            hole=("hole", "sum"),
        )
        .reset_index()
    )
    summ["planned"] = np.where(
        (summ.rule == "base") & (summ.generator == "compact") & summ.method.isin(METHODS), 200, 60
    )
    summ["failed_target"] = summ.planned - summ.generated
    summ["incomplete"] = summ.generated - summ.usable
    summ["coverage"] = summ.usable / summ.planned
    check = scores.assign(base=scores.panel_0 <= 0.05, high=scores.panel_20 <= 0.05)
    means = (
        check.groupby(group)
        .agg(
            rejected=("base", "sum"),
            rate=("base", "mean"),
            power=("high", "mean"),
            random=("randomized", lambda x: (x <= 0.05).mean()),
            tie=("tied", "mean"),
            overlap=("overlap", "mean"),
        )
        .reset_index()
    )
    save(summ.merge(means, on=group, how="left"), "coverage")
    diagnostics = [
        "collisions",
        "far",
        "displacement",
        "max_shift",
        "radius_change",
        "spacing",
        "spacing_change",
        "contact",
        "initial_contact",
    ]
    x = a[a.status == "ok"].copy()
    x["contrast_rate"] = x.contrast.le(0.05).where(x.contrast.notna()).astype(float)
    save(x.groupby(group)[diagnostics + ["contrast_rate"]].mean().reset_index(), "distortion")
    save(a.groupby(group + ["status"]).size().reset_index(name="masks"), "reference_failures")


def measure(df, feature):
    cols = [feature + "_" + str(e) for e in EFFECTS]
    train = df.query("split=='train'")
    transfer = quantile_rule(train[cols[0]], 1 / train.groupby("donor").rep.transform("size"))
    for donor, q in df.groupby("donor", sort=True):
        m = q[cols].to_numpy()
        decision = m <= 0.05
        matched = quantile_rule(m[:, 0])
        calibrated = call(m, matched)
        assert np.isclose(calibrated[:, 0].mean(), 0.05)
        for j, e in enumerate(EFFECTS):
            yield dict(
                donor=donor,
                split=q.split.iloc[0],
                effect=e,
                feature=feature,
                usable=len(m),
                coverage=len(m) / 200,
                positive=decision[:, j].sum(),
                nominal=decision[:, j].mean(),
                matched=calibrated[:, j].mean(),
                transferred=call(m[:, j], transfer).mean(),
                gains=int((~decision[:, 0] & decision[:, j]).sum()),
                losses=int((decision[:, 0] & ~decision[:, j]).sum()),
                match_cut=matched[0],
                match_weight=matched[1],
                train_cut=transfer[0],
                train_weight=transfer[1],
                train_donors=train.donor.nunique(),
                frozen=(q.frozen20 <= 0.05).mean() if e == 20 and feature == "panel" else np.nan,
            )


def transport(scores):
    """The main transfer domain has one section per donor."""
    d = scores.query("generator=='compact' and rule=='base' and split!='context'").copy()
    assert d.groupby("donor").section.nunique().max() == 1
    d["uid"] = d.donor + "_" + d.rep.astype(str)
    valid = {a: set(d.uid[d.method == a]) for a in METHODS}
    common = set.intersection(*valid.values())
    rows = []
    for arm in METHODS:
        for comparison, support in [("available", valid[arm]), ("common", common)]:
            for label, method in [("method", arm), ("paired_N0", "N0")]:
                test = d[(d.method == method) & d.uid.isin(support)]
                assert len(test) == len(support)
                for f in FEATURES:
                    for result in measure(test, f):
                        rows.append(dict(method=arm, scope=comparison, arm=label, **result))
    tab = pd.DataFrame(rows)
    save(tab, "curves")
    evals = tab[tab.split == "test"]
    test_ids = sorted(d.loc[d.split == "test", "donor"].unique())
    assert len(test_ids) == 13
    summaries = []
    keys = ["method", "scope", "arm", "feature", "effect"]
    for group, frame in evals.groupby(keys):
        for metric in ["nominal", "matched", "transferred", "frozen", "coverage"]:
            if frame[metric].isna().all():
                continue
            x = frame[metric]
            if metric == "coverage":
                x = frame.set_index("donor")[metric].reindex(test_ids, fill_value=0)
            summaries.append(dict(zip(keys, group), metric=metric, **estimate(x)))
    save(summaries, "performance")
    tests = []
    influence = []
    diffs = []
    for m in METHODS:
        sl = evals.query("method==@m and scope=='available' and feature=='panel'")
        for e in [0, 20]:
            for metric in ["nominal", "matched", "transferred"]:
                pairs = sl[sl.effect == e].pivot(index="donor", columns="arm", values=metric)
                delta = pairs.method - pairs.paired_N0
                diffs.append(dict(method=m, effect=e, metric=metric, **estimate(delta)))
                if not e and metric == "nominal":
                    if m in SHIFTS:
                        x = delta[delta != 0]
                        p = binomtest(int((x > 0).sum()), len(x)).pvalue if len(x) else 1.0
                        a, b = ci(delta, 0.05 / 3)
                        l, h = ci(pairs.method, 0.05 / 3)
                        minimum = (
                            sl[sl.effect == 0].coverage.min()
                            if len(delta) == len(test_ids)
                            else 0.0
                        )
                        tests.append(
                            dict(
                                method=m,
                                p=p,
                                nonzero=len(x),
                                negative=(x < 0).sum(),
                                donors=len(delta),
                                mean=delta.mean(),
                                lower=a,
                                upper=b,
                                baseline=pairs.method.mean(),
                                low=l,
                                high=h,
                                min_coverage=minimum,
                                qualifies=len(delta) == 13
                                and minimum >= 0.9
                                and l >= 0.03
                                and h <= 0.07,
                            )
                        )
                    for donor in pairs.index:
                        influence.append(
                            dict(
                                method=m,
                                omitted=donor,
                                error=pairs.method.drop(donor).mean(),
                                delta=delta.drop(donor).mean(),
                            )
                        )
    save(diffs, "differences")
    save(influence, "influence")
    tests = pd.DataFrame(tests)
    assert len(tests) == 3
    tests["holm"] = adjust(tests.p)
    save(tests, "holm")
    rates = evals.query("scope=='available' and arm=='method' and feature=='panel' and effect==0")
    bands = (
        rates.assign(
            inner=rates.nominal.between(0.03, 0.07), outer=rates.nominal.between(0.02, 0.10)
        )
        .groupby("method")
        .agg(
            within_3_7=("inner", "sum"),
            within_2_10=("outer", "sum"),
            total=("donor", "nunique"),
            below_90=("coverage", lambda x: (x < 0.9).sum()),
            usable=("usable", "sum"),
        )
        .reset_index()
    )
    bands["unavailable"] = len(test_ids) - bands.total
    bands["below_90"] += bands.unavailable
    save(bands, "bands")
    # Rejection-frequency ROC with within-donor randomization at boundary ties.
    rocs = []
    for method in METHODS:
        v = d[(d.split == "test") & (d.method == method) & d.uid.isin(common)]
        for donor, u in v.groupby("donor"):
            for alpha in np.arange(1, 21) / 100:
                h = quantile_rule(u.panel_0, alpha=alpha)
                rocs.append(
                    dict(
                        method=method,
                        donor=donor,
                        alpha=alpha,
                        detection=call(u.panel_20.to_numpy(), h).mean(),
                        targets=len(u),
                    )
                )
    save(rocs, "roc")


if __name__ == "__main__":
    import sys

    describe()
    if "--geometry" not in sys.argv:
        scores = pd.read_parquet(RES / "scores.parquet")
        moves = pd.read_parquet(RES / "moves.parquet")
        strata(scores, moves, pd.read_parquet(RES / "placements.parquet"))
        transport(scores)
