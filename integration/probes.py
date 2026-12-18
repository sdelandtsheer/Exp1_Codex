"""Prespecified follow-ups to the initial geometry comparison."""

import itertools
import gzip
import numpy as np
import pandas as pd
from scipy import sparse
from bank import LOCK, LOCAL, draw, rank_many, rank
from tissue import Tissue, OLD, read, rng, PANEL
from compare import injections
from analysis import quantile_rule, call, estimate, save
from fetch import sha


def pathology():
    files = OLD / "data/revision/control"
    hashes = (
        pd.read_csv(OLD / "results/revision/control/sources.tsv", sep="\t").set_index("name").sha256
    )
    rows = []
    for section in ["A1", "B1", "C1", "D1", "E1", "F1", "G2", "H1"]:
        p = files / (section + ".tsv.gz")
        labels = files / (section + "_labeled_coordinates.tsv")
        assert hashes[p.name] == sha(p) and hashes[labels.name] == sha(labels)
        meta = pd.read_csv(labels, sep="\t").dropna(subset=["x", "y"])
        meta["spot"] = (
            meta.x.round().astype(int).astype(str) + "x" + meta.y.round().astype(int).astype(str)
        )
        data = []
        with gzip.open(p, "rt") as f:
            names = next(f).strip("\r\n").split("\t")[1:]
            miss = [g for g in PANEL[:3] if names.count(g) != 1]
            if miss:
                rows.append(dict(section=section, status="missing_" + "_".join(miss)))
                continue
            idx = [names.index(g) for g in PANEL[:3]]
            for line in f:
                k, raw = line.split("\t", 1)
                vals = np.fromstring(raw, sep="\t")
                assert len(vals) == len(names)
                data.append((k, vals.sum(), vals[idx].sum()))
        z = meta.merge(
            pd.DataFrame(data, columns=["spot", "total", "panel"]), on="spot", validate="one_to_one"
        )
        row = dict(section=section, status="eligible")
        for label, side in [("immune infiltrate", "immune"), ("invasive cancer", "cancer")]:
            q = z[(z.label == label) & (z.total > 0)]
            row[side + "_spots"] = len(q)
            row[side + "_total"] = q.total.sum()
            row[side + "_panel"] = q.panel.sum()
            row[side] = 1e4 * q.panel.sum() / q.total.sum() if len(q) else np.nan
            if not len(q):
                row["status"] = "no_" + side
        row["difference"] = row["immune"] - row["cancer"]
        rows.append(row)
    save(rows, "pathology")
    out = []
    for minimum in [1, 10]:
        x = np.array(
            [
                v["difference"]
                for v in rows
                if v["status"] == "eligible"
                and min(v["immune_spots"], v["cancer_spots"]) >= minimum
            ]
        )
        if len(x):
            null = np.array(list(itertools.product([-1, 1], repeat=len(x)))) @ x / len(x)
            out.append(
                dict(
                    minimum=minimum,
                    signs=len(null),
                    higher=int((x > 0).sum()),
                    p=(abs(null) >= abs(x.mean()) - 1e-10).mean(),
                    **estimate(x),
                )
            )
    save(out, "pathology_summary")


def indicator(x, n):
    k, m = x.shape
    return sparse.csr_matrix((np.ones(x.size), x.ravel(), np.arange(k + 1) * m), shape=(k, n))


def resolution(t, a):
    r = rng(t.key, "large")
    q = np.stack([r.choice(t.n, 100, replace=False) for _ in range(9999)]).astype("i4")
    y = t.y[:, 0]
    v = y[a].sum(1)
    z = y[q].sum(1)
    extra = np.array([injections(t, row, "compact", i)[3, :, 0] for i, row in enumerate(a)])
    # Construct with supplied row order. Do not rely on sorted CSR internals.
    inc = sparse.csr_matrix(
        (extra.ravel(), a.ravel(), np.arange(len(a) + 1) * 100), shape=(len(a), t.n)
    )
    gain = extra.sum(1)
    update = (inc @ indicator(q, t.n).T).toarray()
    p = rank_many(v[:, None], z[:, None], r)[0].ravel()
    alt = rank((v + gain)[:, None], z[None, :] + update, axis=1)
    h = quantile_rule(p)
    return dict(
        rejected=int((p <= 0.05).sum()),
        nominal=(alt <= 0.05).mean(),
        matched=call(alt, h).mean(),
        min_mass=(p == 2 / 10000).mean(),
        cut=h[0],
    )


def condition(t, a, gate):
    labels = t.depth_bin
    if gate:
        labels = 10 * ((t.x[:, 4] > 0).astype(int) + 2 * (t.x[:, 5] > 0)) + labels
    pools = {k: np.flatnonzero(labels == k) for k in np.unique(labels)}
    v = t.y[:, 0]
    vals = []
    for i, mask in enumerate(a):
        r = rng(t.key, "conditional", gate, i)
        refs = np.zeros(199)
        for k, m in zip(*np.unique(labels[mask], return_counts=True)):
            ids = pools[k]
            # Vectorized uniform proposals, resample rows containing duplicates.
            if len(ids) > 2 * m * m:
                picks = r.integers(len(ids), size=(199, m))
                bad = np.flatnonzero((np.diff(np.sort(picks, axis=1), axis=1) == 0).any(1))
                for j in bad:
                    picks[j] = r.choice(len(ids), m, replace=False)
                refs += v[ids[picks]].sum(1)
            else:
                refs += v[np.stack([r.choice(ids, m, replace=False) for _ in range(199)])].sum(1)
        vals.append(rank(v[mask].sum(), refs))
    return np.mean(np.array(vals) <= 0.05)


def precision(row):
    key, donor, _, split = row
    t = Tissue(key, read(key))
    masks = np.load(LOCAL / key / "base_100_compact.npy")
    assert (masks[:, 0] >= 0).all()
    first = masks[:200, :100]
    out = [dict(donor=donor, split=split, method="N0_high", n=len(first), **resolution(t, first))]
    for gate in [False, True]:
        rate = condition(t, first, gate)
        out.append(
            dict(
                donor=donor,
                split=split,
                method="DepthGate" if gate else "Depth",
                n=len(first),
                rejected=round(rate * len(first)),
            )
        )
    for g in ["compact", "regrow"]:
        for b in range(5):
            ref = []
            i = 0
            while len(ref) < 999 and i < 6000:
                a, _, _ = draw(t, 100, g, i, "probe" + str(b))
                if a is not None:
                    ref.append(a[:100])
                i += 1
            targets = masks[b * 200 : b * 200 + 200, :100]
            obs = t.y[targets, 0].sum(1)
            score = t.y[np.stack(ref), 0].sum(1)
            pv = rank_many(obs[:, None], score[:, None], rng(key, g, b))[0].ravel()
            out.append(
                dict(
                    donor=donor,
                    split=split,
                    method="Oracle" if g == "compact" else "Regrow",
                    n=len(obs),
                    batch=b,
                    attempted=i,
                    accepted=len(ref),
                    rejected=int((pv <= 0.05).sum()),
                )
            )
    df = pd.DataFrame(out)
    df["rate"] = df.rejected / df.n
    df.to_csv(LOCAL / key / "probes.tsv", sep="\t", index=False)
    print(key, "precision complete", flush=True)


def preprocess():
    output = []
    for key in ["S2/GSM7780153", "S2/GSM7780154"]:
        t = Tissue(key, read(key))
        r = rng(key, "preprocess")
        refs = np.stack([r.choice(t.n, 100, replace=False) for _ in range(999)])
        depth = t.x[:, -1]
        logged = np.log1p(t.y[:, 0] * np.median(depth[depth > 0]) / np.maximum(depth, 1))
        z = np.column_stack([t.y[:, 0], logged, t.y[:, 7]])
        for g in ["compact", "scatter"]:
            mask = np.load(LOCAL / key / f"base_100_{g}.npy")[:200, :100]
            mask = mask[mask[:, 0] >= 0]
            obs = z[mask].sum(1)
            for k in [199, 999]:
                bank = z[refs[:k]].sum(1)
                mu = z.mean(0) * 100
                p = rank_many(obs, bank, r)[0]
                ab = (1 + (abs(bank[None] - mu) >= abs(obs[:, None] - mu) - 1e-10).sum(1)) / (k + 1)
                for j, name in enumerate(["raw", "log_after_sum", "sum_after_log"]):
                    for method, pv in [("absolute", ab), ("inclusive", p)]:
                        output.append(
                            dict(
                                section=key,
                                method=method,
                                transform=name,
                                generator=g,
                                B=k,
                                n=len(obs),
                                rate=(pv[:, j] <= 0.05).mean(),
                                strict=(pv[:, j] < 0.05).mean(),
                            )
                        )
    save(output, "preprocess")


def main():
    pathology()
    preprocess()
    frames = []
    for row in LOCK["sections"]:
        if row[-1] == "context":
            continue
        path = LOCAL / row[0] / "probes.tsv"
        if not path.exists():
            precision(row)
        frames.append(pd.read_csv(path, sep="\t"))
    tab = pd.concat(frames)
    save(tab, "probes")
    report = []
    for name, q in tab[tab.split == "test"].groupby("method"):
        for metric in ["rate", "matched", "nominal", "min_mass"]:
            x = q.groupby("donor")[metric].mean().dropna()
            if len(x):
                report.append(dict(method=name, metric=metric, **estimate(x)))
    save(report, "probe_summary")


if __name__ == "__main__":
    main()
