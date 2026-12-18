"""Directional growth, fit selection and within-field preservation diagnostics."""

import numpy as np
import pandas as pd
from bank import LOCK, LOCAL, RES, Tissue, read, setup, draw, grow, move, rank, rng
from compare import geometry
from analysis import save, estimate


def edge(t, pool, r):
    groups = []
    for j in range(2):
        for k in range(20):
            a = grow(t.near, t.dist, int(r.choice(pool)), 100, int(r.integers(2**32)))
            if len(a) == 100 and not (j and np.isin(a, groups[0]).any()):
                groups.append(a)
                break
        else:
            return None
    return np.concatenate(groups)


def alternate(t, n=100):
    r = rng(t.key, n, "stress")
    y = t.y[:, 0]
    q = np.stack([r.choice(t.n, n, replace=False) for _ in range(199)])
    banks = {"N0": y[q].sum(1)}
    if n == 100:
        pool = np.flatnonzero(t.bound <= np.median(t.bound))
        for law in ["EdgeOracle", "Regrow"]:
            bank = []
            for j in range(6000):
                t0 = (
                    edge(t, pool, r)
                    if law == "EdgeOracle"
                    else draw(t, n, "regrow", j, "stress")[0]
                )
                if t0 is not None:
                    bank.append(y[t0[:n]].sum())
                if len(bank) == 199:
                    break
            assert len(bank) == 199
            banks[law] = np.array(bank)
        observed = [edge(t, pool, rng(t.key, "edge-test", j)) for j in range(100)]
    else:
        observed = np.load(LOCAL / t.key / f"base_{n}_compact.npy")[:60]
    rows = []
    for i, full in enumerate(observed):
        row = dict(section=t.key, rep=i, size=n, scenario="edge" if n == 100 else "size")
        if full is None or full[0] < 0:
            rows.append(dict(row, status="failed"))
            continue
        a = full[:n]
        v = y[a].sum()
        off = t.xy[a] - t.xy[a].mean(0)
        anchors = r.integers(t.n, size=6000)
        for k, bank in banks.items():
            row[k] = rank(v, bank)
        for mode, method in enumerate(["Rigid", "Reflect"]):
            refs, _, _ = move(t.grid, t.span, off, anchors, np.zeros(6000), mode, n, 199)
            row[method] = rank(v, y[refs].sum(1)) if len(refs) == 199 else np.nan
        rows.append(dict(row, status="placed"))
    return rows


def independent(t, scores):
    rows = []
    n = 100
    y = t.y[:, 0]
    ref = scores.query(
        "section==@t.key and rule=='base' and generator=='compact' and method=='Reflect'"
    ).set_index("rep")
    for i, full in enumerate(np.load(LOCAL / t.key / "base_100_compact.npy")[:60]):
        a = t.xy[full]
        first = rng(t.key, t.rule, n, "compact", "anchors", i).integers(t.n, size=199)
        other = rng(t.key, "independent", i).integers(t.n, size=199)
        q, _, _ = move(t.grid, t.span, a - a[:n].mean(0), first, np.zeros(199), 4, n, 199)
        z, _, _ = move(t.grid, t.span, a[n:] - a[n:].mean(0), other, np.zeros(199), 1, n, 199)
        pv = rank(y[full[:n]].sum(), y[q[:, :n]].sum(1))
        assert np.isclose(pv, ref.loc[i, "panel_0"])
        for name, p in [("Loose", q), ("Independent", np.column_stack([q[:, :n], z]))]:
            duplicate = (np.diff(np.sort(p, axis=1), axis=1) == 0).any(1)
            rows.append(
                dict(
                    section=t.key,
                    rep=i,
                    method=name,
                    overlap=duplicate.mean(),
                    focal=pv,
                    **geometry(t, full, p, n),
                )
            )
    return rows


def main():
    s = pd.read_parquet(RES / "scores.parquet")
    field = []
    extra = []
    for key, donor, assay, split in LOCK["sections"]:
        if split != "test" and not key.startswith("S2/"):
            continue
        t = Tissue(key, read(key))
        setup(t)
        if split == "test":
            field += independent(t, s)
            extra += alternate(t)
        else:
            for n in [25, 400]:
                extra += alternate(t, n)
        print(key, flush=True)
    save(field, "vectors")
    save(extra, "stress")
    alternative = pd.DataFrame(extra)
    out = []
    for (n, key), a in alternative.groupby(["size", "section"]):
        for method in ["N0", "Rigid", "Reflect", "Regrow", "EdgeOracle"]:
            pv = a[method].dropna()
            if len(pv):
                out.append(
                    dict(
                        size=n,
                        method=method,
                        section=key,
                        generated=a.status.eq("placed").sum(),
                        planned=len(a),
                        tests=len(pv),
                        rate=(pv <= 0.05).mean(),
                    )
                )
    save(out, "stress_sections")
    d = pd.DataFrame(field)
    d["contrast_reject"] = d.contrast <= 0.05
    report = []
    for name, a in d.groupby("method"):
        for metric in [
            "spacing_change",
            "contact",
            "overlap",
            "contrast_reject",
            "initial_contact",
        ]:
            report.append(
                dict(method=name, metric=metric, **estimate(a.groupby("section")[metric].mean()))
            )
    for method, a in pd.DataFrame(out).query("size==100").groupby("method"):
        report.append(dict(method=method, metric="edge_rate", **estimate(a.rate)))
    save(report, "stress_summary")
    q = (
        s.query("split=='test' and rule=='base' and generator=='compact'")
        .pivot(index=["section", "donor", "rep"], columns="method", values="panel_0")
        .reset_index()
    )
    q["complete"] = q.Field.notna()
    rows = []
    for (section, donor, status), a in q.groupby(["section", "donor", "complete"]):
        row = dict(section=section, donor=donor, complete=status, masks=len(a))
        for method in ["N0", "Reflect", "Rigid", "Oracle", "Field"]:
            v = a[method].dropna()
            row[method] = (v <= 0.05).mean() if len(v) else np.nan
        if status:
            row["discordant"] = int(((a.Reflect <= 0.05) != (a.Field <= 0.05)).sum())
        rows.append(row)
    save(rows, "selection")
    save(
        [
            dict(
                method=method,
                status=state,
                masks=len(a),
                rejected=int((a[method] <= 0.05).sum()),
                rate=(a[method] <= 0.05).mean(),
                changes=int(((a.Reflect <= 0.05) != (a.Field <= 0.05)).sum()) if state else np.nan,
            )
            for state, a in q.groupby("complete")
            for method in ["N0", "Rigid", "Reflect", "Oracle", "Field"]
            if method != "Field" or state
        ],
        "selection_total",
    )


if __name__ == "__main__":
    main()
