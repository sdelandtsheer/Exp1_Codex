"""Paired relocation, common rank tests and overlapping reference updates."""

import sys
import time
import numpy as np
import pandas as pd
from scipy.special import ndtr
from bank import record
from numba import njit
from bank import LOCK, LOCAL, Tissue, read, setup, launch, collect, draw, rank, rng, move, digest

B = LOCK["m2"][1]
CAP = LOCK["cap"]
EFFECTS = np.array(LOCK["effects"])
ARMS = ["N0", "N0z", "Regrow", "Oracle", "Rigid", "Native", "Reflect", "Field"]
CX = ["panel", "CD4", "CD8A", "MS4A1"]


def simulate(t, n, g, tag):
    """Stop at B accepted draws, always retaining a cap and proposal inventory."""
    out = []
    k = 0
    for i in range(CAP):
        a, count, _ = draw(t, n, g, i, "reference-" + tag)
        k += count
        if a is not None:
            out.append(a)
            if len(out) == B:
                break
    return (
        np.array(out, dtype=np.int32).reshape(len(out), -1) if out else np.empty((0, n), np.int32),
        i + 1,
        k,
    )


def local(t, a, r):
    # A conditional paired comparison. Select nearest depth bin, then distance.
    dist, q = t.tree.query(t.xy[a], k=min(len(a) * 3, t.n))
    used = set(a)
    out = []
    for i, v in enumerate(a):
        pool = q[i, (dist[i] > 0) & (dist[i] <= 2 * np.sqrt(len(a)))]
        if len(pool):
            order = np.argsort(np.abs(t.depth_bin[pool] - t.depth_bin[v]), kind="stable")
            z = next((pool[j] for j in order if pool[j] not in used), None)
        else:
            z = None
        if z is None:
            return np.empty((0, len(a)), np.int32)
        used.add(z)
        out.append(z)
    return np.where(r.integers(2, size=(B, len(a))), a, np.array(out))


@njit(nogil=True)
def score_bank(y, refs, lookup, increment):
    b, n = refs.shape
    out = np.zeros((b, 5, 4))
    overlap = 0
    for i in range(b):
        for j in range(n):
            v = refs[i, j]
            l = lookup[v]
            for f in range(4):
                out[i, 0, f] += y[v, f]
            if l >= 0:
                overlap += 1
                for e in range(1, 5):
                    for f in range(4):
                        out[i, e, f] += increment[e, l, f]
        for e in range(1, 5):
            for f in range(4):
                out[i, e, f] += out[i, 0, f]
    return out, overlap


def injections(t, a, g, i):
    r = rng(t.key, t.rule, len(a), g, "injection", i)
    add = r.poisson(EFFECTS[:, None, None] * t.smooth[a])
    return np.ascontiguousarray(np.concatenate([add.sum(2, keepdims=True), add], axis=2))


def score(t, a, refs, add, inc, method, random):
    sims, overlap = score_bank(t.y, refs, inc, add)
    obs = t.y[a, :4].sum(0) + add.sum(1)
    if method == "N0z":
        mu = t.mu + add.sum(1) * (len(a) / t.n)
        sd = np.sqrt(np.mean((sims - mu) ** 2, axis=0))
        v = 2 * ndtr(-np.divide(abs(obs - mu), sd, out=np.zeros_like(obs), where=sd > 0))
        fixed = 2 * ndtr(
            -np.divide(abs(obs - t.mu), sd[0], out=np.zeros_like(obs), where=sd[0] > 0)
        )
        pr = v[0, 0]
        tie = np.nan
    else:
        v = rank(obs, sims)
        fixed = rank(obs, sims[:, :1, :])
        equal = np.sum(sims[:, 0, 0] == obs[0, 0])
        tie = equal / len(refs)
        k = np.sum(sims[:, 0, 0] < obs[0, 0]) + random.integers(equal + 1)
        pr = min(1.0, 2 * (1 + min(k, len(refs) - k)) / (1 + len(refs)))
    return {
        **{
            f"{c}_{round(100 * e)}": v[j, h]
            for j, e in enumerate(EFFECTS)
            for h, c in enumerate(CX)
        },
        "frozen20": fixed[3, 0],
        "randomized": pr,
        "tied": tie,
        "overlap": overlap / (len(a) * len(refs)),
    }


@njit(nogil=True)
def contacts(near, idx, total, n):
    used = np.zeros(total, np.bool_)
    count = 0
    for i in range(len(idx)):
        for b in idx[i, n:]:
            used[b] = True
        for a in idx[i, :n]:
            for q in near[a]:
                count += used[q]
        for b in idx[i, n:]:
            used[b] = False
    return count / (n * len(idx) * 6)


def geometry(t, full, refs, n):
    def radius(x):
        return np.sqrt(np.var(x, axis=1).sum(1))

    pos = t.xy[refs[:, :n]]
    base = t.xy[full[:n]][None]
    metrics = {"radius_change": np.mean(abs(radius(pos) / max(radius(base)[0], 1e-12) - 1.0))}
    if refs.shape[1] == 2 * n and len(full) == 2 * n:
        delta = t.xy[full[:n]].mean(0) - t.xy[full[n:]].mean(0)
        movement = pos.mean(1) - t.xy[refs[:, n:]].mean(1)
        d = np.linalg.norm(delta)
        frac = abs(np.linalg.norm(movement, axis=1) - d) / max(d, 1e-12)
        obs = t.y[full[:n], 0].sum() - t.y[full[n:], 0].sum()
        ref = t.y[refs[:, :n], 0].sum(1) - t.y[refs[:, n:], 0].sum(1)
        metrics.update(
            spacing=d,
            spacing_change=frac.mean(),
            contrast=rank(obs, ref),
            contact=contacts(t.near, refs, t.n, n),
            initial_contact=contacts(t.near, full[None], t.n, n),
        )
    return metrics


def compare(t, folder, g, planned, full_arms):
    n = 100
    mats = np.load(folder / f"{t.rule}_{n}_{g}.npy")[:planned]
    if not (mats[:, 0] >= 0).any():
        return [], []
    outputs = []
    moves = []
    t.mu = t.y[:, :4].mean(0) * n
    t.ind = np.full(t.n, -1, np.int32)
    runs = {}
    for m, gen in [("N0", "scatter"), ("Regrow", "regrow"), ("Oracle", g)]:
        runs[m] = simulate(t, n, gen, m)
    runs["N0z"] = runs["N0"]
    for i, full in enumerate(mats):
        if full[0] < 0:
            continue
        a = full[:n]
        add = injections(t, a, g, i)
        t.ind[a] = np.arange(n)
        pos = t.xy[full]
        off = pos - pos[:n].mean(0)
        random = rng(t.key, t.rule, n, g, "anchors", i)
        anchors = random.integers(t.n, size=CAP)
        angles = random.uniform(0, 2 * np.pi, CAP)
        modes = {"Rigid": 0, "Reflect": 1, "Field": 2, "Rotate": 3, "Loose": 4}
        arms = ARMS.copy()
        if len(full) == n:
            arms.remove("Field")
        if full_arms and i < LOCK["probe"][0]:
            arms.extend(["Rotate", "Local"])
            if len(full) > n:
                arms.append("Loose")
        cache = {}
        for method in arms:
            rec = dict(rep=i, rule=t.rule, generator=g, method=method)
            if method in runs:
                q, count, proposals = runs[method]
                rec["attempts"] = count
                rec["proposals"] = proposals
            elif method == "Local":
                q = local(t, a, rng(t.key, t.rule, n, g, method, i))
                rec["attempts"] = 1
            elif method == "Native":
                q, attrs = cache["Rigid"]
                rec.update(attrs)
            else:
                mode = modes[method]
                width = 2 * n if mode in (2, 4) else n
                q, stats, status = move(
                    t.grid,
                    t.span,
                    off[:width],
                    anchors,
                    angles if mode == 3 else np.zeros(CAP),
                    mode,
                    n,
                    B,
                )
                attr = dict(
                    attempts=len(status),
                    pre_far=(status == 1).sum(),
                    hole=(status == 2).sum(),
                    post_far=(status == 3).sum(),
                    failed_digest=digest(status),
                )
                if len(q):
                    attr.update(
                        collisions=stats[:, 0].mean() / width,
                        far=stats[:, 1].mean() / width,
                        displacement=stats[:, 2].mean() / width,
                        max_shift=stats[:, 3].max(),
                    )
                if mode == 0:
                    cache["Rigid"] = (q, attr)
                rec.update(attr)
            threshold = LOCK["native_min"] if method == "Native" else B
            success = len(q) >= threshold
            reason = "ok" if success else ("local_shortfall" if method == "Local" else "cap")
            if len(q):
                rec.update(geometry(t, full, q, n))
                rec["draw_hash"] = digest(q)
            rec.update(draws=len(q), status=reason)
            moves.append(rec)
            if success:
                values = score(
                    t, a, q[:, :n], add, t.ind, method, rng(t.key, t.rule, n, g, "tie", i)
                )
                outputs.append(dict(rep=i, rule=t.rule, generator=g, method=method, **values))
        t.ind[a] = -1
    return outputs, moves


def work(row):
    key, donor, assay, split = row
    folder = LOCAL / key
    if split == "context" and not key.startswith("S2/"):
        return key + " M1 only"
    if (folder / "paired.ok").exists():
        return key + " cached"
    if not (folder / "bank.ok").exists():
        return key + " M1 pending"
    now = time.monotonic()
    data = read(key)
    focus = key in LOCK["focus"]
    todo = [("base", "compact", LOCK["m2"][0])]
    if focus:
        todo.extend([("base", g, 60) for g in ["diffuse", "swap"]])
    if key.startswith("S2/"):
        todo.extend([("base", g, 60) for g in ["M2", "M3", "KP0", "KP1"]])
        todo.extend([(r, "compact", 60) for r in ["expanded", "epithelial"]])
    tasks = []
    t = None
    for rule, g, k in todo:
        path = folder / f"{rule}_{g}_paired"
        if not path.with_suffix(".ok").exists():
            if t is None or rule != t.rule:
                t = Tissue(key, data, rule)
                setup(t)
            p, d = compare(t, folder, g, k, focus and g == "compact" and rule == "base")
            for name, rows in [("scores", p), ("moves", d)]:
                pd.DataFrame(rows).to_parquet(path.with_suffix("." + name), index=False)
            path.with_suffix(".ok").write_text("complete")
            print(key, rule, g, round(time.monotonic() - now, 1), "s", flush=True)
        tasks.append(path)
    for name in ["scores", "moves"]:
        tables = [pd.read_parquet(p.with_suffix("." + name)) for p in tasks]
        df = pd.concat(tables, ignore_index=True)
        df.assign(section=key, donor=donor, assay=assay, split=split).to_parquet(
            folder / (name + ".parquet"), index=False
        )
    record(folder, "paired", [folder / "scores.parquet", folder / "moves.parquet"])
    return key + " complete"


if __name__ == "__main__":
    launch(work, int(sys.argv[1]) if len(sys.argv) > 1 else 3)
    collect(["scores", "moves"])
