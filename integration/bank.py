"""Generate immutable masks and M1 summaries, without historical imports."""

import json
import time
import sys
import hashlib
import numpy as np
import pandas as pd
from scipy.special import ndtr
from moves import grid, move, grow
from tissue import Tissue, read, rng, I, FEATURES, digest, templates

LOCK = json.loads((I / "design/lock.json").read_text())
LOCAL = I / "local/jobs"
RES = I / "results"


def group(t, n, r):
    for attempt in range(1, 21):
        a = grow(t.near, t.dist, int(r.integers(t.n)), n, int(r.integers(2**32)))
        if len(a) == n:
            return a, attempt
    return None, 20


def field(t, n, r, one=False):
    a, k = group(t, n, r)
    if a is None:
        return None, k, "component"
    if one:
        return a, k, "ok"
    for j in range(1, 21):
        b = grow(t.near, t.dist, int(r.integers(t.n)), n, int(r.integers(2**32)))
        if len(b) == n and not np.isin(b, a).any():
            return np.r_[a, b], k + j, "ok"
    return None, k + 20, "joint_fit"


def change(t, a, g, r):
    a = a.copy()
    n = len(a)
    k = round(n * (0.25 if g == "diffuse" else 0.10))
    candidates = np.arange(n)
    if g == "swap":
        candidates = candidates[(~np.isin(t.near[a], a)).any(1)]
    avoid = set(a)
    changes = 0
    for j in r.permutation(candidates):
        pool = t.near[a[j]] if g == "swap" else t.tree.query_ball_point(t.xy[a[j]], 10)
        for z in r.permutation(pool):
            if z not in avoid:
                a[j] = z
                avoid.add(z)
                changes += 1
                break
        if changes == k:
            return a
    return None


def draw(t, n, g, rep, role="target"):
    r = rng(t.key, t.rule, n, g, role, rep)
    if g == "scatter":
        return r.choice(t.n, n, replace=False).astype("i4"), 1, "ok"
    if g in ("compact", "regrow", "diffuse", "swap"):
        a, k, reason = field(t, n, r, g != "compact")
        if a is not None and g in ("diffuse", "swap"):
            a = change(t, a, g, r)
            if a is None:
                reason = "no_neighbours"
        return a, k, reason
    shape = t.shapes.get((g, n))
    if shape is None:
        return None, 0, "template_size"
    pts = shape[r.choice(len(shape), n, replace=False)]
    q, _, stat = move(
        t.grid,
        t.span,
        pts - pts.mean(0),
        r.integers(t.n, size=200),
        r.uniform(0, 2 * np.pi, 200),
        3,
        n,
        1,
    )
    if len(q) == 0:
        return None, len(stat), "template_fit"
    return q[0], len(stat), "ok"


def target(t, n, g, k, folder):
    rows = []
    width = n * (2 if g == "compact" else 1)
    mat = np.full((k, width), -1, np.int32)
    for i in range(k):
        a, m, s = draw(t, n, g, i)
        sha = ""
        if a is not None:
            assert len(np.unique(a)) == width and min(a) >= 0 and max(a) < t.n
            mat[i] = a
            sha = digest(np.sort(a.reshape(-1, n), axis=1).astype("<i4"))
        rows.append((t.rule, n, g, i, m, s, sha))
    path = folder / f"{t.rule}_{n}_{g}.npy"
    if path.exists():
        assert np.array_equal(mat, np.load(path)), "mask bank changed"
    else:
        np.save(path, mat)
    return mat, rows


def rank(obs, refs, axis=0):
    a = np.count_nonzero(refs <= obs + 1e-10, axis=axis)
    b = np.count_nonzero(refs >= obs - 1e-10, axis=axis)
    return np.minimum(1.0, 2 * (1 + np.minimum(a, b)) / (refs.shape[axis] + 1))


def rank_many(obs, refs, r):
    """Common bank, randomized ranks uniform on tied slots."""
    p = np.empty_like(obs, float)
    rp = np.empty_like(obs, float)
    ties = np.empty_like(obs, float)
    for j in range(obs.shape[1]):
        z = np.sort(refs[:, j])
        lo = np.searchsorted(z, obs[:, j] - 1e-10, "left")
        hi = np.searchsorted(z, obs[:, j] + 1e-10, "right")
        ties[:, j] = (hi - lo) / len(z)
        p[:, j] = np.minimum(1.0, 2 * (1 + np.minimum(hi, len(z) - lo)) / (1 + len(z)))
        k = r.integers(lo, hi + 1)
        rp[:, j] = np.minimum(1.0, 2 * (1 + np.minimum(k, len(z) - k)) / (1 + len(z)))
    return p, rp, ties


def base(t, n, b):
    if (n, b) not in t.banks:
        B = LOCK["m1"][1] if b >= 0 else LOCK["m2"][1]
        r = rng(t.key, t.rule, n, "N0", "M1", b)
        q = np.stack([r.choice(t.n, n, replace=False) for _ in range(B)])
        t.banks[n, b] = t.y[q].sum(1)
    return t.banks[n, b]


def summarize(t, n, g, mat):
    k = len(mat)
    obs = []
    batch = []
    B = 999 if k == 1000 else 199
    valid = np.flatnonzero(mat[:, 0] >= 0)
    if not len(valid):
        return [], []
    first = mat[valid, :n]
    z = t.y[first].sum(1)
    same = np.array([np.isin(t.near[a], a).mean() for a in first])
    mu = t.y.mean(0) * n
    vv = t.y.var(0) * n * (t.n - n) / (t.n - 1)
    p = np.empty_like(z)
    rp = p.copy()
    tie = p.copy()
    alt = p.copy()
    for b in np.unique(valid // 200):
        take = valid // 200 == b
        y = base(t, n, int(b) if k == 1000 else -1)
        p[take], rp[take], tie[take] = rank_many(z[take], y, rng(t.key, t.rule, n, g, "ties", b))
        absdiff = np.abs(y - mu)
        for h in range(z.shape[1]):
            alt[take, h] = (
                1 + B - np.searchsorted(np.sort(absdiff[:, h]), np.abs(z[take, h] - mu[h]) - 1e-10)
            ) / (B + 1)
        batch.append(
            dict(
                rule=t.rule,
                size=n,
                generator=g,
                batch=b,
                placed=int(take.sum()),
                rejected=int((p[take, 0] <= 0.05).sum()),
                bank=digest(y),
            )
        )
    for j, feature in enumerate(FEATURES):
        if feature == "nuclear" and not t.has_nucleus:
            continue
        x = t.y[:, j]
        center = x - x.mean()
        var = x.var()
        moran = np.mean(center[:, None] * center[t.near]) / var if var > 0 else np.nan
        var_ratio = z[:, j].var() / vv[j] if vv[j] > 0 else np.nan
        bias2 = (z[:, j].mean() - mu[j]) ** 2 / vv[j] if vv[j] > 0 else np.nan
        for test in ["T1", "rank_MC"] if feature == "ranks" else ["T2"]:
            v = p[:, j]
            if test == "T1":
                v = (
                    2 * ndtr(-np.abs(z[:, j] - mu[j]) / np.sqrt(vv[j]))
                    if vv[j] > 0
                    else np.ones(len(z))
                )
            ct = int((v <= 0.05).sum())
            prob = ct / len(z)
            obs.append(
                dict(
                    rule=t.rule,
                    size=n,
                    generator=g,
                    feature=feature,
                    test=test,
                    planned=k,
                    placed=len(z),
                    B=B,
                    rejected=ct,
                    rate=prob,
                    conditional_se=np.sqrt(prob * (1 - prob) / len(z)),
                    randomized=np.mean(rp[:, j] <= 0.05) if test != "T1" else np.nan,
                    ties=tie[:, j].mean(),
                    absolute=np.mean(alt[:, j] <= 0.05) if test != "T1" else np.nan,
                    constant=var == 0,
                    mean=x.mean(),
                    observed=z[:, j].mean() / n,
                    moran=moran,
                    variance_ratio=var_ratio,
                    bias2=bias2,
                    same=same.mean(),
                    boundary=t.bound[first].mean(),
                )
            )
    return obs, batch


def setup(t):
    t.banks = {}
    t.grid = grid(t.xy)
    t.shapes = templates() if t.key.startswith("S2/") else {}


def record(folder, stage, paths):
    hashes = {}
    for path in paths:
        with path.open("rb") as f:
            hashes[path.name] = hashlib.file_digest(f, "sha256").hexdigest()
    (folder / (stage + ".json")).write_text(json.dumps(hashes, sort_keys=True))
    (folder / (stage + ".ok")).write_text("complete")


def work(row):
    key, donor, assay, split = row
    folder = LOCAL / key
    folder.mkdir(exist_ok=True, parents=True)
    if (folder / "inclusive.ok").exists():
        return key + " cached"
    then = time.monotonic()
    data = read(key)
    obs = []
    batches = []
    records = []
    sections = []
    for rule in ["base", "expanded", "epithelial"] if key.startswith("S2/") else ["base"]:
        t = Tissue(key, data, rule)
        ok = hasattr(t, "y") and np.ptp(t.y[:, 0]) > 0
        sections.append(
            dict(
                rule=rule,
                eligible=t.n,
                total=t.total,
                missing=t.missing,
                sha=getattr(t, "sha", ""),
                nucleus=t.has_nucleus,
                comparator=t.control,
                pitch=getattr(t, "pitch", np.nan),
                status="ok" if ok else "eligibility_or_panel",
            )
        )
        if not ok:
            continue
        setup(t)
        for n in LOCK["sizes"] if key.startswith("S2/") and rule == "base" else [100]:
            generators = ["scatter", "compact"]
            if rule == "base" and key.startswith("S2/"):
                generators += ["M2", "M3", "KP0", "KP1"]
            if rule == "base" and key in LOCK["focus"] and n == 100:
                generators += ["diffuse", "swap"]
            for g in generators:
                k = 1000 if split != "context" and g in ["scatter", "compact"] else 200
                mat, rows = target(t, n, g, k, folder)
                records += rows
                a, b = summarize(t, n, g, mat)
                obs += a
                batches += b
    for name, out in [
        ("m1", pd.DataFrame(obs)),
        ("banks", pd.DataFrame(batches)),
        ("sections", pd.DataFrame(sections)),
        (
            "placements",
            pd.DataFrame(
                records, columns=["rule", "size", "generator", "rep", "tries", "status", "hash"]
            ),
        ),
    ]:
        out.assign(section=key, donor=donor, assay=assay, split=split).to_parquet(
            folder / (name + ".parquet"), index=False
        )
    record(
        folder,
        "bank",
        list(folder.glob("*.npy"))
        + [folder / (item + ".parquet") for item in ["banks", "m1", "sections", "placements"]],
    )
    (folder / "inclusive.ok").write_text("complete")
    return f"{key} {len(records)} attempts in {time.monotonic() - then:.2f} s"


def launch(fn, workers):
    from concurrent.futures import ProcessPoolExecutor, as_completed

    with ProcessPoolExecutor(max_workers=workers) as pool:
        for fut in as_completed([pool.submit(fn, row) for row in LOCK["sections"]]):
            print(fut.result(), flush=True)


def collect(names):
    RES.mkdir(exist_ok=True)
    for name in names:
        paired = name in ["moves", "scores"]
        expected = [
            r[0]
            for r in LOCK["sections"]
            if not paired or r[-1] != "context" or r[0].startswith("S2/")
        ]
        for key in expected:
            assert (LOCAL / key / ("paired.ok" if paired else "inclusive.ok")).exists(), key
        z = pd.concat(
            [pd.read_parquet(LOCAL / key / (name + ".parquet")) for key in expected],
            ignore_index=True,
        )
        if name == "scores":
            cols = [f"{g}_{e}" for g in FEATURES[:4] for e in [0, 5, 10, 20, 40]] + [
                "frozen20",
                "randomized",
            ]
            low = z[cols] == 0
            assert not low.loc[z.method != "N0z"].any().any()
            z["tail_underflows"] = low.sum(1)
            z[cols] = z[cols].mask(low, np.nextafter(0.0, 1.0))
            assert (z[cols].gt(0) & z[cols].le(1)).all().all()
        if name in ["placements", "scores", "moves"]:
            z.to_parquet(RES / (name + ".parquet"), index=False)
        else:
            z.to_csv(RES / (name + ".tsv"), sep="\t", index=False, lineterminator="\n")


if __name__ == "__main__":
    launch(work, int(sys.argv[1]) if len(sys.argv) > 1 else 2)
    collect(["sections", "m1", "banks", "placements"])
