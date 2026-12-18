"""Spatial randomization kernels. Coordinates are expressed in eligible-cell pitch."""

import heapq
import numpy as np
from numba import njit


@njit(cache=True, nogil=True)
def grow(near, dist, start, n, seed):
    """First passage along directed six-neighbour edges within three pitches."""
    np.random.seed(seed)
    q = [(0.0, int(start))]
    visited = set()
    ids = np.empty(n, np.int32)
    count = 0
    while q and count < n:
        t, j = heapq.heappop(q)
        if j in visited:
            continue
        visited.add(j)
        ids[count] = j
        count += 1
        for k in range(near.shape[1]):
            z = int(near[j, k])
            if dist[j, k] <= 3.0 and z not in visited:
                heapq.heappush(q, (t + np.random.exponential(), np.int64(z)))
    return ids[:count]


def grid(xy):
    step = max(1.0, np.max(xy) / np.sqrt(4 * len(xy)))
    coords = (xy / step).astype(int)
    w, h = coords.max(0) + 1
    cells = coords[:, 0] + w * coords[:, 1]
    return (
        xy,
        float(step),
        int(w),
        int(h),
        np.r_[0, np.bincount(cells, minlength=w * h).cumsum()],
        np.argsort(cells, kind="stable"),
    )


@njit(cache=True, nogil=True)
def closest(x, y, table, used, limit):
    """Exact nearest unused with a distance bound and deterministic index ties."""
    p, step, w, h, ptr, idx = table
    a = min(max(int(x / step), 0), w - 1)
    b = min(max(int(y / step), 0), h - 1)
    best = limit
    found = -1
    for ring in range(max(w, h)):
        low = max(a - ring, 0)
        high = min(a + ring, w - 1)
        for j in range(max(b - ring, 0), min(b + ring + 1, h)):
            stride = 1 if abs(j - b) == ring else max(1, high - low)
            for i in range(low, high + 1, stride):
                if abs(j - b) < ring and abs(i - a) < ring:
                    continue
                z = j * w + i
                for m in range(ptr[z], ptr[z + 1]):
                    v = idx[m]
                    if not used[v]:
                        d = (p[v, 0] - x) ** 2 + (p[v, 1] - y) ** 2
                        if d < best or (d == best and (found < 0 or v < found)):
                            best = d
                            found = v
        # The next ring starts at least ring * step away, even outside the box.
        if (
            min(
                x - low * step if low > 0 else np.inf,
                (high + 1) * step - x if high < w - 1 else np.inf,
                y - (b - ring) * step if b - ring > 0 else np.inf,
                (b + ring + 1) * step - y if b + ring < h - 1 else np.inf,
            )
            ** 2
            > best
        ):
            break
    return found, best


@njit(cache=True, nogil=True)
def mirror(x, w):
    return w - abs(x % (2 * w) - w) if w > 0 else 0.0


@njit(cache=True, nogil=True)
def move(table, span, offset, anchors, angles, mode, n, want):
    """0 rigid fit before allocation, 1 reflected, 2 joint reflected with fit,
    3 rotation with fit, 4 joint reflected without fit. One anchor per draw.
    The return includes all failed proposal codes and diagnostics for accepted draws.
    """
    p = table[0]
    m = len(offset)
    order = np.arange(m)
    used = np.zeros(len(p), np.bool_)
    blank = np.zeros(len(p), np.bool_)
    x = np.empty(m)
    y = np.empty(m)
    d = np.empty(m)
    free = np.empty(m, np.int64)
    out = np.empty((want, m), np.int32)
    stats = np.zeros((want, 5))
    status = np.zeros(len(anchors), np.int8)
    total = 0
    for it in range(len(anchors)):
        a = anchors[it]
        c = np.cos(angles[it])
        s = np.sin(angles[it])
        far = 0
        ok = True
        for k in range(m):
            u = p[a, 0] + c * offset[k, 0] - s * offset[k, 1]
            v = p[a, 1] + s * offset[k, 0] + c * offset[k, 1]
            if mode in (1, 2, 4):
                u = mirror(u, span[0])
                v = mirror(v, span[1])
            x[k] = u
            y[k] = v
            if mode == 0:
                free[k], d[k] = closest(u, v, table, used, 4.0)
                if free[k] < 0:
                    far += 1
                    if 10 * far > n:
                        ok = False
                        status[it] = 1
                        break
        if not ok:
            continue
        if mode == 0:
            for k in range(m):
                if free[k] < 0:
                    free[k], d[k] = closest(x[k], y[k], table, used, np.inf)
            order = np.argsort(d)
        used_n = 0
        far = 0
        for j in range(m):
            if j % n == 0:
                far = 0
            k = order[j]
            if mode != 0:
                free[k], d[k] = closest(x[k], y[k], table, blank, 36.0 if mode == 2 else np.inf)
            # For diagnostics, recover the original nearest if previously occupied.
            z = free[k]
            dd = d[k]
            if z >= 0 and used[z]:
                stats[total, 0] += 1
                z, dd = closest(x[k], y[k], table, used, 36.0 if mode == 2 else np.inf)
            if z < 0:
                ok = False
                status[it] = 2
                break
            if dd > 4.0:
                far += 1
                stats[total, 1] += 1
            if mode in (2, 3) and 10 * far > n:
                ok = False
                status[it] = 3
                break
            stats[total, 2] += np.sqrt(dd)
            stats[total, 3] = max(stats[total, 3], np.sqrt(dd))
            used[z] = True
            out[total, j] = z
            used_n += 1
        for t in range(used_n):
            used[out[total, t]] = False
        if ok:
            stats[total, 4] = it + 1
            total += 1
            if total == want:
                return out, stats, status[: it + 1]
        else:
            stats[total, :] = 0
    return out[:total], stats[:total], status
