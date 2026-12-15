"""Batch rigid placements. The grid accelerates exact nearest-unused lookup."""
from __future__ import annotations

import numpy as np
from numba import njit

from .clones import PlacementError


@njit(nogil=True)
def nearest(x, y, xy, pitch, width, height, ptr, idx, used):
    """Scan grid rings out to a lower bound on unseen distances."""
    i = min(max(int(x / pitch), 0), width - 1)
    j = min(max(int(y / pitch), 0), height - 1)
    best = np.inf
    answer = -1
    for r in range(max(width, height)):
        x0, x1 = max(i - r, 0), min(i + r, width - 1)
        y0, y1 = max(j - r, 0), min(j + r, height - 1)
        for b in range(y0, y1 + 1):
            step = 1 if abs(b - j) == r else max(x1 - x0, 1)
            for a in range(x0, x1 + 1, step):
                if abs(a - i) < r and abs(b - j) < r:
                    continue
                block = a + b * width
                for position in range(ptr[block], ptr[block + 1]):
                    q = idx[position]
                    if used[q]:
                        continue
                    dist = (xy[q, 0] - x)**2 + (xy[q, 1] - y)**2
                    if dist < best or (dist == best and q < answer):
                        best = dist
                        answer = q
        # If x or y is outside the bounding box, the corresponding near
        # boundary has no further cells and contributes an infinite bound.
        bound = np.inf
        if x0 > 0:
            bound = min(bound, x - x0 * pitch)
        if x1 < width - 1:
            bound = min(bound, (x1 + 1) * pitch - x)
        if y0 > 0:
            bound = min(bound, y - y0 * pitch)
        if y1 < height - 1:
            bound = min(bound, (y1 + 1) * pitch - y)
        if best < bound * bound:
            break
    return answer, best


@njit(nogil=True)
def _draw(offsets, xy, span, pitch, width, height, ptr, idx, limit2,
          n_draws, seed, reflect, max_attempts):
    np.random.seed(seed)
    n = len(offsets)
    output = np.empty((n_draws, n), dtype=np.int32)
    used = np.zeros(len(xy), dtype=np.bool_)
    for draw in range(n_draws):
        complete = False
        for _ in range(max_attempts):
            anchor = np.random.randint(len(xy))
            theta = np.random.uniform(0., 2 * np.pi) if not reflect else 0.
            cs, sn = np.cos(theta), np.sin(theta)
            far = 0
            if not reflect:
                # The box is a lower bound on distance to every available
                # centroid. This early exit cannot change which draws pass.
                for k in range(n):
                    dx, dy = offsets[k]
                    x = xy[anchor, 0] + cs * dx - sn * dy
                    y = xy[anchor, 1] + sn * dx + cs * dy
                    outside = max(0., -x, x - span[0])**2 + max(0., -y, y - span[1])**2
                    if outside > limit2:
                        far += 1
                        if far * 10 > n:
                            break
                if far * 10 > n:
                    continue
                far = 0
            for k in range(n):
                dx, dy = offsets[k]
                x = xy[anchor, 0] + cs * dx - sn * dy
                y = xy[anchor, 1] + sn * dx + cs * dy
                if reflect:
                    x = span[0] - abs(x % (2 * span[0]) - span[0])
                    y = span[1] - abs(y % (2 * span[1]) - span[1])
                q, dist2 = nearest(x, y, xy, pitch, width, height, ptr, idx, used)
                if q < 0:
                    return output, draw
                used[q] = True
                output[draw, k] = q
                if not reflect and dist2 > limit2:
                    far += 1
                    if far * 10 > n:
                        break
            for t in range(k + 1):
                used[output[draw, t]] = False
            if far * 10 <= n:
                complete = True
                break
        if not complete:
            return output, draw
    return output, n_draws


class Grid:
    def __init__(self, sampler):
        self.xy = np.ascontiguousarray(sampler.xy - sampler.low, float)
        self.span = np.maximum(1e-10, sampler.high - sampler.low)
        self.pitch = float(sampler.pitch)
        # Bound memory even for disconnected fields or coincident points.
        self.step = max(self.pitch, self.span.max() / max(1, np.sqrt(len(self.xy) * 4)))
        coords = (self.xy / self.step).astype(np.int64)
        self.width, self.height = coords.max(axis=0) + 1
        bins = coords[:, 0] + coords[:, 1] * self.width
        self.idx = np.argsort(bins, kind="stable")
        counts = np.bincount(bins, minlength=self.width * self.height)
        self.ptr = np.r_[0, counts.cumsum()]

    def draw(self, template, draws, seed, reflect=False, attempts=200):
        xy = np.asarray(template, dtype=float)
        if not 0 < len(xy) < len(self.xy):
            raise PlacementError("No controls for this template size")
        output, count = _draw(xy - xy.mean(0), self.xy, self.span, self.step,
                              self.width, self.height, self.ptr, self.idx,
                              4 * self.pitch**2, draws, seed, reflect, attempts)
        if count != draws:
            raise PlacementError(f"Only {count}/{draws} placements before {attempts} failures")
        return output
