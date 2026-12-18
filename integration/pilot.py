"""Run 20 target placements as a timing/invariant check. No outcomes."""

import time
import json
import numpy as np
from moves import grid, move, grow
from tissue import Tissue, read, rng, I


def pilot(key):
    data = read(key)
    t = Tissue(key, data)
    g = grid(t.xy)
    r = rng(key, "timing")
    start = time.monotonic()
    report = {}
    for i in range(21):
        field = []
        while len(field) < 2:
            q = grow(t.near, t.dist, int(r.integers(t.n)), 100, int(r.integers(2**32)))
            if len(q) == 100 and (not field or not np.intersect1d(q, field[0]).size):
                field.append(q)
        coords = t.xy[np.concatenate(field)]
        off = coords - coords[:100].mean(0)
        anchors = r.integers(t.n, size=6000)
        for method in range(5):
            npts = 200 if method in [2, 4] else 100
            before = time.monotonic()
            refs, stats, status = move(
                g, t.span, off[:npts], anchors, np.zeros(len(anchors)), method, 100, 199
            )
            if i:
                report[method] = report.get(method, 0) + time.monotonic() - before
            assert np.all(np.diff(np.sort(refs, axis=1), axis=1) > 0)
            assert np.count_nonzero(status == 0) == len(refs)
        if not i:
            start = time.monotonic()
    print(key, report, flush=True)
    return dict(
        sample=key, masks=20, requested=199, seconds=time.monotonic() - start, method_seconds=report
    )


if __name__ == "__main__":
    rows = [pilot(k) for k in ["S2/GSM7780153", "B/GSM9509156"]]
    (I / "design/timing.json").write_text(json.dumps(rows, indent=2))
