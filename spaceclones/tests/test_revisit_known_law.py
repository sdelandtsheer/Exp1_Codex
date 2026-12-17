import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spaceclones import revisit_known_law as law
from spaceclones.clones import PlacementError


def test_tied_enumeration_and_overlap_control():
    checks = law.synthetic_checks()
    assert checks["tied_rejections"] == 1 and checks["tied_targets"] == 40
    assert checks["overlapping_references"] == 38
    assert checks["direct_ranks"] == checks["sparse_ranks"] == [40, 2]


def test_failed_batch_and_success_prefix_are_preserved():
    sizes = iter((0, 100, 200))
    seeds = []

    def sampler(seed):
        seeds.append(seed)
        n = next(sizes)
        if not n:
            raise PlacementError("No fit")
        return np.full((n, 2), n)

    bank, rows = law._collect(42, 2, sampler)
    assert rows[0]["reason"] == "No fit" and rows[0]["failed"] == 200
    assert rows[1]["retained"] == 100 and rows[2]["retained"] == 99
    assert rows[2]["excess"] == 101 and len(set(seeds)) == 3
    np.testing.assert_array_equal(bank[:, 0], np.repeat([100, 200], [100, 99]))
    missing, log = law._collect(42, 2, lambda _: np.array([[1, 2]]), max_batches=3)
    assert missing is None and len(log) == 3 and seeds == [row["seed"] for row in log]


def test_all_effects_rebuild_overlapping_banks_exactly():
    rng = np.random.default_rng(42)
    scores = rng.poisson(.9, (50, 5))
    members = np.arange(10)
    draws = np.stack([rng.choice(50, 10, replace=False) for _ in range(law.DRAWS)])
    draws[0] = members[::-1]  # accidental identical set must remain
    extra = law._score_spikes(53, scores[members].astype(np.float32))
    bank = law.Bank.build(sparse.csr_matrix(scores), draws)
    ranks, overlap = bank.ranks(scores[members].sum(0), members, extra)
    assert overlap[0] == 10
    for i, inc in enumerate(extra, 1):
        field = scores.copy()
        field[members] += inc
        x = field[members].sum(0)
        y = field[draws].sum(1)
        check = np.minimum(200, 2*(1+np.minimum((y >= x).sum(0), (y <= x).sum(0))))
        np.testing.assert_array_equal(ranks[i], check)
    with pytest.raises(ValueError, match="totals"):
        law.Bank.build(sparse.csr_matrix(scores), draws, np.zeros_like(bank.totals))
    draws[0, 1] = draws[0, 0]
    with pytest.raises(ValueError, match="Repeated"):
        law.Bank.build(sparse.csr_matrix(scores), draws)


def test_pooled_rates_and_unavailable_strata():
    demo = pd.DataFrame(dict(platform="A", dataset="S", section_id=["a", "b", "b"],
                             size=[3, 3, 5], status=["ok", "ok", "unavailable"],
                             method="known_law", tests=[1, 4, 0], before=[1, 0, 0],
                             after=[0, 2, 0], gained=[0, 2, 0], lost=[1, 0, 0],
                             same_set=0, shared_cells=0))
    total, = law._summary(demo, ["platform"])
    assert total["tests"] == 5 and total["unavailable"] == 1 and total["before_rate"] == .2
    assert total["after_rate"] == .4 and total["net_rate"] == .2
    missing, = law._summary(demo.tail(1), law.STRATUM)
    assert missing["available"] == 0 and np.isnan(missing["net_rate"])
    with pytest.raises(ValueError, match="transition"):
        list(law._summary(demo.assign(gained=0), ["platform"]))
