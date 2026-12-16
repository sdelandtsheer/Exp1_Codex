import numpy as np
import pandas as pd

from spaceclones import nulls
from spaceclones import revisit_remedy as rr


def test_inclusive_spike_overlap_matches_original_e4():
    rng = np.random.default_rng(411)
    x = rng.poisson(.7, size=(180, 7)).astype(np.int32)
    members = np.arange(60, dtype=np.int32)
    draws = np.array([rng.choice(len(x), len(members), replace=False) for _ in range(199)], np.int32)
    obs = x[members].sum(0, dtype=np.int32)
    ref = x[draws].sum(1, dtype=np.int32)
    extra = rng.poisson(.2, size=(4, len(members), x.shape[1])).astype(np.int32)
    decisions = rr._decisions(draws, ref, obs, members, len(x), extra)
    expected = nulls._power(draws, ref, obs, members, len(x), extra)
    np.testing.assert_array_equal(decisions[1:].sum(1), expected)
    np.testing.assert_array_equal(decisions[0], nulls._ranks(obs, ref) <= 10)
    for j in range(len(extra)):
        perturbed = x.copy()
        perturbed[members] += extra[j]
        original = perturbed[members].sum(0)
        bank = perturbed[draws].sum(1)
        np.testing.assert_array_equal(nulls._ranks(original, bank) <= 10, decisions[j + 1])


def test_gain_loss_conservation():
    calls = np.array([[True, False, False], [False, True, True], [False, False, False],
                      [True, True, False], [True, False, False]])
    counts = rr._counts(calls)
    assert counts["before"] == 1 and counts["gained_5"] == 2 and counts["lost_5"] == 1
    for effect in rr.EFFECTS:
        assert counts[f"after_{effect}"] - counts["before"] == counts[f"gained_{effect}"] - counts[f"lost_{effect}"]


def test_incomplete_is_distinct_from_observed_failure():
    data = dict(quality={name: "incomplete" for name in (*rr.METHODS, "N5")},
                rows=[dict(null="N3", rate=.019, complete=True), dict(null="N3", rate=.041, complete=True),
                      dict(null="N3", rate=.11, complete=False), dict(null="N3", complete=False)])
    _, summary = rr.audit(data)
    row = summary[summary.null == "N3"].iloc[0]
    assert row.scheduled == 4 and row.complete == 2 and row.observed == 3
    assert row.outside_2_10 == 2 and row.complete_outside_2_10 == 1


def _records():
    rows = []
    for section in ("M1-4", "M2-1", "M3-1", "M3-2"):
        for clone in range(2):
            for method in rr.METHODS:
                status = "missing" if method == "N4" and clone == 1 else "ok"
                row = dict(study="transfer", platform="mock", dataset="D2", section_id=section,
                           panel="intrinsic", size=100, generator="fpp", clone=clone,
                           null=method, status=status, tests=100, before=20 if method == "N0" else 5)
                for effect in rr.EFFECTS:
                    row.update({f"after_{effect}": row["before"] + 10, f"gained_{effect}": 12,
                                f"lost_{effect}": 2})
                rows.append(row)
    return pd.DataFrame(rows)


def test_common_support_and_within_mask_contrasts():
    tab, omit = rr._summaries(_records(), dict(seed=5, bootstrap_draws=100))
    main = tab[(tab.scope == "platform") & (tab.effect == .2)]
    assert (main[main.support == "all_five"].matched == 4).all()
    assert (main[(main.support == "pair") & (main.null == "N2")].matched == 8).all()
    assert (main.unit == "animal").all() and (main.units == 3).all()
    assert (main.fpr == .05).all() and (main.n0_fpr == .2).all()
    assert (main.detection == .15).all() and (main.n0_detection == .30).all()
    assert (main.lift == .1).all() and (main.lift_gap == 0).all()
    assert main.at_least_half_n0.all()
    assert (omit.half_margin == 0).all()
    assert len(omit[omit.scope == "platform"]) == 4 * 2 * 4


def test_failed_method_does_not_contribute_zeroes():
    frame = _records()
    frame.loc[frame.null == "N4", "status"] = "missing"
    tab, _ = rr._summaries(frame, dict(seed=5, bootstrap_draws=100))
    subset = tab[tab.support == "all_five"]
    assert subset.fpr.isna().all() and subset.detection.isna().all()
    assert (subset.matched == 0).all() and (subset.targets > 0).all()


def test_grid_keeps_spike_and_calibration_denominators_separate():
    frame = _records()
    frame["reason"] = np.where(frame.status == "ok", "", "missing")
    frame["hits"] = 4
    frame["spike_genes"] = 20
    frame["power_hits"] = [[2, 4, 6, 8]] * len(frame)
    summary = pd.DataFrame(rr._grid_audit(frame))
    assert (summary.fpr == .04).all() and (summary.detection == .30).all()
    assert (summary[summary.support == "all_five"].matched == 4).all()
