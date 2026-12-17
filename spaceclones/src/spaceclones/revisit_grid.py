"""Distinguish unavailable targets from additional failures of a reference rule."""
from pathlib import Path

import pandas as pd

KEY = ["platform", "scenario"]
METHODS = ["N0", "N1", "N2", "N3", "N4"]


def partition(grid):
    """Use exactly the same scenario rows as the original decision table.

    The transplant scenario reuses part of the base grid. Never pool counts
    over scenarios as though each scenario used distinct placements.
    """
    if grid.duplicated(KEY + ["null"]).any():
        raise ValueError("Duplicated method within a platform and scenario")
    base = grid.loc[grid.null == "N0", KEY + ["expected", "evaluable"]]
    if set(grid.null) != set(METHODS) or len(grid) != len(METHODS) * len(base):
        raise ValueError("Incomplete method grid")
    tab = grid.merge(base.rename(columns={"evaluable": "available"}),
                     how="left", on=KEY + ["expected"], validate="many_to_one")
    if tab.available.isna().any() or (tab.evaluable > tab.available).any():
        raise ValueError("Methods have inconsistent placement universes")
    if not tab.complete.eq(tab.evaluable == tab.expected).all():
        raise ValueError("Count disagrees with archived coverage decision")
    tab["unavailable"] = tab.expected - tab.available
    tab["additional_loss"] = tab.available - tab.evaluable
    tab["baseline_complete"] = tab.unavailable == 0
    tab["on_all_available"] = (tab.available > 0) & (tab.additional_loss == 0)
    rows = []
    for name, g in tab.groupby("null", sort=True):
        complete = g[g.complete]
        rows.append(dict(method=name, scheduled=len(g), baseline_complete=g.baseline_complete.sum(),
                         extra_incomplete=(g.baseline_complete & ~g.complete).sum(),
                         complete=len(complete), some_available=(g.available > 0).sum(),
                         on_all_available=g.on_all_available.sum(),
                         below_broad=(complete.rate < .02).sum(), above_broad=(complete.rate > .10).sum(),
                         within_broad=complete.rate.between(.02, .10).sum(),
                         within_target=complete.rate.between(.03, .07).sum(),
                         base_available=g[g.scenario.eq("base")].available.sum(),
                         base_evaluable=g[g.scenario.eq("base")].evaluable.sum()))
    return tab.sort_values(KEY + ["null"]), pd.DataFrame(rows)


def run(root):
    results = root / "results"
    folder = results / "revision/grid"
    folder.mkdir(exist_ok=True, parents=True)
    grid = pd.read_csv(results / "revision/remedy/original_calibration.tsv", sep="\t")
    tab, summary = partition(grid)
    losses = pd.read_csv(results / "E4/tables/failures.tsv", sep="\t")
    baseline = losses[losses.null == "N0"].groupby(KEY + ["reason"], as_index=False).clones.sum()
    checks = tab[tab.null == "N0"].set_index(KEY).unavailable
    observed = baseline.groupby(KEY).clones.sum()
    pd.testing.assert_series_equal(checks[checks.gt(0)], observed, check_names=False)
    for name, rows in [("decomposition", tab), ("summary", summary), ("failures", baseline)]:
        rows.to_csv(folder / f"{name}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[2])
