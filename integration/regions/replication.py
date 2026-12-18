"""Reconcile R3 and compare designs at the same total observations per arm."""
from __future__ import annotations

import pandas as pd

from .d6 import ARCHIVE, OUT, ROOT, write

PAIRS = {500: ((20, 25), (5, 100)), 2000: ((20, 100), (5, 400))}


def compare(frame):
    history = frame[frame.design == "group"].copy()
    key = ["dataset", "section", "platform", "unit", "effect", "n_clones", "n_cells"]
    if history.duplicated(key + ["gene_class"]).any():
        raise ValueError("Nonunique archived R3 rows")
    group = history.groupby(key)
    if group.draws.nunique().max() > 1:
        raise ValueError("Inconsistent draw counts across R3 gene strata")
    tab = group.agg(draws=("draws", "first"), calls=("rejections", "sum"),
                    tests=("tests", "sum")).reset_index()
    if not tab.tests.gt(0).all() or not tab.calls.between(0, tab.tests).all():
        raise ValueError("Unexpected archived R3 denominator")
    tab["rate"] = tab.calls / tab.tests
    arms = tab[key[:5]].drop_duplicates()
    comparisons = []
    for budget, conditions in PAIRS.items():
        joined = arms.copy()
        joined["budget"] = budget
        for label, (k, n) in zip(["many", "few"], conditions):
            part = tab[(tab.n_clones == k) & (tab.n_cells == n)]
            part = part.rename(columns={col: f"{label}_{col}" for col in part if col not in arms})
            joined = joined.merge(part, how="left", validate="one_to_one", on=key[:5])
            joined[f"{label}_n_clones"] = k
            joined[f"{label}_n_cells"] = n
        joined["shared"] = joined.many_tests.notna() & joined.few_tests.notna()
        joined["difference"] = joined.many_rate - joined.few_rate
        comparisons.append(joined)
    full = pd.concat(comparisons, ignore_index=True)
    summary = []
    for group, block in full.groupby(["budget", "platform", "unit", "effect"]):
        x = block[block.shared]
        summary.append(dict(budget=group[0], platform=group[1], unit=group[2], effect=group[3],
                            attempted_sections=len(block), paired_sections=len(x),
                            requested_per_arm=300 * len(x), many_draws=x.many_draws.sum(),
                            few_draws=x.few_draws.sum(), many_rate=x.many_rate.mean(),
                            few_rate=x.few_rate.mean(), difference=x.difference.mean()))
    return full, pd.DataFrame(summary)


def run(root=ROOT):
    out = root / OUT
    out.mkdir(exist_ok=True, parents=True)
    table = pd.read_csv(root / ARCHIVE / "R3/tables/design_power.tsv", sep="\t")
    paired, summary = compare(table)
    write(paired, out / "r3_sections.tsv")
    write(summary, out / "r3_budget.tsv")


if __name__ == "__main__":
    run()
