# Coverage before calibration

The [analysis](../../src/spaceclones/revisit_grid.py) joined methods on platform, scenario and expected target count. The unrestricted test defines the available targets. Each missing target for that comparator had an upstream generation or eligibility failure. Counts reconcile exactly with the [failure log](../../results/revision/grid/failures.tsv). The transplant scenario reuses part of the base grid, so placement counts should not be added across scenarios.

Only 17 of 30 combinations had all targets. At least one target was available for 27. Boundary swaps were incomplete for six platforms, eligibility changes for five and locally dispersed growth for two. These gaps account for the entire shortfall of unrestricted testing. The archived rule requires all 30, so an otherwise ideal method operating on these same targets could not have qualified.

| Method | Complete out of 17 | Additional incomplete | Below 2% | Within 2–10% | Above 10% |
|---|---:|---:|---:|---:|---:|
| Unrestricted | 17 | 0 | 0 | 8 | 9 |
| Regrowth | 14 | 3 | 7 | 7 | 0 |
| Rigid relocation | 1 | 16 | 1 | 0 | 0 |
| Reflected shifts | 17 | 0 | 4 | 13 | 0 |
| Matched controls | 0 | 17 | — | — | — |

The final columns count only complete combinations. Reflected shifts evaluated all available placements even in partially available settings. Only five of its 17 complete combinations fell in the narrower 3–7% band. No comparison among these method-specific subsets establishes a ranking on identical support. Matched detection estimates appear in the [remedy report](remedy.md). The frozen calibration outcome remains unchanged.

[Summary](../../results/revision/grid/summary.tsv) · [Row-level decomposition](../../results/revision/grid/decomposition.tsv)

Reproduce from the project directory with the pinned environment and PYTHONPATH set to src using `python -m spaceclones.revisit_grid` after the remedy audit.
