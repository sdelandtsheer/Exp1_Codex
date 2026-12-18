# Independent statistical and code review of the joint benchmark

**18 December 2026.** This review covers the [locked specification](../design/specification.md), [settings](../design/lock.json), [correction log](../design/corrections.md), [input processing](../tissue.py), [spatial operations](../moves.py), [mask and rank calculations](../bank.py), [comparisons](../compare.py) and [analysis](../analysis.py). I used read-only checks of the corrected M1 output and all 17 breast M2 section checkpoints. This is a review of the primary experiment. The context and stress grid was still being assembled. I rechecked aggregate M2 coverage and numerical ranges after the combined files appeared.

**Decision.** The large M1 difference is reproducible. The M2 comparison of both single-group shifts with N0 is supported on the prespecified breast benchmark. The Field denominator was corrected during review. It fails the predefined standard. Neither single-group result justifies a claim of calibration in every patient, for real clone effects or on other platforms.

## Checks passed

I independently reconstructed the breast endpoint from the 17 raw HDF5 matrices using the feature-by-barcode orientation. Each of EPCAM, KRT8, CD4, CD8A and MS4A1 was unique and annotated as gene expression. I matched the eligible counts and median nearest-neighbour pitches after joining centroids by barcode. No eligible coordinate coincidences or sixth–seventh neighbour distance ties occurred in these sections.

Across all **34000** primary targets I checked mask lengths, bounds, uniqueness including both compact groups, placement hashes, five unrestricted banks per section regenerated from the seed schedule, all batch rejection totals and the panel counts in [M1](../results/m1.tsv). I used integer comparisons for both inclusive tails. With 999 references the smaller tail can contain at most 24 reference scores for rejection at 5%. An independent recomputation of the paired donor bootstrap and [geometry table](../results/geometry.tsv) agreed.

| Held-out M1 | Compact | Scattered |
|---|---:|---:|
| Tested masks | 13000 | 13000 |
| Lower-tail rejections | 4541 | 284 |
| Upper-tail rejections | 1728 | 290 |
| Either tail | 6269 (48.22%) | 574 (4.42%) |

Every paired donor difference was positive. The mean was **43.81 percentage points**, with a 95% donor bootstrap interval of **35.50 to 52.02**. The batch-based Monte Carlo standard error was 0.46 percentage points. The direction breakdown is an audit of the existing two-sided test. It reveals a key interpretive point. **72.4% of compact rejections were deficits.** Avoid describing the primary result as overexpression.

For M2 I independently grouped the saved scores by donor and paired method, checked the exact sign tests and recomputed the [Bonferroni-adjusted bootstrap limits](../results/holm.tsv). Rigid and Reflect each evaluated all 2600 held-out masks. Their mean baseline rejections were 4.58% and 4.50%. Their intervals were 3.65–5.73% and 3.50–5.42%. The respective donor ranges were 2.5–8.5% and 2.0–7.0%. The means meet the locked restricted criterion. The intervals estimate a mean across recipients. They cannot bound the risk for a new recipient. The sign tests evaluate direction among non-tied donors. They cannot establish equivalence to 5%.

## Priority findings

### 1. Zero-coverage donors initially disappeared from aggregate coverage · resolved

[analysis.py, measure and transport](../analysis.py#L140-L221) initially grouped only donors with successful scores. This conditioned coverage on having at least one usable mask. The first summaries gave 67.1% for Field, a minimum of 9.5%, and seven donors below 90% among ten. The complete planned denominator gives **1342/2600 = 51.62%**, minimum **0%**, **10/13 below 90%**. B2, B7 and B13 have zero usable targets. Only B5, B9 and B10 reach 90%. The same selection affects every method's all-arm common intersection. The qualification flag was already false because fewer than thirteen donors were scored. I verified the corrected [performance](../results/performance.tsv), [Holm](../results/holm.tsv) and [band](../results/bands.tsv) tables. For Field, the band table's total is the ten evaluable donors, with three more in the unavailable column. The below-90% count refers to all thirteen.

For future runs, build the full planned donor × method × scope grid from the lock. Fill only missing counts with zero. Leave unestimable rejection, detection and paired effects missing. Test a method failing entirely in one donor and in every donor. Missing **entire** strata can also vanish when [compare.py](../compare.py#L131-L135) returns empty tables. Reconcile planned, generated and scored keys across files, including checkpoints absent at collection.

### 2. Transfer for Field and the common intersection is dominated by sparse training support

The four training donors contribute 187, 1, 0 and 0 usable Field targets for B14, B15, B16 and B17, respectively. Under [equal training-donor weighting](../analysis.py#L140-L158), the lone B15 target accounts for half of the training distribution. The Field panel cutoff is 0.09 with a 0.5667 probability at the boundary. Mean transferred baseline rejection reaches 11.38% across the ten evaluable test donors. Each common-intersection threshold inherits this training limitation. Preserve these descriptive outcomes and state the actual training counts next to transferred results. Do not select or retune thresholds on the evaluation donors. The intervals on transferred metrics are conditional on this one training split.

### 3. The first-group comparison mainly tests a fit restriction

[moves.py](../moves.py#L98-L155) allocates all first-group members before any second-group member. [compare.py](../compare.py#L147-L200) gives Reflect, Field and Loose identical anchor streams and scores only the first group in the primary endpoint. For any proposal accepted by Field, its first-group assignments match Reflect at that anchor. Adding a second group with no fit filter leaves the first group's scores unchanged. I verified exact Loose–Reflect equality across all 240 probe targets (120 new-series and 120 historical), four scores and five effect levels. Separate randomized tie streams can still produce different randomized decisions.

Field differs through filtering on placement of **both** groups and skipping rejected anchors. Treat the observed performance as a property of that combined procedure. A claim that joint movement itself changes the focal score requires a separate control. The paired group-difference and spacing diagnostics provide more direct evidence about preservation of a spatial field. One shared vector does not guarantee rigid pair distances after reflection and reassignment.

### 4. A normal-tail value underflows, and single-feature outputs need wider validation

In the B1 primary M2 checkpoint, replicate 180, N0z, the panel probability at +40% is stored as zero. The normal tail in [compare.py](../compare.py#L81-L86) can underflow. The [current assertion](../analysis.py#L107-L115) checks only panel baseline. This is a numerical issue in the continuous approximation. The combined table contained 37228 scored methods and targets, matching the successful move count. This was the only zero across the 20 endpoint-by-effect columns. Every permutation probability was positive. Use log-tail evaluation for N0z, record underflow explicitly and check every endpoint and effect for finiteness and bounds. If a positive float is required for export, flag values below the representable range. The nominal call for this row is unchanged. Document the convention for zero estimated reference variance.

## Interpretation and experiments worth prioritizing

1. **Show which calls changed after injection.** At +20%, N0 loses 202 baseline calls and gains 130 among 2600 evaluation masks. This explains the drop from 47.88% to 45.12% two-sided rejection. Report gains and losses and, if rerunning scores, transitions across lower, central and upper tails. Add an explicitly exploratory one-sided response analysis only with its own achieved null rate. A positive Poisson addition based on a cell and its six neighbours does not guarantee a 20% change relative to the focal group's observed total. Report expected and realized increments by donor and the frequency of zero increments.
2. **Separate fit from joint movement.** Add a one-group reflected arm using exactly the first-group Field restrictions on the same anchors. Compare Reflect, that arm and Field on shared targets. For a test involving both groups, retain the difference of group scores and compare translations using the same vector with two independently translated groups under the same disjointness and fit rules. Count distinct accepted anchors, because replacement can produce 199 successful draws with little geographic diversity. Treat additional experiments as post hoc.
3. **Measure reference-bank uncertainty.** In [compare.py](../compare.py#L140-L148), N0, Regrow and Oracle reuse one bank per section and scenario across the 200 targets. M1 uses five refreshed banks. Repeat independent M2 banks with fixed targets and fixed increments, reporting how baseline and +20% rates vary. The oracle's marginal exchangeability argument applies on its own support. Conditioning on successful Field placement can change the target distribution without changing the oracle's reference law. Keep its full-support check visible.
4. **Restrain biological attribution.** For the new breast specimens [tissue.py](../tissue.py#L62-L75) assigns every cell the same type code. The shuffle therefore conditions on depth deciles inside the eligibility proxy only. Report this explicitly. The primary panel contrast is 43.81 points, the normalized contrast 40.17 and the single shuffled contrast 4.08. These values cannot identify an attributable fraction of molecular error. The endpoint includes mixed cells and expression-based eligibility, and there is no direct lineage truth.
5. **Harden reproducibility.** The completion flags in [bank.py](../bank.py#L189-L199) and [compare.py](../compare.py#L204-L240) do not validate the current code, lock, input or mask identity. Use immutable run identifiers or check those hashes before reusing a cache. Reject incomplete collections for a release build. Add integration tests for zero-support donors, all-failed groups, matching ties, constant features, the first-group equality above and direction of overlap updates.

This review changed no code, outcomes or criteria. Inferences about the selected test donors remain conditional on the panel, eligibility proxy, size, growth mechanism, reference budget and the one source study.
