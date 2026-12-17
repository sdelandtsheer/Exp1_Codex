# How much does the source shape matter?

**At 100 cells, the result persisted across all six alternate clades on Slide-tags and Xenium.** Each clade gave a rejection rate above 15% for summed markers on both platforms. MERFISH/MERSCOPE remained below 15% for every clade at this size. At 400 cells, feasibility varied substantially with the source record. A single placement in one Slide-tags section contributed half the weight of the platform estimate.

## Results by size

We reproduced all 2,453 primary placements across 14 section–size combinations and all 3,833 rejections among 16,166 score tests. Including scattered labels, the verification covered 5,653 placements and 36,166 tests. With alternate shapes, 12,301 of 19,200 requested placements succeeded.

| Platform | Cells | Successful alternate placements | Supported template–section pairs | Scattered | Original shape | Alternate shapes | Range omitting one alternate |
|---|---:|---:|---:|---:|---:|---:|---:|
| MERFISH/MERSCOPE | 100 | 3,369 / 3,600 | 18 / 18 | 4.2% | 11.5% | 11.2% | 10.8–11.7% |
| Slide-tags | 100 | 2,268 / 2,400 | 12 / 12 | 5.3% | 49.7% | 43.8% | 42.4–46.3% |
| Xenium | 100 | 3,201 / 3,600 | 18 / 18 | 3.9% | 24.3% | 26.7% | 26.6–26.9% |
| MERFISH/MERSCOPE | 400 | 2,279 / 3,600 | 12 / 18 | 4.6% | 25.4% | 20.6% | 19.0–21.7% |
| Slide-tags | 400 | 207 / 2,400 | 4 / 12 | 5.0% | Unavailable | 74.2% | 72.2–75.2% |
| Xenium | 400 | 977 / 3,600 | 11 / 18 | 5.3% | 33.0% | 46.2% | 43.0–52.0% |

Rates in the [size summary](../../results/revision/shapes/by_size.tsv) give sections equal weight. The scattered baseline uses sections contributing alternate shapes. The [omission ranges](../../results/revision/shapes/omissions.tsv) quantify dependence on template choice. They are not confidence intervals. No omission moved a platform–size average across 15%.

**At 100 cells**, every alternate shape could be placed in every target section. [Individual template rates](../../results/revision/shapes/by_template.tsv) spanned 8.7–13.2% on MERFISH/MERSCOPE, 31.4–50.9% on Slide-tags and 25.9–27.6% on Xenium. The [section estimates](../../results/revision/shapes/by_section.tsv) reveal substantial variation within Xenium. The lung section gave 5.4% rejection compared with 4.3% for scattered labels. The two breast sections gave 34.1% and 40.7% compared with 2.4% and 4.9%, respectively. A shared assay does not imply a shared effect across tissues.

**At 400 cells**, three of the six alternate clades could be placed on Slide-tags and only A400-M2-1 could be placed in both sections. Of 207 successful placements, 206 were in L1_Puck1. The single L2_Puck1 placement rejected three of four scores. Omitting A400-M2-1 removed L2_Puck1 altogether. On Xenium, only three placements succeeded in the lung section, compared with 635 and 339 in the two breast sections. These highly conditional results do not establish that larger labels necessarily increase rejection. The [placement table](../../results/revision/shapes/placements.tsv) records failed requests, seeds and score counts for each section and source template.

## What the original transfers sampled

The [source inventory](../../results/revision/shapes/templates.tsv) identifies two records among the 131 eligible PEtracer templates. At each size the original procedure drew uniformly among records with the smallest qualifying membership. Each minimum was unique. All 100-cell transfers used clade M3_1_node11 from M3-2. All 400-cell transfers sampled from the 454 members of the seeded tumour M2_4 in M2-1. The source records spanned 82 and 275 connected components, respectively. Their same-label neighbour fractions were 6.2% and 17.7%. Changing the requested size also changed the mouse, tissue section and biological definition of the label.

## Design and verification

The [revision plan](PLAN.md) preceded this exploratory analysis. We retained the eight sections that contributed to the primary summed-marker endpoint and scheduled both sizes in every section. For each size we excluded its original template and chose the two smallest qualifying tree-clade records per source mouse. We broke ties by section, label and clone identifier. This yielded six alternate records per size. The records can share ancestry, and a single lineage can be sampled in different sections. For example, M1_2_node4 appears in two sections with different memberships. The records are not independent biological replicates.

Before attempting alternate shapes, we replayed every original transfer and scattered comparison in these sections from the stored seeds. We checked eligible-cell indices in order and the number of tested scores, rejections at both levels and lower-mean rejections in every placement against the archived masks and metrics. The [verification table](../../results/revision/shapes/verification.tsv) includes failed placements. The [run record](../../results/revision/shapes/run.json) identifies the inputs and verified counts.

For each alternate and target section we requested 200 placements with independent random streams derived from the section, size and template identifier. We used the original placement function, which samples members without replacement, rotates and translates their coordinates and assigns each to the nearest unused eligible cell. It allows up to 200 locations per subsample and up to three subsamples per request. A placement fails when more than 10% of assigned distances exceed twice the median nearest-neighbour distance among eligible cells. We retained the full raw marker sums, the original test in each section and the same reference draws for the permutation test. In the two Slide-tags sections we also attempted the previously infeasible 400-cell transfers.

We report the fraction of score tests rejecting at 5% for each available template within each section. We weighted templates equally within section and sections equally within platform at each size. A single successful placement therefore gives a template the same weight as 200 successes in that section. Empty combinations contribute no rate. We compare to scattered labels on the same sections and sizes. These estimates use different weights from the original pooled endpoint. The 15% line is a descriptive reference for this analysis. All protocol decisions remain unchanged.

## Reproduction

After the primary analysis, use the pinned environment from the project directory with `PYTHONPATH=src` and one BLAS thread.

```text
python -m spaceclones.revisit_shapes
python -m pytest -q tests/test_revisit_shapes.py
```
