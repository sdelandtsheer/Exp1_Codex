# R2 · What changes the marker score comparison?

This exploratory analysis follows the [revision plan](PLAN.md) on the original E3 placements. It measures how often an assigned group differs from other eligible cells in the section at nominal two-sided 5%. A difference in measured RNA can be genuine even though the simulation assigned no lineage effect. The rates quantify the risk of a lineage interpretation under these placement rules. The original decision and its selection of the larger of two marker endpoints remain fixed.

## Reconstructing the comparison

The [exact strata](../../results/revision/scores/exact_strata.tsv) recover the selected test for each G2 section and size. We checked per-placement denominators and rejection counts at 5% and 1%, plus the number of 5% calls with lower mean inside the mask than outside. All 18,154 archived records agreed across tests, states and marker classes, including the scattered controls, individual markers, nuclear counts where available and the T1 alternative. These records reuse 5,253 masks. The archive preserves counts within each marker class. It cannot verify the identity of every rejected gene.

| Platform | Transferred masks | Original pooled score | Original pooled individual markers |
|---|---:|---:|---:|
| MERFISH/MERSCOPE | 1,200 | 1,991/10,800 (18.44%) | 7,022/80,400 (8.73%) |
| Slide-tags | 229 | 544/1,046 (52.01%) | 190/20,521 (0.93%) |
| Xenium | 1,024 | 1,298/4,320 (30.05%) | 4,146/27,952 (14.83%) |

These are ratios of total rejections to total tests. The broad historical row pointers also include T1 in a Xenium section where T2 was preferred. Summing them would yield 1,994/5,920 for released scores. The decision used the correct 1,298/4,320. The [audit](../../results/revision/scores/gate_audit.tsv) gives both counts for every candidate, including nuclear states.

The original instrument admitted T1 in all eight sections and T2 only in S2 GSM7780153. We retained that preference, the original rank test with tie correction (T1), and the original 199 scattered reference draws with inclusive Monte Carlo ranks (T2). Reusing the separate 200 scattered instrument masks of size 100 with summed scores gave 3.50–7.00% for the eight preferred tests. One unselected T2 check yielded 2.30% in S1. It remains in [instrument.tsv](../../results/revision/scores/instrument.tsv) along with all failed original screens for these two tests. No diagnostic changed admission. The independent E3 scattered grid itself yielded 2.38% for GSM7780153 at size 100. A pooled screen does not guarantee calibration for every source or section.

## Matched sections and sizes

We compared 2,453 transferred and 2,800 scattered masks across the same 14 section-size strata. Each generator contributed its own placements. Comparisons match strata without pairing arbitrary mask identifiers. Each size has equal weight within a section, then each section has equal weight within its platform. All percentages below use these weights unless identified as pooled. The final column is the share of raw score rejections with a lower mean in the group. It records direction after a two-sided test.

| Platform | Geometry | Full sum | Fraction | Library | Matched full | Screened sum | Individuals by source | Lower share |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| MERFISH/MERSCOPE | Transferred | 18.44 | 17.00 | 57.92 | 18.44 | 18.44 | 8.67 | 61.07 |
| MERFISH/MERSCOPE | Scattered | 4.42 | 4.38 | 5.25 | 4.42 | 4.42 | 4.37 | 36.90 |
| Slide-tags | Transferred | 49.73 | 48.36 | 88.20 | 53.81 | 47.08 | 0.99 | 99.54 |
| Slide-tags | Scattered | 5.31 | 5.10 | 6.50 | 5.54 | 4.39 | 4.78 | 34.12 |
| Xenium | Transferred | 28.63 | 26.88 | 50.14 | 28.63 | 28.65 | 13.96 | 68.11 |
| Xenium | Scattered | 4.60 | 4.80 | 5.50 | 4.60 | 4.73 | 4.62 | 34.00 |

* **Library and fraction.** We tested total released counts as one feature and divided each source sum by that cell's total for the fractional score. No released library was empty among 241,113 eligible cells and none was excluded. Library differences were frequent, especially on Slide-tags where all 204 significant library comparisons had lower means in transferred groups. Fractions reduced the platform rates by 1.44, 1.37 and 1.75 percentage points, respectively. Fractions can remain sensitive to spatial composition, zeros and the denominator. The library comparison and the fractional score alone cannot isolate a mechanism.
* **Matched markers.** The individual screen required expression in at least 20 eligible cells and variance above 10⁻¹⁰ in released counts. The two Slide-tags sections retained 129/290 and 74/373 markers, and S1 retained 23/118. D2 and S2 retained every marker. One of 50 section-specific sources lost all markers (L1_Puck1, at2, 0/28). Only the three matched columns exclude this source. For each retained source we compared its full sum, its screened sum and the mean of the individual marker calls, giving each source equal weight. The screened sums exceeded the individual averages by 9.77, 46.09 and 14.69 percentage points. Pooling can change detectability even with identical markers, particularly for sparse, correlated signals. This comparison does not separate covariance, discreteness and power.
* **All T1.** Only GSM7780153 changed. Xenium transferred scores reached 29.92% and scattered scores 4.41%. The transferred pooled score reached 1,360/4,320 (31.48%) and pooled individual markers 4,547/27,952 (16.27%). The latter crosses 15% on one platform under this alternative. The balanced individual rate was 14.55%. These sensitivity estimates do not enter a new gate.

## Dependence on section and size

Each cell below shows the raw transferred and scattered rejection percentages, in that order. There were 200 scattered masks per included stratum and 200 requested transfers at each size. A dash denotes zero accepted transfers.

| Dataset and section | 100 cells | 400 cells | Accepted transfers, 100 / 400 |
|---|---:|---:|---:|
| D2 M1-1 | 9.94 / 4.11 | 16.06 / 4.61 | 200 / 200 |
| D2 M1-2 | 8.78 / 4.44 | 15.50 / 3.78 | 200 / 200 |
| D2 M1-3 | 15.78 / 4.00 | 44.56 / 5.56 | 200 / 200 |
| D4 L1_Puck1 | 40.77 / 5.25 | — | 65 / 0 |
| D4 L2_Puck1 | 58.69 / 5.38 | — | 164 / 0 |
| S1 GSM9509134 | 4.50 / 4.30 | 12.50 / 5.40 | 200 / 24 |
| S2 GSM7780153 | 30.75 / 2.38 | 48.50 / 6.13 | 200 / 200 |
| S2 GSM7780154 | 37.63 / 4.88 | 37.88 / 4.50 | 200 / 200 |

Of 3,200 transfer targets in these eight sections, 747 failed. The 400 scattered masks at unmatched Slide-tags sizes stay outside both geometry comparisons. Sections with no selected G2 score stratum remain outside this analysis. The original [placement schedule](../../results/E3/tables/placement_coverage.tsv) gives the broader support. The original templates differed by size and the eight sections provide little biological replication. All three D2 sections came from one mouse.

No cell repeated within a mask, and no identical cell sets recurred within section, size and generator. Nonetheless, two distinct transferred masks shared on average 27.59% and 30.13% of their cells in the two Slide-tags sections. The most reused cell appeared in 49/65 and 129/164 masks. The corresponding mean overlap was 13.76% for the 24 large S1 transfers. Averages weight that stratum equally with the 200 small S1 transfers. Its 15 rejections were all lower, compared with one of 45 lower at size 100.

Omitting one section at a time gave transferred score ranges of 12.57–21.58% for MERFISH/MERSCOPE, 40.77–58.69% for Slide-tags and 23.13–38.69% for Xenium. Omitting M1-3 put the D2 result below 15%. Xenium combined one lung section (S1, 8.50%) with two breast sections (S2, 39.63% and 37.75%). Removing lung gave 38.69%. The change with section cannot be attributed separately to tissue, panel, segmentation, donor or platform.

## Xenium depth diagnostic

All three nuclear matrices had nonnegative integer counts bounded by released counts cell by cell and gene by gene. For each eligible cell we drew at the observed nuclear depth without replacement from disjoint released source totals plus remaining counts. Sequential conditional hypergeometric draws gave the joint multivariate distribution. Each of 20 seeded replicates supplied the same thinned cells to all masks, tests and sizes in that section. The 305 empty nuclear libraries were retained. Marker definitions and membership stayed fixed.

| Transferred group unless specified | Released % | Thinned mean % | Thinning SD, points | Nuclear % |
|---|---:|---:|---:|---:|
| S1 GSM9509134 | 8.50 | 6.66 | 1.99 | 9.08 |
| S2 GSM7780153 | 39.63 | 33.60 | 1.54 | 30.19 |
| S2 GSM7780154 | 37.75 | 33.76 | 1.69 | 27.94 |
| All transferred | 28.63 | 24.67 | 0.87 | 22.40 |
| All scattered | 4.60 | 4.34 | 0.44 | 4.46 |

Random thinning reproduced a 3.95-point decline compared with the 6.22-point released-to-nuclear decline. The thinned-minus-nuclear contrast was +2.27 points overall but −2.42 points in lung. Simulation variation reflects random molecule draws at fixed depths. Real nuclear profiles also depend on localization and assignment. This experiment cannot identify molecular misassignment or estimate a causal fraction due to depth.

## Regeneration and table conventions

Run `python -m spaceclones.revisit_scores` in the pinned project environment with the processed sections and E3 and G2 archives available. The [output directory](../../results/revision/scores/) includes input hashes, seeds and table sizes in `manifest.json`. Section hashes and the screen losses are in `libraries.tsv` and `sources.tsv`. Automated tests are in `tests/test_revisit_scores.py`.

* `coverage.tsv`, `overlap.tsv` and `verification.tsv` record feasibility, membership reuse and archive agreement. `strata.tsv` gives counts and rates by policy, platform, dataset, section, size, test, generator and endpoint. `source_rates.tsv` adds source identity under the original policy.
* `section.tsv`, `size.tsv` and `platform.tsv` distinguish balanced `rate` from `pooled_rate`. `lower_share` divides the balanced rate of lower calls by the balanced rate of all calls. For `individual_by_source` and `thinned`, counts are averages over markers within source or over thinnings, respectively. `tests` then counts source-mask combinations.
* `contrasts.tsv` gives differences A minus B on common strata. `omissions.tsv` omits one section at a time. Where at least three sections contribute, `low` and `high` are the 2.5th and 97.5th percentiles over 2,000 resamples of section means or differences. With so few related sections these describe sensitivity to the observed sections only. They do not measure donor uncertainty or account for endpoint selection. The two-section comparison has omissions only.
* `depth_draws.tsv` records each thinning and `depth.tsv` reports its variation separately. Its percentiles span the simulated rates without resampling sections. All follow-up summaries are descriptive and retain the original nominal cutoffs without new significance claims.
