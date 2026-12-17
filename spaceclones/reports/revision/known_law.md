# Calibration when the placement rule is known

This exploratory [positive control](known_law_design.md) asks what happens when the test can reproduce the rule that generated synthetic groups on measured tissue. It uses the same successful transferred labels and section-specific full marker sums as the original primary comparison. It fixes a single statistic throughout, the total of a source cell type's marker counts over group members. The unrestricted comparator N0 therefore differs from the original combination of rank and mean tests.

## Design and verification

For each of 14 section and size combinations we drew a new bank of 199 successful placements from the original E3 sampler. The 100-cell template was the clade M3_1_node11. The 400-cell template sampled 400 of 454 cells from tumour M2_4. Each request retained the original subsampling, rotation, eligible anchor, nearest unused cell matching and distance cutoff. A request permitted three template draws with up to 200 placement attempts each. Failures count requests exhausted at this limit. We used the first 199 successes in order from batches of 200 requests, retaining the final batch's excess counts in the audit. The cap was 50 batches per stratum. The seed for each zero-based batch was derived from the section seed, the string `known_law`, group size and batch number.

The target never entered its own reference bank by design. We allowed accidental overlap and used the same reference groups for all targets in a stratum. For each feature we added one to each inclusive reference tail count, doubled the smaller count, divided by 200 and capped the probability at one. Rejection at 5% requires five or fewer ranks in at least one tail, including the observation. Conditional on the fixed tissue, feature, size and successful placement, a target and a fresh bank from the same rule are exchangeable under no injection. The marginal rejection probability over both sources of randomness is therefore at most 5%. Ties can make the test conservative. The bound does not apply to the observed fraction conditional on one bank.

For the injected comparison we reproduced the paired remedy audit's Poisson draws in their original order at 5%, 10%, 20% and 40%, reporting only 20%. For each source and target cell the mean increment was 20% of its mean score over that cell and its eligible graph neighbours. We added the same realized increment to every reference group containing that cell. Sparse incidence matrices applied these updates without regenerating the tissue. A gain is a new rejection and a loss is a baseline rejection absent after injection. Net gain is their difference divided by the number of tests.

Before analysing tissue, a tied 40-target enumeration gave one rejection. In a separate two-feature example with 38 overlapping references, the sparse update and complete reconstruction both gave doubled ranks 40 and 2 out of 200. The real-data audit replayed target generation and compared each unrestricted baseline score rank with E4. For each placement it also checked the test count, baseline rejections and the numbers rejected, gained and lost at all four injection levels against the archived remedy analysis.

## Feasibility and pooled results

All 2,453 target masks replayed exactly. All 16,166 unrestricted baseline ranks and all archived counts at the placement level agreed. Every one of the 14 strata reached 199 fresh placements. Of 4,800 reference requests in 24 batches, 1,825 failed and 2,975 succeeded. We used 2,786 successes and set aside 189 after the required banks were full. The 400-cell lung stratum required eight batches with 203 successes in 1,600 requests. At 100 cells the two Slide-tags sections yielded 229/600 and 343/400 successes. The other 11 strata each yielded 200/200. The 400-cell Slide-tags comparison was unavailable in the original experiment and remains outside this control.

Rates pool mask-by-source tests within platform. Baseline and post-injection denominators are identical within each row. The same targets, features and realized injections enter both reference methods.

| Platform | Reference | Tests | Baseline | After 20% injection | Gained | Lost | Net, points |
|---|---|---:|---:|---:|---:|---:|---:|
| MERFISH/MERSCOPE | N0 | 10,800 | 1,791 (16.58%) | 2,234 (20.69%) | 1,196 | 753 | +4.10 |
| MERFISH/MERSCOPE | Known law | 10,800 | 438 (4.06%) | 974 (9.02%) | 701 | 165 | +4.96 |
| Slide-tags | N0 | 1,046 | 479 (45.79%) | 414 (39.58%) | 1 | 66 | −6.21 |
| Slide-tags | Known law | 1,046 | 36 (3.44%) | 50 (4.78%) | 19 | 5 | +1.34 |
| Xenium | N0 | 4,320 | 1,281 (29.65%) | 1,580 (36.57%) | 396 | 97 | +6.92 |
| Xenium | Known law | 4,320 | 163 (3.77%) | 309 (7.15%) | 191 | 45 | +3.38 |

With the known placement law, pooled baseline rejection lay between 3.44% and 4.06%. Detection after injection remained low. The high unrestricted post-injection rates include many calls already present before injection. Slide-tags provides a particularly clear example. The positive injection removed 66 unrestricted calls and created only one, consistent with the predominantly lower expression in transferred groups observed in the [directional audit](scores.md). Two-sided detection can fall when an upward perturbation reduces an initial deficit.

## Variation across sections and sizes

Each entry gives baseline and post-injection rejection percentages for the known-law comparison. The [stratum table](../../results/revision/known_law/strata.tsv) reports both methods and all transition counts. Each section and size uses one fixed reference bank per method.

| Section | 100 cells, before / after | 400 cells, before / after |
|---|---:|---:|
| D2 M1-1 | 4.50 / 10.17 | 2.11 / 9.72 |
| D2 M1-2 | 2.72 / 5.22 | 4.61 / 11.61 |
| D2 M1-3 | 4.78 / 7.56 | 5.61 / 9.83 |
| D4 L1_Puck1 | 3.08 / 4.10 | — |
| D4 L2_Puck1 | 3.66 / 5.18 | — |
| S1 GSM9509134 | 1.50 / 3.60 | 3.33 / 7.50 |
| S2 GSM7780153 | 3.25 / 4.13 | 5.00 / 9.50 |
| S2 GSM7780154 | 4.13 / 7.38 | 5.63 / 12.00 |

Pooled over available sizes within each section, known-law baseline rates ranged from 1.70% in lung to 5.19% in M1-3. A pooled platform result can conceal conservative strata. Small numbers of successful placements, discrete counts and shared reference banks limit precision. We report the observed variation directly. A bootstrap over targets alone would omit variation from drawing another bank. The eight sections include three from one mouse, and the original template changes with size.

No reference exactly reproduced a target's member set. For Slide-tags the average fraction of a target shared with a known-law reference was 28.62%, compared with 1.41% for N0. Accounting for overlap propagates injected signal to the references as well as the target. Detection depends on overlap, the local baseline, count discreteness and the distribution of locations that can accommodate the shape. These data cannot disentangle their separate effects.

This control illustrates the consequences of reproducing the sampling process when it is known. Actual lineage growth may generate different groups. The result supplies neither a deployable correction nor evidence of sensitivity to a biological clone effect. Marker panels, placements and the injection model were already known when this follow-up was planned. All formal decisions remain unchanged.

## Reproduction

Use the pinned environment with processed sections and the archived E1, E3, E4, G2 and remedy results available. Run `python -m spaceclones.revisit_known_law` and `python -m pytest -q tests/test_revisit_known_law.py` from the project directory.

The [output directory](../../results/revision/known_law/) contains `platform.tsv`, `section.tsv`, `size.tsv` and `strata.tsv`. Each uses the method codes `N0` and `known_law`. All rate columns use fractions. The [coverage table](../../results/revision/known_law/coverage.tsv) separates original targets from fresh requests and includes hashes of the member arrays. The [batch log](../../results/revision/known_law/batches.tsv) gives seeds and successes in draw order. The [verification table](../../results/revision/known_law/verification.tsv) records archive checks. The `rank_before` and `rank_after` lists in `masks.parquet` contain doubled inclusive ranks in the column order in `panels.tsv`. The [manifest](../../results/revision/known_law/manifest.json) records input and output hashes and the synthetic checks.
