# Which cells enter a transferred clone?

**In both Slide-tags sections, transferred shapes repeatedly sampled cells with low marker scores.** The average squared standardized difference was 5.064. Its estimated contribution from a shift in the centre was 4.696, compared with 0.368 from variation between successful placements. The shift persisted for per-cell marker proportions. In each of the three MERFISH/MERSCOPE sections, variation between placements was the larger component. The Xenium sections differed from one another.

This [exploratory analysis](selection_design.md) followed the observation that the raw score was lower inside the transferred label in 541 of 544 Slide-tags rejections. It uses all successful placements in the original comparison, including those without rejections. It left the primary decisions unchanged.

## What contributes to the squared difference?

For each marker source, we compared a sum over the selected cells with its expectation for a uniformly sampled set of the same size. We used the original test's feature scale, midranks for T1 and untransformed values for T2. Given a set of size $k$ from $N$ eligible cells, we divided the centred sum by $\sqrt{k(1-k/N)s^2}$, where $s^2$ is the sample variance of that feature over eligible cells. This defines a signed difference $z$ in random-sampling standard deviations. The calculation requires no normal approximation. The original T2 decisions still use empirical tails.

Across $m$ successful placements, $M$ is the mean of $z^2$, $V$ is the sample variance of $z$ with divisor $m-1$, and $B=M-V$ is the mean product of $z$ over distinct ordered pairs of placements. If placements are independent draws conditional on tissue and success, $B$ estimates the squared shift from the uniform-sampling centre. Negative estimates from sampling noise are retained. The components describe a second moment. They cannot apportion the number of rejected tests.

We weighted valid sources equally within size, sizes equally within section and sections equally within platform. We calculated $B$ before averaging, so oppositely signed source shifts can cancel in mean $z$ while both contribute to $B$. The raw endpoint sums all markers assigned to a source, the fraction divides each cell's source sum by its total detected counts, and the library endpoint uses total counts alone.

| Platform | Endpoint | Transferred mean z | M | V | B | Scattered M | Scattered V | Scattered B |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| MERFISH/MERSCOPE | Raw | −0.266 | 2.372 | 2.235 | 0.137 | 0.975 | 0.977 | −0.002 |
| MERFISH/MERSCOPE | Fraction | −0.252 | 2.240 | 2.097 | 0.143 | 0.976 | 0.978 | −0.002 |
| MERFISH/MERSCOPE | Library | +0.648 | 14.331 | 13.470 | 0.861 | 1.017 | 1.021 | −0.003 |
| Slide-tags | Raw | −1.981 | 5.064 | 0.368 | 4.696 | 1.002 | 1.001 | 0.001 |
| Slide-tags | Fraction | −1.941 | 4.892 | 0.379 | 4.513 | 1.009 | 1.008 | 0.001 |
| Slide-tags | Library | −3.553 | 15.153 | 2.331 | 12.822 | 1.061 | 1.065 | −0.004 |
| Xenium | Raw | −0.523 | 5.364 | 1.729 | 3.635 | 1.006 | 1.005 | 0.001 |
| Xenium | Fraction | −0.414 | 5.492 | 2.373 | 3.119 | 1.036 | 1.036 | 0.000 |
| Xenium | Library | −0.694 | 14.220 | 8.627 | 5.593 | 1.021 | 1.021 | 0.000 |

Values are rounded independently. [Platform estimates](../../results/revision/selection/platform.tsv) include both generators at full precision.

## Coverage of eligible cells

The depth ratio divides mean library size among selected cells, counting repeated selections, by the mean among eligible cells. For each cell, its inclusion weight $w_i$ is its number of selections divided by all selections in that stratum. The effective fraction $1/(N\sum_i w_i^2)$ describes concentration of those weights. Uniform weights give the full population. Even a uniform random sampler can give a much smaller empirical fraction with a finite number of placements. The table therefore includes the observed scattered comparison. Different numbers of successful placements also affect this comparison.

| Platform and section | Transferred masks | Raw M | Raw V | Raw B | Depth ratio | Effective fraction | Scattered fraction |
|---|---:|---:|---:|---:|---:|---:|---:|
| MERFISH/MERSCOPE M1-1 | 400 | 1.672 | 1.609 | 0.063 | 0.934 | 0.361 | 0.658 |
| MERFISH/MERSCOPE M1-2 | 400 | 1.655 | 1.574 | 0.081 | 1.008 | 0.239 | 0.470 |
| MERFISH/MERSCOPE M1-3 | 400 | 3.790 | 3.522 | 0.268 | 1.012 | 0.324 | 0.493 |
| Slide-tags L1_Puck1 | 65 | 4.240 | 0.407 | 3.833 | 0.787 | 0.040 | 0.701 |
| Slide-tags L2_Puck1 | 164 | 5.888 | 0.329 | 5.559 | 0.724 | 0.052 | 0.762 |
| Xenium GSM9509134 | 224 | 1.362 | 0.920 | 0.442 | 0.905 | 0.165 | 0.642 |
| Xenium GSM7780153 | 400 | 5.867 | 2.564 | 3.303 | 1.040 | 0.166 | 0.403 |
| Xenium GSM7780154 | 400 | 8.864 | 1.704 | 7.160 | 1.013 | 0.130 | 0.533 |

Across Slide-tags sections the depth ratio averaged 0.756 for transferred shapes and 1.002 for scattered labels. The corresponding effective fractions were 4.6% and 73.2%. The two sections contributed only size-100 placements. All ten raw source-by-section mean standardized differences were negative. A shift in the locations sampled can produce systematic score differences even when expression never enters placement. Lower depth alone does not explain why low ranks persisted after conversion to proportions. Sparse counts, composition and spatial gradients remain possible influences. The effective fraction cannot be interpreted as a number of independent observations.

See the [source](../../results/revision/selection/sources.tsv), [section and size](../../results/revision/selection/strata.tsv) and [section](../../results/revision/selection/section.tsv) tables for every comparison. The [placement schedule](../../results/revision/scores/coverage.tsv) records failed and unmatched settings. Averages across sections do not estimate donor heterogeneity or a platform effect. This diagnostic cannot establish a causal mechanism or identify a calibrated remedy.

## Reproduction checks

Before interpreting tissue results we [enumerated](../../results/revision/selection/enumeration.tsv) all 216 ordered triples of independent size-two draws from four synthetic cells. With and without midranks the mean moments were $M=V=1$ and $B=0$ to floating-point precision. Each observed centre also agreed with an independent calculation using empirical cell weights.

We reloaded the released count panels, used eligible-cell positions from the archive and replayed the original tests in the 14 [primary strata](../../results/revision/scores/exact_strata.tsv). The T1 calculation used dense midranks and tie-corrected normal tails. T2 counted both inclusive tails among 199 reference draws plus the observation. The [raw score checks](../../results/revision/selection/state.json) matched all 5,253 mask records for rejection, strict rejection and direction. The [388 source-level records](../../results/revision/selection/decisions.tsv) agreed with the earlier analysis, as did [platform totals](../../results/revision/selection/verification.tsv). No released feature was constant. Constant features would remain in the count audit and be excluded from moments.

Run `python -m spaceclones.revisit_selection` from the project directory with `PYTHONPATH=src` in the pinned environment after the score audit. The analysis uses the recorded reference seeds. It draws no new target masks.
