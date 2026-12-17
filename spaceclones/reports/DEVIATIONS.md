# Deviations and unavailable analyses



## Execution record

- Acquisition began after the lattice check. Listing probes, literature verification and software preparation ran alongside setup. Transfers were queued in priority order with independent public sources fetched concurrently. Data admission used processed files only. No account or author contact was used. The network retried transient failures. Some concurrent exploratory metadata and setup calls lack individual CPU measurements. Wall time includes waits. The initial reference run is charged at elapsed time. The port ran concurrently and its CPU time is recorded separately.
- The reported Python environment includes installed dependencies for available analyses. A package-name collision was corrected before the admission run by replacing the unrelated pycea package with pycea-lineage. The reference and port were run on the same core libraries. Extra optional packages were resolved after the lattice calculation started.
- R and Rscript were unavailable. RCTD, C-SIDE, cellAdmix, smiDE and [SPLIT](https://www.nature.com/articles/s41592-026-03089-8) could not be run. The GPU had less than the specified memory for resolVI. The tool screen found [MisTIC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12724677/), but its scripts and ProSeg are outside the approved installation list. Squidpy lacked a wheel-only dependency solution. The interaction analysis uses LIANA where feasible. Transcript-level arms are limited to datasets with usable molecules. No variogram surrogate was implemented.
- Sampling a single clone requires a definition of the background. The range test uses the observed clone and complement. The autocorrelation graph links pairs within the clone. The synthetic pseudobulk comparison draws disjoint, equally sized controls. These implementations do not reproduce the multiclone analyses in the cited studies. The calibration screen uses marginal p-values. Dropped tests are not rerandomized to obtain a pass. A nominally valid test can also miss the screen due to sampling variability, discrete counts or ties.
- Tissue labels, expression and locations are held fixed when sampling masks. Only the upper and lower intrinsic strata are interpreted separately. The complete intrinsic pool enters the mechanism contrast. The local covariance model uses a quadratic trend and adjacent other-type counts. The additional same-type covariate and overlap-ratio correction are absent. Sparse matrix implementations were checked against dense results. Simulated and observed masks are evaluated subject to the geometric feasibility and matching constraints. Failed placements are reported without assigning p-values.
- The projection uses a timed first section, panel-size ratios and a sampled interaction call per condition. Runtime can vary sharply across sections. The Monte Carlo reference bank is shared within a condition. Bootstrap intervals do not account for reference bank variability, selection of the larger class or donor nesting.
- The protocol and configuration were not externally registered. The literature screen detected related prior work. This is an independent benchmark. No priority claim is warranted.

## Resolution and scope

- Monte Carlo p-values are discrete. With 199 draws the two-sided floor for T2 is 0.01. At a Benjamini–Hochberg target of 5%, at least one fifth of the tested genes must have p-values below their common qualifying cutoff for even one call. The plus-one T3 empirical floor is 1/12001. With 121 or more genes Bonferroni adjustment makes the strict 0.01 cutoff unattainable. The discovery counts therefore do not measure error control on their own.
- S1 used the Dong et al. [lung reference](https://cellxgene.cziscience.com/collections/bd552f76-1f1b-43a3-b9ee-0aace57e90d6), attributed under CC BY 4.0, with cell-type assignments collapsed to broad classes. Matching is by tissue and study, not individual. Nucleus-only measurements restrict transcripts to assigned matrix cells, overlapping the nucleus with quality value at least 20. The paired comparison changes depth and nuclear enrichment as well as boundary exposure. Its sign alone cannot identify transfer.
- BMKMANU S3000 is reported in a separate stratum outside the named platform list. Where a processed section has neither labels nor typed cells, the analysis of intrinsic genes treats all cells as eligible. This is a separate, more heterogeneous target population. The instrument screen uses at most the five sections per dataset and platform scheduled at the top level, requiring 1,000 eligible cells per analysed section.
- A section’s successful mask count may be smaller than its target. Inference for transferred shapes conditions on feasibility. The configuration and tested code fix a finite number of placement attempts per template. Clades repeated across tree depths are retained as duplicate records but counted only once for the primary geometry summary. Distinct nested clades still share cells.


## Additional robustness checks

- The measurement comparison in the mechanism gate pools genes and derived scores per mask. Those endpoints are correlated. The gene-class comparison includes the middle third of the intrinsic ranking. The supplementary table also compares foreign markers with just the outer thirds and splits the measurement contrast by class. These descriptive checks were added during computation. They do not determine the verdict. The primary cross-platform endpoint takes the larger eligible rate. Its intervals condition on the chosen endpoint.
- Across several data sources each platform has its own section limit. This retains the separate Slide-tags and bead-array strata of D4 and the distinct imaging platforms in S3. At the second scale level, paired nuclear counts were evaluated wherever available as an extra measurement check. The interaction arm stops on a section after three failed evaluations. An unavailable interaction test does not imply absence of communication.
- The calibration comparison uses all genes meeting the expression filter. The original size and generator grid feeds the base comparison and the power calculation. Where the chosen scale omits a required misspecification, the calibration step draws additional masks for that perturbation only. Method-specific coverage and per-mask failures accompany the estimates. Power is conditional on successful placements and two methods can therefore have different denominators. A field shift moves a single binary label. When the only eligible type cannot be removed, the alternative eligibility check can add a non-eligible type alone. Unlabelled sections do not support this check.
- Complete coverage is required for selection. The protocol maps no selected null to a negative remedy verdict, including when a required scenario is unavailable. This is a failure to meet the benchmark standard. It cannot establish that all alternatives are miscalibrated. Section intervals with few sections use whole simulated labels as the resampling unit and condition on the reference draws.


## Extended data and source checks

- The matched geometry analysis compares the selected marker endpoint at shared sizes within each section. Its equal section weights differ from the primary pooled comparison. The B sensitivity doubles the number of ranks including the observed value, from 200 to 400. It holds the primary section, size and generator strata fixed, verifies the original rank histograms and retains matched placements. The supplementary summed-score check reuses these draws. This additional check addresses the difference between summed-marker results and the panel of individual genes used for method selection. Neither check changes a gate. The source and extended stages are separately timed after G4.
- In the PEtracer reconstruction the prespecified spatial graph included malignant cells only. The source restricts by tumour ID and uses a pooled coordinate graph. A post hoc reconstruction checks this broader population, verifying the deposited counts, section order and coordinates. Its ranking is reported separately. The exact original software and published numerical outputs have not been verified. The published code was read as text only.
- An unrestricted re-analysis result and one based on spatially restricted swaps differ in their null hypotheses. Failed reproduction, incomplete calibration, a small number of biological specimens and lack of an independent positive control preclude conclusions about the fraction of previously published calls affected.



## Scattered-label exclusions

| dataset   | section_id   | platform         | test   |    rate | passed   |       seed | diagnostic                                     |   mc_floor |   genes |   clones |   tests |   ties_at_one |
|:----------|:-------------|:-----------------|:-------|--------:|:---------|-----------:|:-----------------------------------------------|-----------:|--------:|---------:|--------:|--------------:|
| D2        | M1-1         | MERFISH/MERSCOPE | T2     | 0.02774 | False    |  349994170 | outside band; check ties and null discreteness |  0.01      |     124 |      200 |   24800 |       0.1634  |
| D2        | M1-2         | MERFISH/MERSCOPE | T2     | 0.02375 | False    | 3362993401 | outside band; check ties and null discreteness |  0.01      |     124 |      200 |   24800 |       0.1961  |
| D2        | M1-3         | MERFISH/MERSCOPE | T2     | 0.0281  | False    | 3979523486 | outside band; check ties and null discreteness |  0.01      |     124 |      200 |   24800 |       0.1598  |
| S1        | GSM9509134   | Xenium           | T2     | 0.02444 | False    | 2421455852 | outside band; check ties and null discreteness |  0.01      |    4145 |      200 |  829000 |       0.3258  |
| S1        | GSM9509136   | Xenium           | T2     | 0.02866 | False    | 3196645510 | outside band; check ties and null discreteness |  0.01      |    3532 |      200 |  706400 |       0.1959  |
| S1        | GSM9509137   | Xenium           | T2     | 0.02974 | False    | 3761238665 | outside band; check ties and null discreteness |  0.01      |    4534 |      200 |  906800 |       0.2313  |
| S1        | GSM9509139   | Xenium           | T2     | 0.02678 | False    | 3574042082 | outside band; check ties and null discreteness |  0.01      |    3781 |      200 |  756200 |       0.2437  |
| D4        | B94_04       | bead array       | T2     | 0.01839 | False    | 2399884595 | outside band; check ties and null discreteness |  0.01      |   10662 |      200 | 2132400 |       0.3475  |
| D4        | B94_20       | bead array       | T2     | 0.02599 | False    | 1858738371 | outside band; check ties and null discreteness |  0.01      |    6172 |      200 | 1234400 |       0.1676  |
| D4        | B99_22       | bead array       | T2     | 0.0208  | False    | 1387876050 | outside band; check ties and null discreteness |  0.01      |    7537 |      200 | 1507400 |       0.2463  |
| D4        | C12_01       | bead array       | T2     | 0.02531 | False    |  927009089 | outside band; check ties and null discreteness |  0.01      |    4161 |      200 |  832200 |       0.1854  |
| D4        | C12_02       | bead array       | T2     | 0.02022 | False    | 1861837589 | outside band; check ties and null discreteness |  0.01      |    9918 |      200 | 1983600 |       0.3084  |
| D4        | L1_Puck1     | Slide-tags       | T2     | 0.02611 | False    | 1617542201 | outside band; check ties and null discreteness |  0.01      |   21255 |      200 | 4251000 |       0.2698  |
| D4        | L2_Puck1     | Slide-tags       | T2     | 0.02836 | False    |  296201541 | outside band; check ties and null discreteness |  0.01      |   20798 |      200 | 4159600 |       0.2326  |
| D4        | L3_Puck1     | Slide-tags       | T2     | 0.02859 | False    | 3338922265 | outside band; check ties and null discreteness |  0.01      |   20765 |      200 | 4153000 |       0.2284  |
| D4        | L3_Puck2     | Slide-tags       | T2     | 0.02876 | False    | 2865188490 | outside band; check ties and null discreteness |  0.01      |   16953 |      200 | 3390600 |       0.1805  |
| D4        | L4_Puck1     | Slide-tags       | T2     | 0.02616 | False    | 2413379617 | outside band; check ties and null discreteness |  0.01      |   19451 |      200 | 3890200 |       0.2456  |
| D5        | GSM9269159   | bead array       | T2     | 0.01359 | False    | 2664673784 | outside band; check ties and null discreteness |  0.01      |   24708 |      200 | 4941600 |       0.6065  |
| D5        | GSM9269159   | bead array       | T3     | 0.02525 | False    | 2664673784 | outside band; check ties and null discreteness |  8.333e-05 |   24708 |      200 | 4941600 |       0.562   |
| D5        | GSM9269159   | bead array       | T4     | 0.02253 | False    | 2664673784 | outside band; check ties and null discreteness |  0.005     |   24708 |      200 | 4941600 |       0.01987 |
| D5        | GSM9269159   | bead array       | T5     | 0.02554 | False    | 2664673784 | outside band; check ties and null discreteness |  0         |   24708 |      200 | 4941600 |       0.2595  |
| D5        | GSM9269160   | bead array       | T2     | 0.01718 | False    | 1935995624 | outside band; check ties and null discreteness |  0.01      |   13933 |      200 | 2786600 |       0.5306  |
| D5        | GSM9269160   | bead array       | T4     | 0.02723 | False    | 1935995624 | outside band; check ties and null discreteness |  0.005     |   13933 |      200 | 2786600 |       0.01485 |
| D5        | GSM9269161   | bead array       | T2     | 0.01447 | False    | 4206830387 | outside band; check ties and null discreteness |  0.01      |    8398 |      200 | 1679600 |       0.7394  |
| D5        | GSM9269161   | bead array       | T3     | 0.02525 | False    | 4206830387 | outside band; check ties and null discreteness |  8.333e-05 |    8398 |      200 | 1679600 |       0.6979  |
| D5        | GSM9269161   | bead array       | T4     | 0.01796 | False    | 4206830387 | outside band; check ties and null discreteness |  0.005     |    8398 |      200 | 1679600 |       0.01788 |
| D5        | GSM9269161   | bead array       | T5     | 0.02016 | False    | 4206830387 | outside band; check ties and null discreteness |  0         |    8398 |      200 | 1679600 |       0.3679  |
| D5        | GSM9269162   | bead array       | T2     | 0.01254 | False    | 3622316700 | outside band; check ties and null discreteness |  0.01      |   10098 |      200 | 2019600 |       0.7141  |
| D5        | GSM9269162   | bead array       | T3     | 0.02383 | False    | 3622316700 | outside band; check ties and null discreteness |  8.333e-05 |   10098 |      200 | 2019600 |       0.6791  |
| D5        | GSM9269162   | bead array       | T4     | 0.01828 | False    | 3622316700 | outside band; check ties and null discreteness |  0.005     |   10098 |      200 | 2019600 |       0.02286 |
| D5        | GSM9269162   | bead array       | T5     | 0.01944 | False    | 3622316700 | outside band; check ties and null discreteness |  0         |   10098 |      200 | 2019600 |       0.3568  |
| D5        | GSM9269163   | bead array       | T2     | 0.01287 | False    | 2587358699 | outside band; check ties and null discreteness |  0.01      |    8649 |      200 | 1729800 |       0.6852  |
| D5        | GSM9269163   | bead array       | T3     | 0.02522 | False    | 2587358699 | outside band; check ties and null discreteness |  8.333e-05 |    8649 |      200 | 1729800 |       0.6444  |
| D5        | GSM9269163   | bead array       | T4     | 0.02205 | False    | 2587358699 | outside band; check ties and null discreteness |  0.005     |    8649 |      200 | 1729800 |       0.02797 |
| D5        | GSM9269163   | bead array       | T5     | 0.0215  | False    | 2587358699 | outside band; check ties and null discreteness |  0         |    8649 |      200 | 1729800 |       0.2731  |
| S2        | GSM7780154   | Xenium           | T2     | 0.02926 | False    | 3425248689 | outside band; check ties and null discreteness |  0.01      |     312 |      200 |   62400 |       0.1985  |
| S3        | GSM9238728   | CosMx            | T2     | 0.02711 | False    | 3830275503 | outside band; check ties and null discreteness |  0.01      |    1000 |      200 |  200000 |       0.1898  |
| S3        | GSM9238729   | CosMx            | T2     | 0.01935 | False    | 4073843864 | outside band; check ties and null discreteness |  0.01      |    1000 |      200 |  200000 |       0.2471  |
| S3        | GSM9238730   | MERFISH/MERSCOPE | T2     | 0.02243 | False    | 2845423156 | outside band; check ties and null discreteness |  0.01      |     255 |      200 |   51000 |       0.3555  |
| S3        | GSM9238731   | MERFISH/MERSCOPE | T2     | 0.01211 | False    | 1036080892 | outside band; check ties and null discreteness |  0.01      |     251 |      200 |   50200 |       0.5954  |
| S3        | GSM9238731   | MERFISH/MERSCOPE | T3     | 0.024   | False    | 1036080892 | outside band; check ties and null discreteness |  8.333e-05 |     251 |      200 |   50200 |       0.5686  |
| S3        | GSM9238731   | MERFISH/MERSCOPE | T4     | 0.02141 | False    | 1036080892 | outside band; check ties and null discreteness |  0.005     |     251 |      200 |   50200 |       0.06769 |
| S3        | GSM9238731   | MERFISH/MERSCOPE | T5     | 0.02209 | False    | 1036080892 | outside band; check ties and null discreteness |  0         |     251 |      200 |   50200 |       0.2712  |
| S3        | GSM9238733   | MERFISH/MERSCOPE | T2     | 0.02145 | False    |  155410284 | outside band; check ties and null discreteness |  0.01      |     220 |      200 |   44000 |       0.3365  |
| S3        | GSM9238734   | MERFISH/MERSCOPE | T2     | 0.01314 | False    | 4247198861 | outside band; check ties and null discreteness |  0.01      |     255 |      200 |   51000 |       0.5694  |
| S3        | GSM9238734   | MERFISH/MERSCOPE | T3     | 0.02451 | False    | 4247198861 | outside band; check ties and null discreteness |  8.333e-05 |     255 |      200 |   51000 |       0.5315  |
| S3        | GSM9238734   | MERFISH/MERSCOPE | T4     | 0.02284 | False    | 4247198861 | outside band; check ties and null discreteness |  0.005     |     255 |      200 |   51000 |       0.06957 |
| S3        | GSM9238734   | MERFISH/MERSCOPE | T5     | 0.02494 | False    | 4247198861 | outside band; check ties and null discreteness |  0         |     255 |      200 |   51000 |       0.2287  |
| S4        | GSM8513810   | CosMx            | T2     | 0.02706 | False    | 3623298392 | outside band; check ties and null discreteness |  0.01      |    1000 |      200 |  200000 |       0.1726  |
| D7        | GSM8979564   | BMKMANU S3000    | T2     | 0.01725 | False    |  925779364 | outside band; check ties and null discreteness |  0.01      |   22688 |      200 | 4537600 |       0.5824  |
| D7        | GSM8979564   | BMKMANU S3000    | T3     | 0.02752 | False    |  925779364 | outside band; check ties and null discreteness |  8.333e-05 |   22688 |      200 | 4537600 |       0.5624  |
| D7        | GSM8979564   | BMKMANU S3000    | T4     | 0.02208 | False    |  925779364 | outside band; check ties and null discreteness |  0.005     |   22688 |      200 | 4537600 |       0.03137 |
| D7        | GSM8979564   | BMKMANU S3000    | T5     | 0.02458 | False    |  925779364 | outside band; check ties and null discreteness |  0         |   22688 |      200 | 4537600 |       0.3535  |
| D7        | GSM8979565   | BMKMANU S3000    | T2     | 0.01668 | False    | 1895122926 | outside band; check ties and null discreteness |  0.01      |   23240 |      200 | 4648000 |       0.5806  |
| D7        | GSM8979565   | BMKMANU S3000    | T3     | 0.02783 | False    | 1895122926 | outside band; check ties and null discreteness |  8.333e-05 |   23240 |      200 | 4648000 |       0.5596  |
| D7        | GSM8979565   | BMKMANU S3000    | T4     | 0.02146 | False    | 1895122926 | outside band; check ties and null discreteness |  0.005     |   23240 |      200 | 4648000 |       0.03232 |
| D7        | GSM8979565   | BMKMANU S3000    | T5     | 0.0246  | False    | 1895122926 | outside band; check ties and null discreteness |  0         |   23240 |      200 | 4648000 |       0.3525  |
| D7        | GSM8979566   | BMKMANU S3000    | T2     | 0.01616 | False    |  670061504 | outside band; check ties and null discreteness |  0.01      |   21581 |      200 | 4316200 |       0.5692  |
| D7        | GSM8979566   | BMKMANU S3000    | T3     | 0.02762 | False    |  670061504 | outside band; check ties and null discreteness |  8.333e-05 |   21581 |      200 | 4316200 |       0.5469  |
| D7        | GSM8979566   | BMKMANU S3000    | T4     | 0.02152 | False    |  670061504 | outside band; check ties and null discreteness |  0.005     |   21581 |      200 | 4316200 |       0.02609 |
| D7        | GSM8979566   | BMKMANU S3000    | T5     | 0.02445 | False    |  670061504 | outside band; check ties and null discreteness |  0         |   21581 |      200 | 4316200 |       0.3321  |
| D7        | GSM8979567   | BMKMANU S3000    | T2     | 0.01575 | False    | 1331261916 | outside band; check ties and null discreteness |  0.01      |   22058 |      200 | 4411600 |       0.5672  |
| D7        | GSM8979567   | BMKMANU S3000    | T3     | 0.02665 | False    | 1331261916 | outside band; check ties and null discreteness |  8.333e-05 |   22058 |      200 | 4411600 |       0.5476  |
| D7        | GSM8979567   | BMKMANU S3000    | T4     | 0.02103 | False    | 1331261916 | outside band; check ties and null discreteness |  0.005     |   22058 |      200 | 4411600 |       0.03733 |
| D7        | GSM8979567   | BMKMANU S3000    | T5     | 0.02425 | False    | 1331261916 | outside band; check ties and null discreteness |  0         |   22058 |      200 | 4411600 |       0.3315  |
| D7        | GSM8979568   | BMKMANU S3000    | T2     | 0.01762 | False    | 3174791578 | outside band; check ties and null discreteness |  0.01      |   21625 |      200 | 4325000 |       0.5326  |
| D7        | GSM8979568   | BMKMANU S3000    | T3     | 0.02916 | False    | 3174791578 | outside band; check ties and null discreteness |  8.333e-05 |   21625 |      200 | 4325000 |       0.5125  |
| D7        | GSM8979568   | BMKMANU S3000    | T4     | 0.02415 | False    | 3174791578 | outside band; check ties and null discreteness |  0.005     |   21625 |      200 | 4325000 |       0.03532 |
| D7        | GSM8979568   | BMKMANU S3000    | T5     | 0.02692 | False    | 3174791578 | outside band; check ties and null discreteness |  0         |   21625 |      200 | 4325000 |       0.2961  |

## Unavailable arms

Full table in [E2/tables/arms.tsv](../results/E2/tables/arms.tsv).

| dataset   | section_id   | platform         | arm     | ratio   | status   | reason               |
|:----------|:-------------|:-----------------|:--------|:--------|:---------|:---------------------|
| D2        | M1-1         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M1-2         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M1-3         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M1-4         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M2-1         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M3-1         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M3-2         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M3-3         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M3-4         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D4        | B94_04       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | B94_20       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | B94_23       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | B95_24       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | B99_22       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_01       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_02       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_03       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_04       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_05       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_09       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_10       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_12       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C27_11       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C36_09       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C36_10       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C36_11       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C44_06       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C44_08       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | Curio_001    | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | Curio_002    | bead array       | foreign |         | skipped  | no_eligible_contrast |

## Design coverage

Full table in [E3/tables/omissions.tsv](../results/E3/tables/omissions.tsv).

| dataset   | section_id   |   size | generator   | reason                                                                                                                                                                                                    | pilot   |
|:----------|:-------------|-------:|:------------|:----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:--------|
| S1        | GSM9509138   |        |             | Eligible cells 27 below 1000                                                                                                                                                                              |         |
| D4        | B94_23       |        |             | Eligible cells 299 below 1000                                                                                                                                                                             |         |
| D4        | B95_24       |        |             | Eligible cells 196 below 1000                                                                                                                                                                             |         |
| D2        | M1-1         |     25 | scattered   | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill the … | True    |
| D2        | M1-1         |     25 | fpp50       | T7 Please check if appropriate organism/ID type was provided! Allowed proportion (0.98) of missing resource elements exceeded (0.98). Too few features from the resource were found in the data. [A2m, A… | True    |
| D2        | M1-1         |     25 | transplant  | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0.04. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill t… | True    |
| D2        | M1-1         |   1600 | transplant  | All requested templates rejected                                                                                                                                                                          | True    |
| D2        | M1-1         |     25 | scattered   | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0.04. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill t… | False   |
| D2        | M1-1         |     25 | scattered   | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0.0294. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill… | False   |
| D2        | M1-1         |     25 | scattered   | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0.04. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill t… | False   |
| S1        | GSM9509134   |    400 | transplant  | Placed 24 of 200                                                                                                                                                                                          | False   |
| S1        | GSM9509135   |     25 | transplant  | Placed 132 of 200                                                                                                                                                                                         | False   |
| S1        | GSM9509135   |    100 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| S1        | GSM9509135   |    100 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| S1        | GSM9509135   |    400 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| S1        | GSM9509135   |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| S1        | GSM9509136   |     25 | transplant  | Placed 179 of 200                                                                                                                                                                                         | False   |
| S1        | GSM9509136   |    100 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| S1        | GSM9509136   |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| D4        | B94_04       |    400 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| D4        | B94_04       |    400 | transplant  | Placed 1 of 200                                                                                                                                                                                           | False   |
| D4        | B94_20       |    100 | transplant  | Placed 4 of 200                                                                                                                                                                                           | False   |
| D4        | B94_20       |    400 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| D4        | B94_20       |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| D4        | B99_22       |    100 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| D4        | B99_22       |    400 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| D4        | B99_22       |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| D4        | L1_Puck1     |    100 | transplant  | Placed 65 of 200                                                                                                                                                                                          | False   |
| D4        | L1_Puck1     |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| D4        | L2_Puck1     |    100 | transplant  | Placed 164 of 200                                                                                                                                                                                         | False   |

## Incomplete reference distributions

Full table in [E4/tables/failures.tsv](../results/E4/tables/failures.tsv).

| platform      | null   |   size | generator   | scenario    | reason                          |   clones |
|:--------------|:-------|-------:|:------------|:------------|:--------------------------------|---------:|
| BMKMANU S3000 | N0     |     25 | fpp         | corrupt     | Too few distinct boundary swaps |        1 |
| BMKMANU S3000 | N0     |     25 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N0     |    100 | fpp         | corrupt     | Too few distinct boundary swaps |        4 |
| BMKMANU S3000 | N0     |    100 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N0     |    400 | fpp         | corrupt     | Too few distinct boundary swaps |       33 |
| BMKMANU S3000 | N0     |    400 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N1     |     25 | fpp         | corrupt     | Too few distinct boundary swaps |        1 |
| BMKMANU S3000 | N1     |     25 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N1     |    100 | fpp         | corrupt     | Too few distinct boundary swaps |        4 |
| BMKMANU S3000 | N1     |    100 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N1     |    400 | fpp         | corrupt     | Too few distinct boundary swaps |       33 |
| BMKMANU S3000 | N1     |    400 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N2     |     25 | fpp         | corrupt     | Too few distinct boundary swaps |        1 |
| BMKMANU S3000 | N2     |     25 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N2     |     25 | scattered   | base        | 200 failures                    |      546 |
| BMKMANU S3000 | N2     |    100 | fpp         | base        | 200 failures                    |        2 |
| BMKMANU S3000 | N2     |    100 | fpp         | corrupt     | 200 failures                    |        1 |
| BMKMANU S3000 | N2     |    100 | fpp         | corrupt     | Too few distinct boundary swaps |        4 |
| BMKMANU S3000 | N2     |    100 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N2     |    100 | scattered   | base        | 200 failures                    |      598 |
| BMKMANU S3000 | N2     |    400 | fpp         | base        | 200 failures                    |      352 |
| BMKMANU S3000 | N2     |    400 | fpp         | corrupt     | 200 failures                    |      289 |
| BMKMANU S3000 | N2     |    400 | fpp         | corrupt     | Too few distinct boundary swaps |       33 |
| BMKMANU S3000 | N2     |    400 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N2     |    400 | fpp25       | fpp25       | 200 failures                    |      203 |
| BMKMANU S3000 | N2     |    400 | scattered   | base        | 200 failures                    |      600 |
| BMKMANU S3000 | N3     |     25 | fpp         | corrupt     | Too few distinct boundary swaps |        1 |
| BMKMANU S3000 | N3     |     25 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N3     |    100 | fpp         | corrupt     | Too few distinct boundary swaps |        4 |
| BMKMANU S3000 | N3     |    100 | fpp         | eligibility | No alternative cell type        |      600 |