# Spatial sampling can mimic a clonal expression signal in spatial transcriptomics

## Abstract

### Background

Cells from a common ancestor can share a neighbourhood. We asked how often tests against other cells flag differences when a synthetic lineage label has no effect on expression.

### Results

We placed 54,911 synthetic groups on 33 sections across 6 platforms. The primary analysis used 2,453 placements of observed shapes on 8 sections. At nominal 5%, rejection rates for summed markers of neighbouring cell types were MERFISH/MERSCOPE 18.4% (12.1%–30.2%), Slide-tags 52.0% (49.5%–54.4%), Xenium 30.0% (5.4%–39.6%). The 95% intervals resampled sections or, for Slide-tags, placements alone. With equal section weights, transferred groups yielded 18.4%–49.7% versus 4.4%–5.3% for scattered groups. Pooled individual-marker rejection reached at most 14.8%. Slide-tags showed a shifted score distribution, MERFISH greater dispersion and Xenium both patterns. Evidence for misassignment was inconclusive. No correction met the joint coverage and calibration rule. Replaying the known placement law yielded 3.4%–4.1% rejection, rising to 4.8%–9.0% after a 20% spike.

### Conclusions

Summed markers can distinguish regions even when ancestry contributes nothing by design. Test spatially plausible null groups, report failed placements and seek regions where ancestry and location separate.

Keywords   Spatial transcriptomics, lineage tracing, spatial autocorrelation, randomization tests, differential expression

## Background

Consider a clone near a tumour boundary. Stromal markers could be higher there because of local signalling, neighbouring transcripts assigned across a cell boundary, or an inherited programme. Comparing the clone with cells from the tumour interior answers a useful question about measured differences. The same comparison cannot determine which explanation produced them.

SpaceBar contrasts expression across imaged barcode groups [1]. PEtracer reconstructs ancestry and compares lineage and spatial autocorrelation [2]. Segmentation errors can alter differential expression and interaction calls [3], while spatial differential expression models such as smiDE address dependence between locations [4]. The general risk of treating correlated cells as independent replicates is familiar in single-cell analysis [5].

The SOUR preprint describes joint estimation of spatial and heritable contributions to tumour heterogeneity [6]. Here the aim is diagnostic. We keep measured counts fixed and move synthetic labels across a section. Any association then arises without an assigned lineage effect. We measure how often a conventional test detects one, whether the result depends on aggregation or depth, and how much of the benchmark remains accessible to spatially restricted comparisons. We do not compare fitted models or estimate the error rate of published discoveries.

## Methods

### Estimand and analysis sequence

For a fixed section, marker panel and group size, the estimand is the fraction of successful placements and features yielding a nominal rejection. The synthetic label changes membership alone. Under this lineage null the measured expression field can still vary in space. A rejection counts as an error only if interpreted as evidence that ancestry caused the difference. It may be a valid detection of marginal association.

An autonomous AI agent planned implementation details and executed the study under SPACECLONES protocol version 2.0. The protocol fixed the decision rules before real-data results. The master seed was 20261215. Deterministic substreams use the section, experiment and condition identifiers. The lattice simulation used seed 20261216. AI also developed the follow-up analyses and drafted the manuscript. The protocol was not externally registered. The tests of score definition, alternative templates and depth, the paired power audit, the external regional comparison and the numerical supplement audit followed the primary results.

### Tissue and annotation

We required open processed counts, spatial positions convertible to micrometres, section identifiers and at least 1,000 eligible cells or spots in a section. We retained depositor annotations where possible. For label transfer we scaled each shared-gene library to 10,000, applied the log of one plus the count and selected the reference type centroid with the highest Pearson correlation. Correlations below 0.2 left cells unassigned. The preferred populations were malignant cells, epithelium and the most frequent type, in that order. Untyped sections contributed only where type was unnecessary. The null-label benchmark used raw counts, excluding individual genes with no variance or detected in fewer than 20 eligible cells on the released matrix.

Lineage and spatial resources included PEtracer mouse tumours [2, 7, 8], KP-Tracer [9, 10], including Slide-tags nuclei [11], SUMMIT [12, 13] and Spatio-DARLIN [14, 15]. Additional sections came from Xenium lung [16, 17, 18] and breast [19, 20, 21] collections, tissue arrays [22, 23, 24] and Spatial Touchstone [25, 26]. A dataset can contribute to instrument testing without supplying a usable marker panel or clone label.

We discarded Delaunay edges longer than 3 times the median nearest-neighbour distance.

The sensitivity graph symmetrized links to the 6 nearest neighbours. For labels of at least 10 members, we averaged the within-label neighbour fraction over members with positive degree, retaining all neighbours in the denominator. We recorded heterotypic contact, connected components, radius of gyration relative to an equal-density disc and a join count standardized against fixed-size random labelling of eligible cells. We estimated local density as 5 divided by the disc area enclosing the nearest 6 neighbours.

For PEtracer we considered seeded tumours and tree depths with median clade sizes nearest 25, 100, 400 cells. Duplicate memberships within a section counted once in the primary summaries.

### Markers of neighbouring cell types

PEtracer required at least 3 non-malignant types with at least 200 cells each for an external reference to qualify.

A gene was foreign if its mean in the eligible reference type was below 1% of the maximum across other types and fewer than 2% of eligible reference cells expressed it. We varied the mean cutoff to 0.5% and 5%. We assigned each marker to the type with highest mean expression and summed its full marker set to form a score. When no suitable dissociated reference was available, the reference used cells surrounded by their own type out to 2 graph steps. We grouped cells into 10 bins of heterotypic contact and resampled sections for pooled curves. We regressed each cell’s foreign count on summed adjacent foreign counts with an intercept. This slope does not identify a transfer probability.

For the Xenium nuclear arm we retained transcripts assigned to a matrix cell, overlapping the nucleus and passing a minimum quality value of 20. Cell identities and the reference marker sets remained fixed.

### Calibration with a known growth process

We simulated 300 tissues per architecture on a periodic 60 × 60 grid. Islands occupied the upper 30% of a Gaussian-smoothed white noise field (standard deviation 2.5 cells). For regional tissue we smoothed at 8 cells, standardized the field and set the stromal probability to 0.20 plus 0.10 times the field, clipped to 0.02–0.38. Poisson means per gene were 20 in stroma and either 2 or 0 in epithelium. We summed independent genes (set sizes 1, 5, 20). At each fixed transfer probability (0%, 5%, 10%, 20%), molecules moved independently to uniformly chosen destinations among the 4 cardinal neighbours.

We retained tissues whose largest epithelial component had at least 450 cells. Founders were sampled uniformly from this component with replacement. All founders in a tissue shared independent exponential edge times with mean 1. First arrivals defined nested clones of sizes 25, 100, 400. A normal approximation to sampling without replacement compared the clone mean with the remaining epithelium. Random priorities generated size-matched scattered labels. For growth-matched tests we ranked the first clone among all 200 placements, doubling the smaller inclusive tail and capping the result at unity. For power we added independent Poisson counts to the first clone of 100 cells. The increments averaged 5%, 10%, 20%, 40% of the baseline epithelial expectation for the 5-gene enriched score, before transfer at 10%. We bootstrapped complete tissues, keeping placements together and methods paired.

### Synthetic groups on measured tissue

A timing pilot selected L2, targeting up to 3 sections per dataset and platform and 200 labels per section, generator and size (25, 100, 400 cells). We sampled scattered labels uniformly without replacement. For first-passage growth, we sampled founders uniformly among eligible cells in components large enough to hold the clone. Each clone used fresh exponential edge times. For the robustness analysis we attempted local replacement of each member with probability 25%, sampling unused eligible cells within 10 times the median eligible nearest-neighbour distance. The larger dispersal setting was outside the selected schedule.

For each transplant we sampled uniformly among the smallest available templates at least as large as the target and subsampled excess members at random. After a uniform rotation and translation to a random eligible anchor, we assigned points to nearest unused eligible cells. We rejected placements when more than 10% of distances exceeded 2 times the median eligible nearest-neighbour distance. We allowed up to 200 attempts for each of up to 3 template draws per label. This conditions the comparison on tissue regions where the template fits.

### Statistical tests

We screened the individual-gene tests on 200 scattered labels of size 100 per section. We retained methods with marginal rejection frequencies of 3%–7% among individual genes in released counts at the 5% level. T1 was a tie-corrected rank sum. T2 compared the difference in means with 199 unrestricted draws. T3 divided the range of the clone and complement means by its average over 12,000 scrambles. The original call required a ratio of at least 2 and a Bonferroni-adjusted upper-tail probability strictly below 0.01. T4 tested positive Moran autocorrelation on a within-clone clique without self-links. T5 used a predictive t contrast against up to 5 disjoint, equally sized background pools. These synthetic pools supply no independent biological replication. T6 fitted a quadratic coordinate trend and adjusted for adjacent other-type expression of the same gene. The screen assessed pooled genes. It did not establish calibration for sums.

Non-foreign genes were split into 3 strata by Moran’s I on the induced eligible graph. We estimated rejection at 5% and 1% and applied Benjamini–Hochberg correction across individual genes per label. For scheduled interaction testing (T7), the CellPhoneDB implementation in LIANA [27] compared clone cells to adjacent non-eligible types with at least 5 neighbours. We log-transformed counts after scaling libraries to 10,000 and used species-specific resources. This endpoint did not enter the primary decision.

Two-sided mean tests double the smaller of the inclusive tail proportions after including the observed statistic. Labels of the same size within a section shared a reference bank. For pooled error rates we drew 2,000 bootstrap replicates, resampling sections when at least 3 contributed and labels otherwise. The 95% percentile intervals condition on the reference banks and the selected feature class. We did not adjust descriptive intervals for multiplicity.

### Alternative reference distributions

We considered unrestricted randomization (N0), regrowth (N1), rigid relocation (N2), translation with reflection at bounding-box edges (N3) and disjoint local pairs with random sign flips (N4). N3 shifted each mask separately. N4 greedily matched all members to unused controls within 10 median nearest-neighbour distances, minimizing squared differences in standardized heterotypic contact and neighbouring foreign expression. Incomplete matches were ineligible. Tests used 199 draws. Variogram matching (N5) was optional and was not run.

The full design assessed robustness to 25% local dispersal, transplantation, disjoint boundary swaps of 10% of members and altered eligibility. Where feasible we dropped the rarest eligible type if alternatives remained and added the most frequent non-eligible type. Boundary swaps and altered eligibility applied to ordinary growth. The transplantation scenario reused a subset of the base grid. These settings overlap and cannot be counted as independent replications.

For power we sampled up to 50 intrinsic genes per section. Independent Poisson increments had means of 5%, 10%, 20%, 40% of the average count over each cell and its eligible graph neighbours. We retained increments in any overlapping reference mask. The increments themselves were never misassigned, which may overstate power. Calibration used the full filtered gene panel. Only the sampled intrinsic genes entered the main injection experiment. A detection is any rejection after injection, including a rejection already present at baseline.

The supplemental resolution check used the primary geometry, platform, section and size combinations contributing to the cross-platform decision. With the same seeds we doubled the number of ranks available including the observed value, checking the shorter prefix against the original histograms. Differences were bootstrapped within paired observations, by section where possible. This check had no role in model selection.

We reused those draw matrices for the supplemental summed scores, including reference-defined markers below the individual-gene detection filter. The score for each source cell type was the sum of its markers across cells in the label. Two-sided empirical tests counted ties in both tails.

### Reconstruction of a lineage analysis

In the expanded tumour (M3, tumour 1) we linked cells sharing an ancestor within 10 days in the collapsed tree. Spatial edges joined malignant cells within 100 μm in a section. Following the source analysis we omitted section M3-3. We removed isolates separately for each graph. We evaluated raw-count Moran statistics with 1,000 permutations, including the observation in each upper tail and requiring a Benjamini–Hochberg adjusted probability below 5% across genes. The fidelity target was Cldn4 higher lineage I and lower spatial I than Fgf1 and Fgfbp1. We compared the reconstructed values against the source supplement, scripts and deposited statistics [28, 29, 30].

The study-specific N4 comparison matched cells of different families without replacement within the same section and spatial radius. Greedy matching minimized the sum of squared differences in heterotypic contact and neighbouring foreign expression, each standardized, plus squared distance in units of the search radius. Each permutation independently exchanged expression within pairs with probability 50%, leaving unmatched cells fixed. We repeated the lineage analysis for cells with at least median observed-site coverage.

### Decision rules fixed before analysing tissue

Compactness required a median within-clone neighbour fraction of at least 0.5 for labels with at least 25 members in 2 or more datasets. Medians below 0.2 in every evaluated imaging dataset refuted compactness. The primary error endpoint pooled test counts for sizes of 100 or more on released tissue, preferring T2 to T1 within each section. The design specified transplants when templates existed and regrowth otherwise. The decision used the larger rate across foreign genes and scores, switching to the highest intrinsic stratum only when foreign genes were unavailable throughout. Support required at least 15% rejection on 2 or more platforms. Refutation required at most 7.5% on every evaluated platform with at least 2 evaluated.

Mechanistic support required at least 2 positive contrasts with intervals excluding 0. Planned contrasts compared foreign genes with all intrinsic genes, released counts with each correction across all genes and scores, and Slide-seq with Slide-tags only for matched tumours. For paired masks, rejection-rate differences were averaged within section and sections weighted equally when at least 3 contributed. Otherwise masks received equal weight. Corrections sufficed only if each platform reaching 15% had a corrected endpoint at or below 7.5%.

Calibration required rejection within 3%–7% across platforms and scheduled perturbations. Approximate calibration allowed 2%–10%. Candidates needed complete coverage. The best qualifying tier was ranked by power at size 100 and a 20% increment. Ties within 2 percentage points favoured earlier methods in the order N2, N3, N4, N1, N5. We flagged power below 50% of N0 or retention below 50% across available real controls. Re-analysis required successful fidelity and at least 5 reproduced calls. Loss of at least 25% in a qualifying study supported change. Loss below 10% throughout refuted it. Missing endpoints were left unevaluated.

### Follow-up analyses

We reconstructed each section’s chosen test and reference draws and verified rejection counts against the stored placements. Within a section and size we contrasted the two placement distributions. We averaged rates over sizes within each section, then over sections within platform. We also omitted each section in turn. No arbitrary pairing of scattered and transferred groups was assumed.

We repeated the comparison for total counts per cell, marker sums divided by cell totals, and sums restricted to individually testable markers. For matched comparisons we removed sources with no surviving marker from both panels, averaged single-gene rejection within source, then weighted sources equally. After verifying that nuclear counts were a subset of released counts, we drew 20 replicate datasets by multivariate hypergeometric sampling of molecules within each cell to its observed nuclear depth. This preserves released composition in expectation. We retained cells with zero nuclear counts.

To vary geometry we chose the 2 smallest additional eligible tree clades per size from each of 3 mice, excluding the original template. We attempted 200 placements per template, size and section with the original algorithm. Within each size, we averaged over successful templates within section and then over sections. We repeated this calculation omitting each template. Unplaceable groups contributed to coverage alone.

A directional pattern prompted a further diagnostic. For each nonconstant score we centred the group sum of midranks (rank test) or measurements (mean test) and divided by its standard deviation under uniform sampling without replacement. Let M be the mean squared standardized sum and V its sample variance over placements. Their difference B equals the mean product over distinct placement pairs. For independent placements conditional on tissue and success, B estimates the squared shift in the centre and V estimates variation around it. Small negative estimates of B were retained. We averaged components over scores, sizes and sections in that order.

For each spatial reference method we counted missing settings relative to unrestricted testing. We compared pre- and post-injection calls on the same features and placements for each method and its unrestricted comparator. We repeated comparisons on the intersection of all methods. Fresh growth labels on additional PEtracer sections tested transfer under ordinary and dispersed growth. We checked two descriptive criteria, 3%–7% baseline rejection and detection at least 50% of matched N0. Matching covariates remained fixed during injection. We resampled original sections or, for additional sections, mice.

As a final exploratory control, we compared group totals against independent transfers from the same template and placement rule. We retained the first 199 successes from batches of 200 requests, allowing 50 batches per section and size. Targets and references are exchangeable under this synthetic null conditional on successful placement. Inclusive tails therefore control marginal rejection over repeated targets and banks, with possible conservatism from ties. We repeated the paired injection for marker sums, adding Poisson increments based on each cell and its eligible neighbours and updating overlapping references. This control followed the analysis of directional shifts.

Neither planned positive control was eligible. Separately, we used HER2ST pathology annotations [31] to contrast connective tissue with invasive cancer. For each region we divided pooled counts of COL1A1, COL1A2, COL3A1, DCN, LUM by all pooled counts and scaled by 10,000. We averaged within-patient differences with equal patient weights. We enumerated every sign assignment to test the absolute mean, counting ties, and bootstrapped patients. A local comparison maximized disjoint adjacent pairs including diagonals, then minimized total distance.

## Results

### Known growth can calibrate a simulated comparison

In the regional model, a score summing 5 genes enriched in stroma yielded a rejection rate of 37.2% (95% interval 36.4%–37.9%) for compact clones of 100 cells at 10% spillover. For scattered labels the rate was 4.9% (95% interval 4.7%–5.0%). The corresponding compact-clone rate with stromal islands was 11.1% (95% interval 10.6%–11.6%). The architecture changed the size of the error even with the same transfer probability. Figure 1 shows how rejection varied with panel size and transfer.

Using the first clone in each tissue for both tests, the naive rejection rate was 38.0% (95% interval 32.7%–43.3%). Ranking it among clones grown by the same rule gave 4.0% (95% interval 2.0%–6.3%). The paired reduction was 34.0 percentage points. At a true increase of 10%, detection by the growth-matched test reached 26.3% (95% interval 21.0%–31.3%) in regional tissue and 53.3% (95% interval 47.7%–59.0%) with islands. Knowledge of the growth law makes this a favourable calibration experiment.

![Figure 1](../results/E0/figures/Fig1.png)

Figure 1. Simulated labels on the same expression field. A and B show a compact group and scattered cells, then epithelial counts after molecular transfer. Grey cells are stroma. C summarizes 200 placements per tissue in 300 independent tissues per architecture. Rows vary marker number and epithelial expression. D compares naive and growth-matched tests with tissue bootstrap intervals. The matched test uses one target per tissue.

### Observed clades were usually dispersed

Of 12 candidate collections, 8 passed the admission checks. They contained 116 section records and 9,336,078 eligible observations. These totals count sections and cells or spots, including repeated sampling of biological specimens. They do not measure independent biological replication.

PEtracer contributed 131 qualifying clone records in 8 sections. Its median fraction of same-clone neighbours was 0.080 (0.054–0.126). The fixed rule refuted compactness in this single evaluable imaging collection.

Label definition mattered. Across 3 mice, the 112 tree clades had a median same-label fraction of 5.5% (4.9%–8.4%). The 19 whole-tumour records had a median of 41.2% (37.2%–52.1%). Their median sizes were 122.5 and 5,810 members, respectively. These descriptive contrasts confound lineage definition with group size. The pooled median was 7.2% using the alternative neighbour graph. Figure 2 shows the association with group size.

![Figure 2](../results/E1/figures/geometry_by_size.png)

Figure 2. Neighbour sharing among 131 PEtracer labels from 8 sections in 3 mice. Each point is a clade or a seeded tumour. Neighbours outside the eligible population remain in the denominator. Nested clades and repeated sections can share biological material.

### Where the primary comparison was possible

The individual-gene screen retained 243 of 312 test and section combinations across 52 sections. In the later check on the actual summed scores, 8 of 8 chosen tests fell in the screening band on the instrument draws (range 3.5%–7.0%). Other sets of scattered labels can give different estimates.

Across the primary size range, 30 of 33 scheduled sections admitted a placement. At size 100, 5,577 of 6,600 requested labels were placed (84.5%). At size 400, 4,424 of 6,600 requested labels were placed (67.0%). The pooled analysis gives more weight to sections where more placements succeeded and to panels with more testable endpoints. A missing placement contributed neither a rejection nor a negative result.

SpaceBar lacked the required tumour counts in the reviewed files [32]. We could not obtain matching spatial matrices for SPACE-seq [33, 34] or access the planned cellAdmix reference [35]. The planned Perturb-map comparison [36, 37] also failed the minimum size criterion.

Slide-tags contributed 229 of 1,200 scheduled placements in this size range. No transferred label of size 400 could be placed. The high rate on this platform therefore describes a restricted set of smaller groups.

The primary PEtracer measurements came from 3 sections of 1 mouse. These tissues were part of the same collection that supplied the shape templates.

The algorithm selected only one original shape at each primary size. The 100-cell clade came from section M3-2. The 400-cell group was subsampled from a 454-cell tumour in M2-1. Thus size, template identity and lineage definition changed together.

### Summed markers drove the cross-platform result

The summed marker rate exceeded 15% on every evaluable platform. The prespecified cross-platform hypothesis was supported, although MERFISH/MERSCOPE and Xenium were borderline because their intervals crossed the threshold. No individual-marker rate reached the threshold. Each count in Table 1 is a placement paired with a score or a gene. A placement may reuse cells from another.

Table 1. Rejections per comparison and rates with 95% bootstrap intervals

| Platform | Labels | Sums | Rate (interval) | Genes | Rate (interval) |
| --- | --- | --- | --- | --- | --- |
| MERFISH | 1,200 | 1,991/10,800 | 18.4% (12.1%–30.2%) | 7,022/80,400 | 8.7% (7.3%–11.6%) |
| Slide-tags | 229 | 544/1,046 | 52.0% (49.5%–54.4%) | 190/20,521 | 0.9% (0.8%–1.1%) |
| Xenium | 1,024 | 1,298/4,320 | 30.0% (5.4%–39.6%) | 4,146/27,952 | 14.8% (7.3%–16.9%) |

MERFISH denotes MERFISH/MERSCOPE. The intervals resample sections for MERFISH and Xenium and placements from the observed tissue for Slide-tags. They describe each endpoint separately, conditional on its reference bank. They exclude uncertainty from selecting the higher rate or sampling new donors.

The largest estimate, on Slide-tags, came from 229 placements. Within the contributing sections, pairs of labels shared on average 27.6% and 30.1% of their members. Of 544 score rejections, 541 had lower mean expression inside the label. All 204 rejections for total counts had the same direction. The prominent signal was depletion.

### Section choice and marker membership

With equal weight for sizes and sections, rejection on Xenium ranged from 8.5% in lung to an average of 38.7% in breast tissue. The MERFISH result ranged from 12.6% to 21.6% when omitting one section at a time. Thus the platform label conceals substantial variation in the tumours and regions that contributed (Figure 3).

![Figure 3](../results/revision/figures/sections.png)

Figure 3. Raw and fractional marker sums in 8 sections. Each line connects independent sets of scattered and transferred groups of the same size, with 200 placements requested per geometry. Numbers give successful transfers. The dashed line marks nominal 5%. The comparison uses 2,453 transferred and 2,800 scattered groups. Coincident points can overlap. Lung and breast sections used Xenium.

Table 2. Rejection after balancing sizes within sections and sections within platforms

| Platform | Geometry | Sum | Fraction | Depth | Matched | Filtered | Individual |
| --- | --- | --- | --- | --- | --- | --- | --- |
| MERFISH | Transferred | 18.4% | 17.0% | 57.9% | 18.4% | 18.4% | 8.7% |
| MERFISH | Scattered | 4.4% | 4.4% | 5.2% | 4.4% | 4.4% | 4.4% |
| Slide-tags | Transferred | 49.7% | 48.4% | 88.2% | 53.8% | 47.1% | 1.0% |
| Slide-tags | Scattered | 5.3% | 5.1% | 6.5% | 5.5% | 4.4% | 4.8% |
| Xenium | Transferred | 28.6% | 26.9% | 50.1% | 28.6% | 28.7% | 14.0% |
| Xenium | Scattered | 4.6% | 4.8% | 5.5% | 4.6% | 4.7% | 4.6% |

Fraction divides each score by total cell counts. Depth tests the total itself. The last three columns use identical source types. Matched retains each full sum, filtered sums only individually eligible genes and individual averages their separate rejections. Filtering removed 1 of 50 section-specific sources. All 241,113 released libraries had positive totals.

Dividing by total counts reduced the difference only modestly (Table 2). Sums of individually eligible markers still rejected more often than the average of those genes tested separately. Results also depended on test choice. Using the rank test throughout moved the pooled Xenium individual-marker rate to 16.27%. That crossed the platform threshold only on Xenium.

### A shift in the centre and greater variation can both raise rejection

With scattered groups, the mean squared standardized score ranged from 0.98 to 1.01, close to its expected value of unity (Table 3). With transferred groups on Slide-tags, a shift away from the random-cell centre contributed 4.70 of 5.06. The cells selected by successful placements had 75.6% of the mean total count across eligible cells. MERFISH showed a different pattern. Variance across placements contributed 2.23 of 2.37, with relatively little systematic shift.

Table 3. Components of the mean squared standardized statistic for raw scores

| Platform | Geometry | M | Shift B | Variance V | Depth ratio | Effective fraction |
| --- | --- | --- | --- | --- | --- | --- |
| MERFISH | Scattered | 0.98 | −0.002 | 0.98 | 0.999 | 54.0% |
| MERFISH | Transferred | 2.37 | 0.137 | 2.23 | 0.985 | 30.8% |
| Slide-tags | Scattered | 1.00 | 0.001 | 1.00 | 1.002 | 73.2% |
| Slide-tags | Transferred | 5.06 | 4.696 | 0.37 | 0.756 | 4.6% |
| Xenium | Scattered | 1.01 | 0.001 | 1.01 | 0.999 | 52.6% |
| Xenium | Transferred | 5.36 | 3.635 | 1.73 | 0.986 | 15.4% |

M equals B plus V before rounding. Depth ratio compares mean library size among sampled and eligible cells. For inclusion frequencies w scaled to sum to unity over N eligible cells, the effective fraction is the reciprocal of N times the sum of squared w. It measures concentration of sampling in the observed placements. It is sensitive to placement count and cannot be interpreted as biological replication.

The Slide-tags result is consistent with systematic selection of particular neighbourhoods. The MERFISH result is consistent with sampling internally correlated groups in different locations. Xenium showed both patterns. These components describe the statistic before thresholding. They do not partition rejections or identify a molecular cause.

### Other tree shapes changed both rejection and feasibility

Of 19,200 requests using 12 additional tree shapes, 12,301 succeeded. At 100 cells every alternate shape could be placed in every target section. Relative to scattered groups, rejection remained elevated on all platforms. Only Slide-tags and Xenium exceeded 15% at that size, with the original and with every alternate shape (Table 4).

Table 4. Raw summed scores by size on the sections contributing to the primary comparison

| Platform | Cells | Placed | Pairs | Original | Other clades | Scattered | Omit one |
| --- | --- | --- | --- | --- | --- | --- | --- |
| MERFISH | 100 | 3,369/3,600 | 18/18 | 11.5% | 11.2% | 4.2% | 10.8%–11.7% |
| MERFISH | 400 | 2,279/3,600 | 12/18 | 25.4% | 20.6% | 4.6% | 19.0%–21.7% |
| Slide-tags | 100 | 2,268/2,400 | 12/12 | 49.7% | 43.8% | 5.3% | 42.4%–46.3% |
| Slide-tags | 400 | 207/2,400 | 4/12 | — | 74.2% | 5.0% | 72.2%–75.2% |
| Xenium | 100 | 3,201/3,600 | 18/18 | 24.3% | 26.7% | 3.9% | 26.6%–26.9% |
| Xenium | 400 | 977/3,600 | 11/18 | 33.0% | 46.2% | 5.3% | 43.0%–52.0% |

Placed gives successes per request for additional clades. Pairs gives combinations of clade and target section with any placement. Rates weight templates and sections equally where available. Omit one gives the range after dropping each alternate template. A dash indicates no feasible transfer. Only the contributing Slide-tags sections enter this check.

At 400 cells, only 3 of 6 additional clades fit either Slide-tags section. The estimate of 74.2% rests on 207 of 2,400 requested placements. One section contributed half of that estimate from a single successful placement. Omitting its template removed the section. This estimate illustrates selection by feasibility and cannot be extrapolated to all shapes.

### A nuclear restriction and a gene-class contrast point in different directions

Median fractions of counts assigned to foreign markers were 3.2577% in PEtracer (9 sections), 0.0025% in KP-Tracer (5 sections), 0.0446% in Xenium lung tumours (8 sections), 0.3446% in Xenium breast tissue (2 sections). The slope against neighbouring counts is descriptive. It cannot distinguish molecule transfer from biological co-expression or errors in cell labels.

Restricting lung measurements to nuclear transcripts reduced the neighbour-count slope in 7 of 8 sections. The mean paired change was -0.037 (-0.080 to -0.010). Yet the foreign fraction decreased in only 2 of those sections. Its mean paired change was -0.002 percentage points (-0.025 to 0.013). The restriction also changes detection depth and the relative abundance of nuclear RNA.

Rejection was lower for individual foreign than intrinsic genes by 13.12 percentage points (foreign minus intrinsic −16.13 to −8.89, 8 sections). Released counts gave more rejections than nuclear counts by 6.62 points (+2.56 to +10.03, 4 sections). The latter contrast included all genes and scores. One breast section contributed intrinsic genes alone and was ineligible for the score comparison below. Evidence for a contribution from transcript misassignment was inconclusive.

The intended comparison of Slide-tags with Slide-seq required a verified match between tumours. The public puck identifiers did not establish that match. An unpaired difference between technologies could confound assay, tissue and tumour identity.

Restricting the comparison to Xenium sums with equal section weights gave 28.6% rejection for released counts, 24.7% for random thinning to nuclear depth and 22.4% for observed nuclear counts. The standard deviation across thinning replicates was 0.87 points and reflects random sampling of molecules alone. In lung, thinning instead gave a lower rate than nuclear counts (6.7% versus 9.1%). Reduced detection alone can produce part of the aggregate decline. The residual also reflects which molecules are nuclear.

### Other readouts of group differences

With Benjamini–Hochberg adjustment across individual genes, 8,491 of 10,001 primary placements (84.9%) had any discovery. Across platforms the median number per label ranged from 12 to 1411. This analysis includes panels that lacked identifiable foreign genes.

Of 11,358 nominally significant foreign gene comparisons, 4,957 (43.6%) had lower mean expression inside the label. Summed scores and adjusted discoveries are excluded from this direction count.

Interaction testing was possible only for a subset of placements. On Slide-tags, 1,822 of 6,623 ligand–receptor tests met the nominal threshold in 1 section. On Xenium, 26,339 of 79,006 ligand–receptor tests met the nominal threshold in 1 section. These totals include repeated neighbours and molecular pairs. The random label removes a lineage interpretation but preserves actual tissue interactions.

### Feasibility constrained every calibration decision

Even unrestricted scrambling had all targets in only 17 of 30 platform and scenario combinations. Incomplete tests of boundary swaps affected 6 platforms, unavailable changes in cell type affected 5 and disconnected tissue limited dispersed growth on 2. The full-coverage criterion was therefore unattainable on these inputs. No candidate qualified. The joint remedy hypothesis was refuted under the fixed rule (Table 5), and there was no selected method for a formal retention decision.

Table 5. Applicability, calibration and detection on matched placements

| Reference | Base labels | Complete | In band | Matched | Detected | N0 |
| --- | --- | --- | --- | --- | --- | --- |
| N0  Random | 54,911 | 17/17 | 4/17 | — | — | — |
| N1  Regrow | 53,510 | 14/17 | 1/14 | 17,777 | 4.0% | 16.5% |
| N2  Rigid | 29,467 | 1/17 | 0/1 | 9,599 | 5.2% | 22.8% |
| N3  Shift | 54,911 | 17/17 | 5/17 | 18,377 | 6.7% | 16.2% |
| N4  Pairs | 10,375 | 0/17 | — | 3,325 | 8.7% | 18.7% |

Base labels count tests possible among 54,911 original groups. Complete uses the 17 settings fully available to N0. In band counts complete settings with 3%–7% rejection across filtered genes. The final columns compare detection after a 20% spike on the same 100-cell groups and sampled intrinsic genes. A dash means no applicable comparison.

Reflected shifts evaluated every available target, yet 4 complete settings fell below even the broader 2% lower bound. All spatial methods detected the injected signal less than half as often as their unrestricted comparator on matched groups at the designated size. High unrestricted detection can include many baseline rejections.

The individual-gene calibration grid leaves open how well relocation works for the summed markers that drove the primary result. We therefore applied the same draws to the summed markers in a separate exploratory analysis. On MERFISH/MERSCOPE, rigid relocation rejected 3.8% (95% interval 3.2%–4.4%) on 1,200 of 1,200 eligible placements with usable reference draws. On Slide-tags, none of the 229 placements yielded a usable relocation comparison. On Xenium, rigid relocation rejected 4.5% (95% interval 3.6%–5.3%) on 589 of 1,024 eligible placements with usable reference draws. These conditional rates cannot certify a method for labels it could not move.

Extending each reference distribution from 199 to 399 draws changed individual-gene rejection by -0.07 to 0.15 percentage points across 14 evaluable method–platform combinations. We compared the same labels at both resolutions, conditional on successful evaluation and exact agreement of the original draws with their archived counts. For summed scores the corresponding range across 14 evaluable combinations was −0.37 to +1.91 points.

### Detection above baseline varied by geometry

Among 437 of 600 transferred PEtracer groups of 400 cells, rejection by local matching increased from 4.54% to 20.05% after the 20% spike across 21,850 intrinsic-gene tests. Scrambling rose from 29.91% to 34.34%. Matching gained 3,646 calls and lost 259. Its net increase exceeded that for scrambling by 11.07 percentage points (section interval +8.13 to +12.49). These sections came from one mouse.

On 2,400 new 100-cell groups in 6 additional sections from 3 mice, no method met both point criteria for either panel under either growth rule. For ordinary growth, matching detected 12.7% of intrinsic spikes against 32.4% for scrambling. Without spikes, matched sums rejected 11.2% of the time for ordinary growth and 7.6% for dispersed growth. These additional sections had informed earlier analyses. Changing both tissue and geometry prevents attribution of the performance difference to either alone. Figure 4 restricts all comparisons to common placements.

![Figure 4](../results/revision/remedy/paired_d2.png)

Figure 4. Rejection and net gain after a 20% spike on PEtracer (D2) groups shared by all methods. Each row group reports the matched denominator. Whiskers resample sections for the original shapes and mice for additional growth labels. The common subset can differ from pairwise comparisons in the text. Shading indicates the target band. Gain subtracts baseline rejection from post-injection rejection.

### A reference distribution with the true sampling rule

Replaying the exact placement process supplied a reference bank for all 14 section and size combinations. Of 4,800 requests, 1,825 failed and 2,786 successful draws entered the banks. Pooled rejection ranged from 3.4% to 4.1% by platform and from 1.7% to 5.2% by section. Detection after a 20% spike remained modest (Table 6).

Table 6. Testing identical summed scores with two different sampling rules

| Platform | Reference | Tests | Baseline | Injected | Gained | Lost | Net (pp) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| MERFISH | Random cells | 10,800 | 16.58% | 20.69% | 1,196 | 753 | +4.10 |
| MERFISH | Known rule | 10,800 | 4.06% | 9.02% | 701 | 165 | +4.96 |
| Slide-tags | Random cells | 1,046 | 45.79% | 39.58% | 1 | 66 | −6.21 |
| Slide-tags | Known rule | 1,046 | 3.44% | 4.78% | 19 | 5 | +1.34 |
| Xenium | Random cells | 4,320 | 29.65% | 36.57% | 396 | 97 | +6.92 |
| Xenium | Known rule | 4,320 | 3.77% | 7.15% | 191 | 45 | +3.38 |

Both references compare group totals. The original primary test could also use ranks. Gained and lost count changes in rejection after injection. Net is the percentage-point change in the rejection rate. Each stratum shares a reference bank. These are descriptive frequencies conditional on that bank.

A positive injection can move an initially depleted group towards the centre of a two-sided reference distribution. On Slide-tags, unrestricted rejection actually fell after injection. The known-rule comparison gives an idealized control for synthetic groups. It requires knowledge of the sampling process unavailable for a natural clone and cannot qualify as a correction under the protocol.

### A regional comparison under independent pathology labels

The xenograft reference supplied a pooled expression matrix for the cell lines [38]. In Perturb-map, the processed spot annotations tracked expression clusters, with no independent lesion identifiers and unambiguous controls. The sections also had too few tumour spots. Neither dataset could test retention of a known clone effect under a spatial reference distribution.

The separate pathology comparison included 617 connective tissue spots and 1,758 invasive cancer spots. The stromal panel was higher in connective tissue for 4 of 8 patients. The paired mean difference was +3.00 counts per 10,000 (−6.88 to +13.12, exact two-sided P = 0.672). With 171 adjacent pairs in 7 patients the difference was +0.48 (−9.09 to +10.68). Both intervals allow substantial differences in either direction (Figure 5).

![Figure 5](../results/revision/control/compartment_control.png)

Figure 5. Regional expression in 8 patients with histological annotations. Lines connect paired regions. The right panel shows within-patient differences, including the adjacent-pair sensitivity. Bars resample patients. The comparison assesses regional enrichment only.

### Published coefficients agree despite a failed ordering criterion

The protocol expected Cldn4 to have higher lineage autocorrelation and lower spatial autocorrelation than both Fgf1 and Fgfbp1. The published supplementary table itself shows the opposite spatial order. The protocol translated a qualitative description of spatial restriction into a strict between-gene comparison. That translation explains the failed fidelity criterion.

Across 175 genes in the expanded tumour, 175 lineage and 175 spatial coefficients matched the published table at its displayed precision using the population in the released code. The maximum absolute difference from the unrounded lineage file was 2e-14. The protocol spatial graph restricted to 46,862 malignant cells within sections matched 40 spatial coefficients. The code-based graph included 104,218 cells with at least one neighbour under a common tumour identifier and 78 edges between sections. These choices changed together (Figure 6).

![Figure 6](../results/revision/fidelity/agreement.png)

Figure 6. Numerical audit of PEtracer in one tumour. The left panel shows the published coefficients for the target genes. The right panel compares spatial estimates for 175 genes with the published table. The dashed line marks half a rounding step. Genes share cells and are not independent biological samples.

Our permutation reconstruction involved 5,433 lineage-labelled cells in 3 sections and 2,638 local pairs. The unrestricted procedure called 94 genes. These calls were not supported by this analysis under a geometry-preserving null based on local swaps. Restricting to higher site coverage gave 71 unrestricted calls and 0 retained calls.

The released plotting code used a normal approximation. The permutation calls here are a separate reconstruction. Because fidelity failed the fixed rule and no spatial method qualified, the hypothesis about changes to published discoveries was not evaluable. Local swaps can remove genuine variation when ancestry and location coincide.

## Discussion

Two features of spatial sampling matter for interpretation. First, cells that can accommodate a transferred shape can have consistently different expression from the rest of the section. Second, plausible placements can vary more than random groups because their members experience similar conditions. A standard error adjustment aimed only at the second problem leaves the first in place. The depletion in Slide-tags illustrates why the direction of a difference is as informative as its frequency.

Marker aggregation amplified the difference between placement rules even after the same genes entered each comparison. Pooling can reduce independent counting noise while retaining shared gradients. Individual sparse genes can also have conservative discrete tests. The data do not distinguish these explanations. Dividing by total counts changes the question to relative expression, which still depends on composition.

Nuclear restriction reduced rejection in aggregate, and depth alone produced a decline. Slide-tags profiles nuclei after spatial tagging [11]. Its strong positional effect is hard to attribute solely to transcript assignment across imaged cell boundaries. Different tissues, assays and marker panels preclude a direct causal comparison. A foreign marker can reflect genuine co-expression or an annotation error.

Errors in a comparison of one group with a background cannot be transferred directly to barcode-based clone scores [1] or phylogenetic autocorrelation [2]. Molecule reassignment [3], modelling spatial dependence [4] and joint estimation of lineage and position [6] address related questions. A practical complement is to apply the intended analysis to synthetic groups with the same placement constraints on the same section. Record the regions they sample and test the actual endpoint, including any aggregation or filtering.

### Limitations

Only one imaging study supplied lineage templates. Clades can be nested and sections can share animals. The primary shapes differ in biological definition. A successful placement selects a feasible region and can omit large parts of tissue. An interval based on placements or a few related sections cannot establish reproducibility across patients. Estimates from different assays also confound specimen identity and annotation.

Discrete p-values complicate interpretation of adjusted discoveries. With the chosen Monte Carlo resolution, the two-sided mean test cannot attain a p-value below 0.01. The range test cannot cross its original strict Bonferroni threshold with 121 or more genes. Marginal calibration and adjusted discovery counts answer different questions.

Simulation parameters were chosen and the matched simulation test knew the growth rule. In measured tissue, spikes were added after molecule assignment and therefore escaped misassignment. Detection can therefore be optimistic. A highly selective matching procedure may also condition away biology. Neither the regional comparison nor the injected counts validate retention of a known clone effect in tissue. No general correction can be recommended from these data.

The original design was fixed by one party. The follow-up analyses used knowledge of the primary results. Marker panels derived from tissue interiors can retain tissue gradients. Transferred cell types and lineage labels can carry spatially correlated error, including barcode spillover or local pooling. SpaceBar counted perinuclear transcripts. File formats, access restrictions, software and the timing budget limited comparisons. Some literature assessments relied on abstracts, including SOUR. Dataset investigators were not consulted.

## Conclusions

A group can look transcriptionally distinctive because of where it fits. Summed markers were particularly sensitive to this problem. Report feasibility alongside rejection and detection, and check both the centre and spread of the reference distribution. A clone confined to one region cannot separate ancestry from location. Independent occurrences of the same lineage across regions are especially valuable.

## Abbreviations

AI, artificial intelligence. MERFISH, multiplexed error-robust fluorescence in situ hybridization. RNA, ribonucleic acid. LIANA, ligand–receptor analysis framework. T denotes a test and N a reference method.

## Declarations

### Ethics approval and consent to participate

The analysis used public processed human and animal data. There was no new recruitment, sample collection, animal experiment or participant contact. Source studies describe their own approvals. No separate determination of review requirements for this secondary analysis is claimed.

### Consent for publication

No identifiable participant information is presented.

### Availability of data and materials

The references identify source studies and dataset releases, including repositories screened for eligibility. The lung analysis used annotations from the Dong collection to transfer cell types. The processed arrays from Wang and colleagues were converted to section matrices. PEtracer coordinates and lineage labels supplied the templates. The KP-Tracer data came from the versioned Zenodo record [10]. For records carrying a Creative Commons Attribution licence, terms are available at https://creativecommons.org/licenses/by/4.0/.

The local reproducibility package includes the Python source, configuration, pinned environment, gate records, figure data, follow-up analyses and claim provenance. The source directory contains the computational procedures. Results are grouped by experiment, with follow-up tables in results/revision. Downloaded datasets are excluded from redistribution pending rights checks. No public archive of the new code and outputs has been deposited.

Analysis packages included numpy 2.5.3, scipy 1.18.1, pandas 3.1.2, anndata 0.14.0, matplotlib 3.11.2. The full environment is recorded in requirements.txt.

A clean Windows checkout reproduced the original benchmark from 371 checksum-verified files, archived admission records and the fixed schedule (L2). The run used the existing pinned environment and a local interpreter for the Makefile recipes. All 22 prespecified comparison tables and 5 decision records agreed, including every group membership. Ancillary numerical differences were at floating-point precision. We ran and tested the subsequent analyses separately.

### Competing interests

Individual declarations are unavailable in this anonymous version.

### Funding

Funding information was unavailable for this version.

### Authors’ contributions

No individual contributions or final approvals are attributed in this anonymous version.

### Acknowledgements

We acknowledge the investigators and data contributors who made their processed measurements and annotations accessible.

### Use of artificial intelligence

An autonomous AI system interpreted the supplied research protocol, planned follow-up analyses, wrote and ran code, evaluated results, generated figures from computed data, and drafted, critically reviewed and revised the manuscript. Automated checks included numerical comparisons and reproducibility tests. No human scientific review, independent peer review or approval of this version has taken place.

## References

[1] Kinsler G, Fagan C, Li H, Kaster J, Dunne M, Vander Velde RJ, et al. SpaceBar enables single-cell-resolution clone tracing with imaging-based spatial transcriptomics. Nat Methods. 2026;23:328–333. https://doi.org/10.1038/s41592-025-02968-w

[2] Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. High-resolution spatial mapping of cell state and lineage dynamics in vivo with PEtracer. Science. 2025;390:eadx3800. https://doi.org/10.1126/science.adx3800

[3] Mitchel J, Gao T, Petukhov V, Cole E, Kharchenko PV. Impact and correction of segmentation errors in spatial transcriptomics. Nat Genet. 2026;58:434–444. https://doi.org/10.1038/s41588-025-02497-4

[4] Vasconcelos AG, McGuire D, Simon N, Danaher P, Shojaie A. Differential expression analysis for spatially correlated data using smiDE. Genome Biol. 2026;27:21. https://doi.org/10.1186/s13059-025-03867-1

[5] Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. Nat Commun. 2021;12:738. https://doi.org/10.1038/s41467-021-21038-1

[6] Weine E, Burt D, Abraham KJ, Colgan W, Weissman J, Irizarry RA, et al. SOUR disentangles heritable and microenvironmental contributions to intratumoral heterogeneity in spatial lineage tracing data. bioRxiv [preprint]. 2026. https://doi.org/10.64898/2026.11.19.767955

[7] Colgan W, Koblan L, Yost K, Zheng P. PEtracer Data. Version 1. Figshare. 2025. https://doi.org/10.6084/m9.figshare.28473866.v1

[8] Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. High-resolution spatial mapping of cell state and lineage dynamics in vivo with PEtracer. NCBI Gene Expression Omnibus. 2025. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE290975 Accessed 17 Dec 2026.

[9] Jones MG, Sun D, Min KHJ, Colgan WN, Wang H, Török T, et al. Spatiotemporal lineage tracing reveals the dynamic spatial architecture of tumor growth and metastasis. Nat Genet. 2026;58:2398–2410. https://doi.org/10.1038/s41588-026-02739-z

[10] Jones M, Sun D, Min J, Colgan W, Wang H, Torok T, et al. Processed data for study “Spatiotemporal lineage tracing reveals the dynamic spatial architecture of tumour growth and metastasis”. Zenodo. 2026. https://doi.org/10.5281/zenodo.19771805

[11] Russell AJC, Weir JA, Nadaf NM, Shabet M, Kumar V, Kambhampati S, et al. Slide-tags enables single-nucleus barcoding for multimodal spatial genomics. Nature. 2024;625:101–109. https://doi.org/10.1038/s41586-023-06837-4

[12] Bracht SA, Rong J, Gier RA, DeMarshall M, Golden H, Dhakal D, et al. Mitochondrial clone tracing within spatially intact human tissues. bioRxiv [preprint]. 2025. https://doi.org/10.1101/2025.07.11.664452

[13] Bracht S, Rong J, Gier R, DeMarshall M, Golden H, Dhakal D, et al. Mitochondrial clone tracing within spatially intact human tissues [spatial transcriptomics]. NCBI Gene Expression Omnibus. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309560 Accessed 15 Dec 2026.

[14] Gao J, Zhang Z, Chen D, Diao S, Liu S, Wang SW, et al. Spatio-DARLIN enables robust and efficient in situ lineage tracing in mice at single-cell resolution. Nat Methods. 2026;23:1588–1597. https://doi.org/10.1038/s41592-026-03151-5

[15] Gao J, Zhang Z, Chen D, Diao S, Liu S, Wang SW, et al. Spatio-DARLIN spatial transcriptomic and spatial lineage datasets in mice. NCBI Gene Expression Omnibus. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296896 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296897 Accessed 15 Dec 2026.

[16] Bilous M, Buszta D, Bac J, Kang S, Dong Y, Tissot S, et al. Resolving sensitivity, specificity and signal contamination in Xenium spatial transcriptomics. Nat Methods. 2026;23:1152–1162. https://doi.org/10.1038/s41592-026-03089-8

[17] Homicsko K, Gottardo R. Single-cell spatial transcriptomics of archival human lung and breast tumor FFPE samples. NCBI Gene Expression Omnibus. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311609 Accessed 17 Dec 2026.

[18] Dong Y, Saglietti C, Bayard Q, Perez AE, Carpentier S, Buszta D, et al. Lung cancer 4 patients archival FFPE samples profiling with Chromium FLEX. CZ CELLxGENE Discover. 2024. Dataset version 4ca422ae-e4ad-4884-9073-7c3799cd9143. Associated preprint https://doi.org/10.1101/2024.11.01.621259 https://cellxgene.cziscience.com/collections/bd552f76-1f1b-43a3-b9ee-0aace57e90d6 Accessed 17 Dec 2026.

[19] Janesick A, Shelansky R, Gottscho AD, Wagner F, Williams SR, Rouault M, et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. Nat Commun. 2023;14:8353. https://doi.org/10.1038/s41467-023-43458-x

[20] Janesick A, Shelansky R, Gottscho AD, Wagner F, Williams SR, Rouault M, et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis [Xenium]. NCBI Gene Expression Omnibus. 2023. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243168 Accessed 17 Dec 2026.

[21] Janesick A, Shelansky R, Gottscho AD, Wagner F, Williams SR, Rouault M, et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis [scRNA-seq and Visium]. NCBI Gene Expression Omnibus. 2023. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243275 Accessed 17 Dec 2026.

[22] Wang H, Huang R, Nelson J, Gao C, Tran M, Yeaton A, et al. Systematic benchmarking of imaging spatial transcriptomics platforms in FFPE tissues. Nat Commun. 2025;16:10215. https://doi.org/10.1038/s41467-025-64990-y

[23] Wang H. Systematic benchmarking of imaging spatial transcriptomics platforms in FFPE tissues – processed data. Zenodo. 2025. https://doi.org/10.5281/zenodo.16848917

[24] Wang H, Huang R, Nelson J, Gao C, Tran M, Yeaton A, et al. Systematic benchmarking of imaging spatial transcriptomics platforms in FFPE tissues. scRNA-seq, CosMx, MERSCOPE and Xenium series. NCBI Gene Expression Omnibus. 2025. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308145 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308146 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308147 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308148 Accessed 17 Dec 2026.

[25] Plummer JT, Dezem FS, Cook DP, Park J, Zhang L, Liu Y, et al. Standardized metrics for assessment and reproducibility of imaging-based spatial transcriptomics datasets. Nat Biotechnol. 2026;44:1213–1225. https://doi.org/10.1038/s41587-025-02811-9

[26] Plummer J, Segato Dezem F, Cook DP, Park J, Zhang L, Liu Y, et al. Standardized metrics for assessment and reproducibility of imaging-based spatial transcriptomics datasets. NCBI Gene Expression Omnibus. 2025. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277080 Accessed 17 Dec 2026.

[27] Dimitrov D, Türei D, Garrido-Rodriguez M, Burmedi PL, Nagai JS, Boys C, et al. Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. Nat Commun. 2022;13:3224. https://doi.org/10.1038/s41467-022-30755-0

[28] Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. PEtracer supplementary tables. Table S26, gene expression autocorrelation. Science. 2025. PubMed Central, PMC12766569, version 1. https://pmc-oa-opendata.s3.amazonaws.com/PMC12766569.1/NIHMS2114502-supplement-Supplementary_tables.xlsx Accessed 16 Dec 2026.

[29] Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. PEtracer-2025. Tumour lineage analysis and figure code. GitHub. 2025. https://github.com/jweissmanlab/PEtracer-2025/tree/3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing Accessed 16 Dec 2026.

[30] Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. PEtracer-2025. Tumour gene heritability estimates, heritability.csv. GitHub. 2025. https://github.com/jweissmanlab/PEtracer-2025/blob/3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing/results/heritability.csv Accessed 16 Dec 2026.

[31] Andersson A, et al. HER2st. Spatial transcript counts and pathologist-labelled regions in HER2-positive breast cancer. GitHub. 2022. Associated study https://doi.org/10.1038/s41467-021-26271-2 https://github.com/almaan/HER2st/tree/85df7411b987a7dec3feff9718b869a7a82091ec Accessed 17 Dec 2026.

[32] Kinsler G. SpatialBarcodes. GitHub. 2025. https://github.com/grantkinsler/SpatialBarcodes/tree/bde5a854a5115114999c464e9cbd61e4f32df6cc Accessed 17 Dec 2026.

[33] Jia Y, Sun D, Weir JA, Liu X, Russell AJC, Kim Y, et al. SPACE-seq integrates spatial transcriptomics and lineage tracing in native tissues. Cell Stem Cell. 2026;33:1398–1413.e10. https://doi.org/10.1016/j.stem.2026.05.017

[34] Jia Y. High-resolution lineage tracing in native tissue contexts. Parent series and subseries I and SPACE-seq. NCBI Gene Expression Omnibus. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327939 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE326431 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327687 Accessed 17 Dec 2026.

[35] Mitchel J, Gao T, Petukhov V, Cole E, Kharchenko PV. cellAdmix processed dataset index. Kharchenko laboratory. http://pklab.org/peterk/cellAdmix/ Access attempted 15 Dec 2026.

[36] Dhainaut M, Rose SA, Akturk G, Wroblewska A, Nielsen SR, Park ES, et al. Spatial CRISPR genomics identifies regulators of the tumor microenvironment. Cell. 2022;185:1223–1239.e20. https://doi.org/10.1016/j.cell.2022.02.015

[37] Rose SA, Dhainaut M, Brown BD. Perturb-map coupled with spatial transcriptomics identifies mutation associated gene signatures in a mouse model of lung adenocarcinoma. NCBI Gene Expression Omnibus. 2022. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193460 Accessed 16 Dec 2026.

[38] Bracht S, Rong J, Gier R, DeMarshall M, Golden H, Dhakal D, et al. Mitochondrial clone tracing within spatially intact human tissues [scRNA-seq]. NCBI Gene Expression Omnibus. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309537 Accessed 16 Dec 2026.
