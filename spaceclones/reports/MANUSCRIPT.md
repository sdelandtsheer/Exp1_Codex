# Clone-level inference in spatial transcriptomics is miscalibrated, and current nulls do not repair it

*Independent methods benchmark · Research draft · Human review pending*

**Scope of inference.** No method met the joint coverage and calibration rule in this benchmark. Every candidate lacked results in some required settings. The evidence cannot rule out a useful correction in a particular tissue.

## Abstract

Related cells often occupy a common region. A test of clonal expression can therefore detect a shared neighbourhood even when ancestry has no effect. We placed 54,911 synthetic labels within eligible cell populations on 33 tissue sections across 6 platforms. On the 3 platforms with eligible marker sets and transferred clone shapes, we tested sums of markers expected in neighbouring cell types. At nominal 5%, mean or rank tests rejected 18.4% (95% interval 12.1%–30.2%) on MERFISH/MERSCOPE, 52.0% (95% interval 49.5%–54.4%) on Slide-tags, 30.0% (95% interval 5.4%–39.6%) on Xenium. Intervals resample sections or, for Slide-tags, labels within sections. The cross-platform inflation hypothesis was supported. Nuclear counts reduced rejection, but individual foreign markers rejected less often than intrinsic genes. Evidence for misassignment as the cause was inconclusive. No alternative met both coverage and calibration requirements. Exploratory rigid relocation yielded 3.8%–4.5% rejection where feasible, but was unavailable on Slide-tags. Test realistic null labels on the same tissue and seek replication across independent regions before attributing expression differences to ancestry.

## Introduction

A clone at the edge of a tumour may express a different set of genes from cells in its centre. Common ancestry is one possible explanation. The cells may also encounter different stromal cells, oxygen supplies and local signals. Even with identical intracellular expression, transcripts assigned across a cell boundary could produce an apparent difference. The question is whether expression is associated with lineage conditional on location. An unconstrained comparison with distant cells also measures differences between locations.

SpaceBar uses imaged barcode combinations to contrast expression across clones, while PEtracer uses reconstructed ancestry to distinguish lineage from proximity (Kinsler et al., Koblan et al.). Segmentation errors alter differential expression and interaction calls (Mitchel et al.). Spatial differential expression models address correlation and neighbourhood composition (Vasconcelos et al.), extending a broader concern about pseudoreplication in single-cell studies (Zimmerman et al.).

In a related preprint, Weine et al. describe SOUR, which estimates contributions of ancestry and position jointly. We ask a complementary question. If a synthetic lineage label is placed without using expression, how often does a conventional test declare a difference? A null clone has no causal effect by construction. Its location can still predict expression, so the benchmark evaluates error relative to a lineage interpretation, even when the marginal difference is real.

## Results

### Shared location changes the null distribution

In the regional model, a score summing 5 genes enriched in stroma yielded a false-positive rate of 37.2% (95% interval 36.4%–37.9%) for compact clones of 100 cells at 10% spillover. For scattered labels the rate was 4.9% (95% interval 4.7%–5.0%). The corresponding compact-clone rate with stromal islands was 11.1% (95% interval 10.6%–11.6%). The architecture changed the size of the error even with the same transfer probability.

Using the first clone in each tissue for both tests, the naive rejection rate was 38.0% (95% interval 32.7%–43.3%). Ranking it among clones grown by the same rule gave 4.0% (95% interval 2.0%–6.3%). The paired reduction was 34.0 percentage points. At a true increase of 10%, detection by the growth-matched test reached 26.3% (95% interval 21.0%–31.3%) in regional tissue and 53.3% (95% interval 47.7%–59.0%) with islands. Knowledge of the growth law makes this a favourable calibration experiment.

![Figure 1](../results/E0/figures/Fig1.png)

**Figure 1.** Null labels on a periodic lattice. Grey cells are stroma. The maps show a compact and a scattered label in the same tissue and epithelial marker counts after transfer. Heatmaps use 200 placements in each of 300 independent tissues per architecture. Markers with no transfer have constant zero counts. Lines show the enriched score by clone size. Bars resample tissues, with a single target per tissue for the growth-matched test.

### Which tissues inform the comparison?

Of 12 candidate collections, 8 passed the admission checks. They contained 116 section records and 9,336,078 eligible observations. These totals count sections and cells or spots, including repeated sampling of biological specimens. They do not measure independent biological replication.

PEtracer contributed 131 qualifying clone records in 8 sections. Its median fraction of same-clone neighbours was 0.080 (0.054–0.126). The compactness hypothesis was refuted.

Label definition mattered. Across 3 mice, the 112 tree clades had a median same-label fraction of 5.5% (4.9%–8.4%). The 19 whole-tumour records had a median of 41.2% (37.2%–52.1%). Their median sizes were 122.5 and 5,810 members, respectively. These descriptive contrasts confound lineage definition with group size. The pooled median was 7.2% using the alternative neighbour graph.

![Neighbour sharing as a function of size](../results/E1/figures/geometry_by_size.png)

**Extended geometry.** Points are observed labels. Distinct clades can be nested and repeated sections can sample the same tumour. The denominator includes neighbours outside the eligible population.

Median fractions of counts assigned to foreign markers were 3.2577% in PEtracer (9 sections), 0.0025% in KP-Tracer (5 sections), 0.0446% in Xenium lung tumours (8 sections), 0.3446% in Xenium breast tissue (2 sections). The slope against neighbouring counts is descriptive. It cannot distinguish molecule transfer from biological co-expression or errors in cell labels.

Restricting lung measurements to nuclear transcripts reduced the neighbour-count slope in 7 of 8 sections. The mean paired change was -0.037 (-0.080 to -0.010). Yet the foreign fraction decreased in only 2 of those sections. Its mean paired change was -0.002 percentage points (-0.025 to 0.013). The restriction also changes detection depth and the relative abundance of nuclear RNA.

![Figure 2](../results/E2/figures/Fig2.png)

**Figure 2.** Clonal neighbourhoods and foreign signals. Clustering uses 131 clone records meeting the size criterion. The expression analysis uses 34 section-by-segmentation records. Marker fractions are stratified by contact with other cell types. Intervals for pooled curves resample sections.

### Null labels on observed tissue

We interpret the growth-model placements as hypothetical compact clones. The primary generator instead transported measured shapes onto eligible tissue. Its results are conditional on finding an acceptable location.

Of 312 section–test combinations, 243 met the scattered-label calibration criterion. We excluded the others. This screen conditions the benchmark on acceptable performance under dispersed labels. It cannot certify performance for a compact clone.

Across the primary size range, 30 of 33 scheduled sections admitted a placement. At size 100, 5,577 of 6,600 requested labels were placed (84.5%). At size 400, 4,424 of 6,600 requested labels were placed (67.0%). The pooled analysis gives more weight to sections where more placements succeeded and to panels with more testable endpoints. A missing placement contributed neither a rejection nor a negative result.

We asked how often a clone comparison rejected the null at locations chosen without using expression. Foreign markers are genes expected to be expressed predominantly by other cell types. We tested them individually and as sums grouped by their likely source cell type. The decision rule uses the larger of the two rejection rates on each platform.

On MERFISH/MERSCOPE, tests of summed markers rejected the null in 1,991 of 10,800 comparisons across 3 sections, a rate of 18.4% (95% interval 12.1%–30.2%). For individual markers the rate was 8.7% (95% interval 7.3%–11.6%). The interval resamples sections. This estimate was borderline under the prespecified rule.

On Slide-tags, tests of summed markers rejected the null in 544 of 1,046 comparisons across 2 sections, a rate of 52.0% (95% interval 49.5%–54.4%). For individual markers the rate was 0.9% (95% interval 0.8%–1.1%). The interval resamples labels within the available tissue and cannot describe differences across donors.

On Xenium, tests of summed markers rejected the null in 1,298 of 4,320 comparisons across 3 sections, a rate of 30.0% (95% interval 5.4%–39.6%). For individual markers the rate was 14.8% (95% interval 7.3%–16.9%). The interval resamples sections. This estimate was borderline under the prespecified rule.

The prespecified cross-platform test of miscalibration was supported. These are rejection frequencies among gene–label pairs, which can reuse cells and genes. The number of independent tissue samples is much smaller.

The cross-platform result depends on aggregation. Individual-marker rejection remained below the prespecified inflation threshold on every evaluable platform. The sets are also different because markers too sparse for an individual test can contribute to a sum.

Slide-tags contributed 229 of 1,200 scheduled placements in this size range. No transferred label of size 400 could be placed. The high rate on this platform therefore describes a restricted set of smaller groups.

The primary PEtracer measurements came from 3 sections of 1 mouse. These tissues were part of the same collection that supplied the shape templates.

![Rejection of summed and individual marker tests](../results/E3/figures/primary_endpoints.png)

**Extended endpoints.** A test pairs a null placement with a gene or summed marker set. The solid symbols identify the larger rate used for each platform. Circles show section intervals and diamonds show conditional intervals across placements. Intervals describe each endpoint separately and do not account for choosing the larger rate.

As a descriptive check, we held the selected endpoint fixed and compared the two geometries only at shared section–size combinations. We averaged across sizes within each section and then across sections. On MERFISH/MERSCOPE, rejection was 18.4% for the primary geometry and 4.4% for scattered labels (3 sections). On Slide-tags, rejection was 49.7% for the primary geometry and 5.3% for scattered labels (2 sections). On Xenium, rejection was 28.6% for the primary geometry and 4.6% for scattered labels (3 sections). These estimates use different weights from the pooled decision rule.

With Benjamini–Hochberg adjustment across individual genes, 8,491 of 10,001 primary placements (84.9%) had any discovery. Across platforms the median number per label ranged from 12 to 1411. This analysis includes panels that lacked identifiable foreign genes.

Of 11,358 nominally significant foreign gene comparisons, 4,957 (43.6%) had lower mean expression inside the label. Summed scores and adjusted discoveries are excluded from this direction count.

Interaction testing was possible only for a subset of placements. On Slide-tags, 1,822 of 6,623 ligand–receptor tests met the nominal threshold in 1 section. On Xenium, 26,339 of 79,006 ligand–receptor tests met the nominal threshold in 1 section. These totals include repeated neighbours and molecular pairs. The random label removes a lineage interpretation but preserves actual tissue interactions.

![Figure 3](../results/E3/figures/Fig3.png)

**Figure 3.** Null tests for 10,001 primary mask placements on 30 sections. Heatmaps give rejection percentages for each admitted test. Dashes indicate missing values. Discovery counts use an inverse hyperbolic sine scale and adjust across individual genes. Quantile curves average section and size summaries. The size and contact panels pool gene classes using the primary test within each section. Contact is the fraction of immediate neighbours with the same label, averaged over members.

### What can be attributed to misassignment?

The contrast foreign minus intrinsic was -13.12 percentage points (95% interval -16.13 to -8.89) across 8 sections.

The contrast released minus nuclear was 6.62 percentage points (95% interval 2.56 to 10.03) across 4 sections.

The mechanism hypothesis was inconclusive. The foreign-gene contrast can also reflect baseline abundance and spatial structure.

The intended comparison of Slide-tags with Slide-seq required a verified match between tumours. The public puck identifiers did not establish that match. An unpaired difference between technologies could confound assay, tissue and tumour identity.

On Xenium, the larger rejection rate with nucleus-only counts was 22.8% (95% interval 5.1%–30.2%) for score tests. The available correction did not satisfy the cross-platform criterion.

Slide-tags profiles dissociated nuclei after spatial tagging (Russell et al.). Elevated summed-score rejection there weakens a simple explanation based solely on misassignment at imaged cell boundaries. Differences in tissue and marker panels still limit comparison with imaging assays.

In supplementary analyses we restricted the comparison to prespecified gene classes. For foreign minus outer thirds, the paired difference was -15.89 percentage points (-19.35 to -11.10) across 8 sections. For released minus nuclear, foreign, the paired difference was 5.30 percentage points (0.27 to 8.81) across 3 sections. For released minus nuclear, score, the paired difference was 6.51 percentage points (0.27 to 9.81) across 3 sections. These exploratory contrasts do not enter the decision rule.

![Figure 4](../results/E3/figures/Fig4.png)

**Figure 4.** Matched contrasts for measurement in 4 sections, gene class in 8 sections. Each line joins section means for the same placements. The gene comparison pools all intrinsic strata. The measurement comparison pools individual genes and their derived scores. The dashed line marks nominal rejection.

### Calibration, applicability and detection

For each synthetic label we compared expression with random sets of cells, simulated growth, rigidly moved copies of the label, reflected translations and local matched controls. This comparison used individual genes across the filtered panel. Each method had to work across tissues and under changes to the generation or measurement of labels.

Unrestricted scrambling (N0) covered 54,911 of 54,911 base placements. Rejection across the 6 evaluable platforms ranged from 4.6% to 15.1%. At size 100, detection of a 20% spike was 16.2%.

Regrowth (N1) covered 53,510 of 54,911 base placements. Rejection across the 6 evaluable platforms ranged from 1.3% to 4.8%. At size 100, detection of a 20% spike was 4.0%.

Rigid relocation (N2) covered 29,467 of 54,911 base placements. Rejection across the 6 evaluable platforms ranged from 1.9% to 3.9%. At size 100, detection of a 20% spike was 5.2%.

Reflected shifts (N3) covered 54,911 of 54,911 base placements. Rejection across the 6 evaluable platforms ranged from 2.2% to 4.9%. At size 100, detection of a 20% spike was 6.7%.

Matched controls (N4) covered 10,375 of 54,911 base placements. Rejection across the 3 evaluable platforms ranged from 1.2% to 1.9%. At size 100, detection of a 20% spike was 8.7%.

Even among fully observed combinations of platform and scenario, N1, N2, N3 each fell below the 2% lower bound for approximate calibration. The problem was often too few rejections. A low detection rate can reflect conservatism, whereas apparent sensitivity to a spike can include false positives already present without the spike.

No candidate had complete evidence for the entire grid. The protocol therefore classifies the remedy hypothesis as refuted. This verdict concerns coverage and calibration together. It cannot establish miscalibration in settings where the test was infeasible.

Neither real positive control met the eligibility criteria. The xenograft reference did not establish separate expression profiles for both lines, and the perturbation sections had too few eligible spots. Power estimates therefore refer to injected counts only.

Extending each reference distribution from 199 to 399 draws changed the rejection rate by -0.07 to 0.15 percentage points across 14 evaluable method–platform combinations. We compared the same labels at both resolutions, conditional on successful evaluation and exact agreement of the original draws with their archived counts.

![Figure 5](../results/E4/figures/Fig5.png)

**Figure 5.** Calibration on 33 sections, conditional on successful placements. In panel B the columns show the base grid, dispersed growth, transferred shapes, boundary swaps and changed cell-type eligibility. Numbers indicate scheduled labels. Missing symbols denote unavailable estimates. Shading indicates the calibration band and bars show bootstrap intervals. Power includes overlap between reference and target labels.

The individual-gene calibration grid leaves open how well relocation works for the summed markers that drove the primary result. We therefore applied the same draws to the summed markers in a separate exploratory analysis. On MERFISH/MERSCOPE, rigid relocation rejected 3.8% (95% interval 3.2%–4.4%) on 1,200 of 1,200 eligible placements with usable reference draws. On Slide-tags, none of the 229 placements yielded a usable relocation comparison. On Xenium, rigid relocation rejected 4.5% (95% interval 3.6%–5.3%) on 589 of 1,024 eligible placements with usable reference draws. These conditional rates cannot certify a method for labels it could not move.

![Conditional rejection rates for summed markers](../results/E4/figures/score_rates.png)

**Extended scores.** Each denominator counts original transferred labels in sections contributing to the primary endpoint. Each numerator counts labels evaluable at both resolutions. Rejection rates use the original draw count. Circles resample sections and diamonds resample labels. The unrestricted comparator ranks raw sums against scrambled labels. The main benchmark also allowed a rank-sum test, so its estimates can differ.

### Supplementary re-analysis

PEtracer contributed 5,433 lineage-labelled cells in 3 sections from the expanded tumour. The local comparison formed 2,638 disjoint pairs. Of 175 genes, the unrestricted analysis called 94. Among those, 0 retained support after local swaps. The remaining calls were not supported by this analysis under a geometry-preserving null. This exploratory result does not adjudicate experimental evidence or establish that a published result is incorrect.

Lineage and spatial Moran coefficients, respectively, were 0.392 and 0.169 for Cldn4, 0.198 and 0.091 for Fgf1, 0.126 and 0.066 for Fgfbp1.

The expected lineage ordering was reproduced, but the spatial ordering was not. The prespecified comparison used only malignant cells in the spatial graph. The source code filters by tumour identifier, which can retain cells outside that population. An exploratory reconstruction using the broader population included 104,218 spatially connected cells. Spatial coefficients were 0.131 for Cldn4, 0.064 for Fgf1, 0.034 for Fgfbp1. The expected spatial ordering was still absent. The source reconstruction does not replace the prespecified analysis or establish exact agreement with the published software.

Restricting to the upper half of observed site coverage yielded 71 unrestricted calls, of which 0 retained support with paired swaps. A local permutation can remove variation of interest when ancestry and location are tightly associated.

![Figure 6](../results/E5/figures/Fig6.png)

**Figure 6.** Lineage autocorrelation in the expanded PEtracer tumour. Each row represents a gene passing the original permutation analysis (94 genes). Points compare adjusted p-values for the same statistic. The dashed line marks the decision level. The permutation analysis is distinct from the analytic approximation in the source code.

D2 failed the fidelity check. No candidate qualified in the calibration experiment. The hypothesis concerning changes to published calls was not evaluable.

## Discussion

Transferring observed shapes produced evidence of a lineage association even though the labels were assigned without using expression. The contrast with scattered labels on the same sections points to the distribution of locations as a consequential part of the test. The opposite signs of the gene-class and measurement comparisons limit stronger claims about the source of the signal.

Raw sums depend on total detected RNA, the number of markers in each set and the covariance between them. Neighbouring cells can share capture efficiency and cellular composition. Restricting measurements to nuclei changes depth and RNA composition as well as boundary exposure. A smaller rejection rate after this restriction does not isolate a causal effect of transcript assignment.

Calibration has an applicability condition. A reference distribution constructed only for shapes that are easy to move can look well calibrated on that subset. The failures are scientifically relevant because an irregular or tightly bounded tumour may be precisely where a restricted comparison is needed. A defensible analysis should state which placements were feasible and how the result changes when the set of eligible cells changes.

The compact patches used in the simulation poorly represented the typical observed clade. This limits the external validity of the largest simulated rejection rates. A low same-label fraction can coexist with clustering on a larger scale. A lineage spread across a tumour region can encounter a distinct microenvironment even when most immediate neighbours belong to other lineages.

Discrete p-values complicate interpretation of adjusted discoveries. With the chosen Monte Carlo resolution, the two-sided mean test cannot attain a p-value below 0.01. The range test cannot cross its original strict Bonferroni threshold with 121 or more genes. Marginal calibration and adjusted discovery counts answer different questions.

The scattered-label control asks whether randomly selected cells are unusual. A compact lineage samples a different distribution of neighbourhoods. When counts vary over space, a test based on arbitrary cells can have a narrower reference distribution than a test based on equally clustered cells. Summing markers can amplify this difference by reducing the contribution of independent counting noise.

The distinction matters for interpretation of SpaceBar and PEtracer. A scrambled-label score and a phylogenetic autocorrelation describe different statistics. A rejection frequency for a single synthetic group cannot be directly substituted for either published error rate. The local comparison in SpaceBar illustrates how to check for a shared neighbourhood. Mitchel et al. address contamination at the molecule level, whereas smiDE models expression dependence. Neither operation creates independent observations of the same lineage at different locations.

The practical question is which counterfactual locations are credible. A relabelled patch may land in a biologically inaccessible compartment. A tightly matched comparison can instead discard nearly every cell in the patch interior. Both procedures change the population being compared. We recommend reporting match coverage, an empirical null and sensitivity to the size of the clone together.

Thresholds preceded real-data analysis and were not externally registered. The simulation parameters were chosen. Its relocation control knows the growth rule. Eligible-cell definition, neighbourhood structure and measurement error are linked. A clone confined to one region cannot identify a lineage effect conditional on location. Marker selection using in-situ interiors can retain both ambient RNA and tissue gradients. Sections can share donors, so a section bootstrap does not quantify between-donor variation. After-measurement spikes can overstate sensitivity. Published labels may have spatially correlated errors. Only one imaging study contributed clone labels. Software, file formats and missing independent references limited comparisons. Some citations rely on abstracts and supplied metadata. Dataset authors were not consulted.

## Methods

An autonomous AI agent planned implementation details and executed the study under SPACECLONES protocol version 2.0. The protocol fixed the decision rules before real-data results. The master seed was 20261215. Deterministic substreams use the section, experiment and condition identifiers. The lattice simulation used seed 20261216.

### Lattice benchmark

We simulated 300 tissues per architecture on a periodic 60 × 60 grid. Islands occupied the upper 30% of a Gaussian-smoothed white noise field (standard deviation 2.5 cells). For regional tissue we smoothed at 8 cells, standardized the field and set the stromal probability to 0.20 plus 0.10 times the field, clipped to 0.02–0.38. Poisson means per gene were 20 in stroma and either 2 or 0 in epithelium. We summed independent genes (set sizes 1, 5, 20). At each fixed transfer probability (0%, 5%, 10%, 20%), molecules moved independently to uniformly chosen destinations among the 4 cardinal neighbours.

We retained tissues whose largest epithelial component had at least 450 cells. Founders were sampled uniformly from this component with replacement. All founders in a tissue shared independent exponential edge times with mean 1. First arrivals defined nested clones of sizes 25, 100, 400. A normal approximation to sampling without replacement compared the clone mean with the remaining epithelium. Random priorities generated size-matched scattered labels. For growth-matched tests we ranked the first clone among all 200 placements, doubling the smaller inclusive tail and capping the result at unity. For power we added independent Poisson counts to the first clone of 100 cells. The increments averaged 5%, 10%, 20%, 40% of the baseline epithelial expectation for the 5-gene enriched score, before transfer at 10%. We bootstrapped complete tissues, keeping placements together and methods paired.

### Data admission and measurement

We required open processed counts, spatial positions convertible to micrometres, section identifiers and at least 1,000 eligible cells or spots in a section. We retained depositor annotations where possible. For label transfer we scaled each shared-gene library to 10,000, applied the log of one plus the count and selected the reference type centroid with the highest Pearson correlation. Correlations below 0.2 left cells unassigned. We chose malignant cells, epithelial cells or the most frequent type in that order. Untyped sections contributed only where type was unnecessary. The null-label benchmark used raw counts, excluding individual genes with no variance or detected in fewer than 20 eligible cells on the released matrix.

We discarded Delaunay edges longer than 3 times the median nearest-neighbour distance.

The sensitivity graph symmetrized links to the 6 nearest neighbours. For labels of at least 10 members, we averaged the within-label neighbour fraction over members with positive degree, retaining all neighbours in the denominator. We recorded heterotypic contact, connected components, radius of gyration relative to an equal-density disc and a join count standardized against fixed-size random labelling of eligible cells. We estimated local density as 5 divided by the disc area enclosing the nearest 6 neighbours.

For PEtracer we considered seeded tumours and tree depths with median clade sizes nearest 25, 100, 400 cells. Duplicate memberships within a section counted once in the primary summaries.

PEtracer required at least 3 non-malignant types with at least 200 cells each for an external reference to qualify.

A gene was foreign if its mean in the eligible reference type was below 1% of the maximum across other types and fewer than 2% of eligible reference cells expressed it. We varied the mean cutoff to 0.5% and 5%. We assigned each marker to the type with highest mean expression and summed its full marker set to form a score. When no suitable dissociated reference was available, the reference used cells surrounded by their own type out to 2 graph steps. We grouped cells into 10 bins of heterotypic contact and resampled sections for pooled curves. We regressed each cell’s foreign count on summed adjacent foreign counts with an intercept. This slope does not identify a transfer probability.

For the Xenium nuclear arm we retained transcripts assigned to a matrix cell, overlapping the nucleus and passing a minimum quality value of 20. Cell identities and the reference marker sets remained fixed.

### Null labels and calibration

Timing the first usable section selected L2, targeting up to 3 sections per dataset and platform and 200 labels per section, generator and size (25, 100, 400 cells). We sampled scattered labels uniformly without replacement. For first-passage growth, we sampled founders uniformly among eligible cells in components large enough to hold the clone. Each clone used fresh exponential edge times. Where scheduled, we attempted local replacement of each member with probability 25% or 50%, sampling unused eligible cells within 10 times the median eligible nearest-neighbour distance.

For each transplant we sampled uniformly among the smallest available templates at least as large as the target and subsampled excess members at random. After a uniform rotation and translation to a random eligible anchor, we assigned points to nearest unused eligible cells. We rejected placements when more than 10% of distances exceeded 2 times the median eligible nearest-neighbour distance. We allowed up to 200 attempts for each of up to 3 template draws per label. This conditions the comparison on tissue regions where the template fits.

We screened each method on 200 scattered labels of size 100 per section. We retained methods with marginal rejection frequencies of 3%–7% among individual genes in released counts at the 5% level. T1 was a tie-corrected rank sum. T2 compared the difference in means with 199 unrestricted draws. T3 divided the range of the clone and complement means by its average over 12,000 scrambles. The original call required a ratio of at least 2 and a Bonferroni-adjusted upper-tail probability strictly below 0.01. T4 tested positive Moran autocorrelation on a within-clone clique without self-links. T5 used a predictive t contrast against up to 5 disjoint, equally sized background pools. These synthetic pools supply no independent biological replication. T6 fitted a quadratic coordinate trend and adjusted for adjacent other-type expression of the same gene.

Non-foreign genes were split into 3 strata by Moran’s I on the induced eligible graph. We estimated rejection at 5% and 1% and applied Benjamini–Hochberg correction across individual genes per label. For scheduled interaction testing (T7), LIANA’s CellPhoneDB implementation compared clone cells to adjacent non-eligible types with at least 5 neighbours. We log-transformed counts after scaling libraries to 10,000 and used species-specific resources. This endpoint did not enter the primary decision.

Two-sided mean tests double the smaller of the inclusive tail proportions after including the observed statistic. Labels of the same size within a section shared a reference bank. For pooled error rates we drew 2,000 bootstrap replicates, resampling sections when at least 3 contributed and labels otherwise. The 95% percentile intervals condition on the reference banks and the winning class. We did not adjust descriptive intervals for multiplicity.

### Alternative reference distributions

We considered unrestricted randomization (N0), regrowth (N1), rigid relocation (N2), translation with reflection at bounding-box edges (N3) and disjoint local pairs with random sign flips (N4). N3 shifted each mask separately. N4 greedily matched all members to unused controls within 10 median nearest-neighbour distances, minimizing squared differences in standardized heterotypic contact and neighbouring foreign expression. Incomplete matches were ineligible. Tests used 199 draws. Variogram matching (N5) was optional and was not run.

The full design assessed robustness to 25% local dispersal, transplantation, disjoint boundary swaps of 10% of members and altered eligibility. Where feasible we dropped the rarest eligible type if alternatives remained and added the most frequent non-eligible type.

For power we sampled up to 50 intrinsic genes per section. Independent Poisson increments had means of 5%, 10%, 20%, 40% of the average count over each cell and its eligible graph neighbours. We retained increments in any overlapping reference mask. The increments themselves were never misassigned, which may overstate power.

Calibration and spike-in power used the full panel of filtered individual genes. The selection rule did not test calibration of the summed markers that define a separate primary endpoint. Power is conditional on successful evaluation and can refer to different sets of labels for different methods.

The supplemental resolution check used the primary geometry, platform, section and size combinations contributing to the cross-platform decision. With the same seeds we doubled the number of ranks available including the observed value, checking the shorter prefix against the original histograms. Differences were bootstrapped within paired observations, by section where possible. This check had no role in model selection.

We reused those draw matrices for the supplemental summed scores, including reference-defined markers below the individual-gene detection filter. The score for each source cell type was the sum of its markers across cells in the label. Two-sided empirical tests counted ties in both tails.

### PEtracer re-analysis

The prespecified graph excluded nonmalignant cells. To check a discrepancy with the source population we reconstructed the spatial graph from the deposited obsm/spatial coordinates for all cells sharing the tumour identifier. The pooled radius of 100 μm yielded 16,468,664 unordered edges, including 78 between different sections. We removed 1 isolated cell and recomputed Moran coefficients on raw counts. This additional population check was conducted after the primary analysis.

In the expanded tumour we linked cells sharing an ancestor within 10 days in the collapsed tree. Spatial edges joined malignant cells within 100 μm in a section. Following the source analysis we omitted section M3-3. We removed isolates separately for each graph. We evaluated raw-count Moran statistics with 1,000 permutations, including the observation in each upper tail and requiring a Benjamini–Hochberg adjusted probability below 5% across genes. The fidelity target was Cldn4 higher lineage I and lower spatial I than Fgf1 and Fgfbp1.

The study-specific N4 comparison matched cells of different families without replacement within the same section and spatial radius. Greedy matching minimized the sum of squared differences in heterotypic contact and neighbouring foreign expression, each standardized, plus squared distance in units of the search radius. Each permutation independently exchanged expression within pairs with probability 50%, leaving unmatched cells fixed. We repeated the lineage analysis for cells with at least median observed-site coverage.

### Prespecified decision rules

Compactness required a median within-clone neighbour fraction of at least 0.5 for labels with at least 25 members in 2 or more datasets. Medians below 0.2 in every evaluated imaging dataset refuted compactness. The primary error endpoint pooled test counts for sizes of 100 or more on released tissue, preferring T2 to T1 within each section. The design specified transplants when templates existed and regrowth otherwise. The decision used the larger rate across foreign genes and scores, switching to the highest intrinsic stratum only when foreign genes were unavailable throughout. Support required at least 15% rejection on 2 or more platforms. Refutation required at most 7.5% on every evaluated platform with at least 2 evaluated.

Mechanistic support required at least 2 positive contrasts with intervals excluding 0. Planned contrasts compared foreign genes with all intrinsic genes, released counts with each correction across all genes and scores, and Slide-seq with Slide-tags only for matched tumours. For paired masks, rejection-rate differences were averaged within section and sections weighted equally when at least 3 contributed. Otherwise masks received equal weight. Corrections sufficed only if each platform reaching 15% had a corrected endpoint at or below 7.5%.

Calibration required rejection within 3%–7% across platforms and scheduled perturbations. Approximate calibration allowed 2%–10%. Candidates needed complete coverage. The best qualifying tier was ranked by power at size 100 and a 20% increment. Ties within 2 percentage points favoured earlier methods in the order N2, N3, N4, N1, N5. We flagged power below 50% of N0 or retention below 50% across available real controls. Re-analysis required successful fidelity and at least 5 reproduced calls. Loss of at least 25% in a qualifying study supported change. Loss below 10% throughout refuted it. Missing endpoints were left unevaluated.

The interaction analysis used LIANA (Dimitrov et al.).

## Data and code availability

**D1 · SpaceBar (Kinsler et al.)** · https://github.com/grantkinsler/SpatialBarcodes, https://www.nature.com/articles/s41592-025-02968-w · rejected (missing counts).

**D2 · PEtracer (Koblan et al.)** · 10.6084/m9.figshare.28473866.v1, GSE290975 · admitted.

**S1 · Xenium lung tumours (Bilous et al.)** · GSE311609, CELLxGENE bd552f76-1f1b-43a3-b9ee-0aace57e90d6 · admitted with flags.

**S5 · cellAdmix reference datasets (Mitchel et al.)** · http://pklab.org/peterk/cellAdmix/ · rejected (access).

**D4 · KP-Tracer (Jones et al.)** · 10.5281/zenodo.19771804 · admitted with flags.

**D3 · SPACE-seq (Jia et al.)** · GSE327939, GSE326431, GSE327687 · rejected (missing counts).

**D5 · SUMMIT (Bracht et al.)** · GSE309560, GSE309537 · admitted with flags.

**S2 · Xenium breast tissue (Janesick et al.)** · GSE243168, GSE243275 · admitted with flags.

**S3 · Tissue microarrays (Wang et al.)** · GSE308145, GSE308146, GSE308147, GSE308148, doi:10.5281/zenodo.16848917 · admitted with flags.

**D6 · Perturb-map (Dhainaut et al.)** · GSE193460 · rejected (too small).

**S4 · Spatial Touchstone (Plummer et al.)** · GSE277080 · admitted with flags.

**D7 · Spatio-DARLIN (Gao et al.)** · GSE296896, GSE296897 · admitted with flags.

The lung reference from Dong et al. was obtained from CELLxGENE under CC BY 4.0. We grouped its annotations into broad cell types and transferred labels to the spatial sections.

The processed tissue arrays from Wang et al. were obtained from the Zenodo release listed above (cc-by-4.0). We converted available matrices to section-level objects.

The local package contains the controller, version pins, configurations, gate decisions, figure tables and claim ledger. Raw deposits are excluded. Public availability of a deposit does not establish permission to redistribute derivatives. No submission or public data deposit was made.

Analysis packages included numpy 2.5.3, scipy 1.18.1, pandas 3.1.2, anndata 0.14.0, matplotlib 3.11.2. The full environment is recorded in requirements.txt.

## References

Kinsler G et al. (2026). SpaceBar enables single-cell-resolution clone tracing with imaging-based spatial transcriptomics. Nature Methods 23, 328–333. [doi:10.1038/s41592-025-02968-w](https://doi.org/10.1038/s41592-025-02968-w)

Koblan LW et al. (2025). High-resolution spatial mapping of cell state and lineage dynamics in vivo with PEtracer. Science 390, eadx3800. [doi:10.1126/science.adx3800](https://doi.org/10.1126/science.adx3800)

Mitchel J et al. (2026). Impact and correction of segmentation errors in spatial transcriptomics. Nature Genetics 58, 434–444. [doi:10.1038/s41588-025-02497-4](https://doi.org/10.1038/s41588-025-02497-4)

Vasconcelos AG et al. (2026). Differential expression analysis for spatially correlated data using smiDE. Genome Biology 27, 21. [doi:10.1186/s13059-025-03867-1](https://doi.org/10.1186/s13059-025-03867-1)

Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. Nature Communications 12, 738. [doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1)

Weine E et al. (2026). SOUR Disentangles Heritable and Microenvironmental Contributions to Intratumoral Heterogeneity in Spatial Lineage Tracing Data. bioRxiv preprint. [doi:10.64898/2026.11.19.767955](https://doi.org/10.64898/2026.11.19.767955)

Jia Y et al. (2026). SPACE-seq integrates spatial transcriptomics and lineage tracing in native tissues. Cell Stem Cell 33:1398–1413.e10. [doi:10.1016/j.stem.2026.05.017](https://doi.org/10.1016/j.stem.2026.05.017)

Jones MG et al. (2026). Spatiotemporal lineage tracing reveals the dynamic spatial architecture of tumor growth and metastasis. Nature Genetics 58:2398–2410. [doi:10.1038/s41588-026-02739-z](https://doi.org/10.1038/s41588-026-02739-z)

Bracht SA et al. (2025). Mitochondrial clone tracing within spatially intact human tissues. bioRxiv. [doi:10.1101/2025.07.11.664452](https://doi.org/10.1101/2025.07.11.664452)

Dhainaut M et al. (2022). Spatial CRISPR genomics identifies regulators of the tumor microenvironment. Cell 185:1223–1239.e20. [doi:10.1016/j.cell.2022.02.015](https://doi.org/10.1016/j.cell.2022.02.015)

Gao J et al. (2026). Spatio-DARLIN enables robust and efficient in situ lineage tracing in mice at single-cell resolution. Nature Methods 23:1588–1597. [doi:10.1038/s41592-026-03151-5](https://doi.org/10.1038/s41592-026-03151-5)

Russell AJC et al. (2024). Slide-tags enables single-nucleus barcoding for multimodal spatial genomics. Nature 625:101–109. [doi:10.1038/s41586-023-06837-4](https://doi.org/10.1038/s41586-023-06837-4)

Bilous M et al. (2026). Resolving sensitivity, specificity and signal contamination in Xenium spatial transcriptomics. Nature Methods 23:1152–1162. [doi:10.1038/s41592-026-03089-8](https://doi.org/10.1038/s41592-026-03089-8)

Janesick A et al. (2023). High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. Nature Communications 14:8353. [doi:10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x)

Wang H et al. (2025). Systematic benchmarking of imaging spatial transcriptomics platforms in FFPE tissues. Nature Communications 16:10215. [doi:10.1038/s41467-025-64990-y](https://doi.org/10.1038/s41467-025-64990-y)

Plummer JT et al. (2026). Standardized metrics for assessment and reproducibility of imaging-based spatial transcriptomics datasets. Nature Biotechnology 44:1213–1225. [doi:10.1038/s41587-025-02811-9](https://doi.org/10.1038/s41587-025-02811-9)

Dimitrov D et al. (2022). Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. Nature Communications 13:3224. [doi:10.1038/s41467-022-30755-0](https://doi.org/10.1038/s41467-022-30755-0)
