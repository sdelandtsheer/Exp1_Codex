# Benchmarking spatial randomization for apparent lineage effects in spatial transcriptomics

## Abstract

### Background

Related cells often occupy the same tissue neighbourhood. A test that compares their expression with dispersed cells can therefore detect genuine regional differences even when ancestry has no effect. We asked which randomization schemes distinguish spatial sampling from an imposed clonal signal.

### Results

We placed synthetic groups on 31 sections across 6 assay classes. The primary comparison used 4 training and 13 held-out patients with breast cancer. Among held-out cells with at least one assigned EPCAM or KRT8 transcript, unrestricted tests of an immune-marker sum rejected at a nominal 5% in 48.2% of compact and 4.4% of scattered groups of 100 cells. The paired difference was 43.8 percentage points (95% patient bootstrap interval 35.5 to 52.0). Within the first 200 of 1000 compact groups per patient, rigid and reflected shifts tested every target and rejected in 4.6% and 4.5%, respectively. Moving two groups together under a distance constraint yielded complete tests for 51.6% of targets. On those with results, patient-specific rejection reached 13.0%. With thresholds learned in training patients, a 20% simulated increase yielded 5.8% detection at 4.7% baseline rejection for rigid shifts. In mouse tissue, section-stratified spot tests rejected 25.0% of genes on average over 715 reallocations of the same 13 annotations.

### Conclusions

Single-group shifts reduced rejection under one synthetic growth law, with little sensitivity to modest increases. A field constraint changed which groups could be tested. Report unsuccessful placements, demonstrate error control on new donors and seek independent lineage replication before interpreting spatial enrichment as inheritance.

Keywords    Spatial transcriptomics, lineage tracing, randomization inference, spatial dependence, pseudoreplication, benchmark

## Background

A clone expanding along a stromal boundary may share signals, immune neighbours and errors in transcript assignment. Even a perfectly measured lineage can then mark a region with unusual expression. Spatial barcoding and lineage recording make it possible to measure how transcriptional states vary within and between families [1, 2, 3, 4]. Interpreting a contrast as inherited requires an account of where the related cells could have occurred.

Cells from one individual share sources of variation, and treating them as independent can distort tests [5, 6, 7]. Within a section, spatial structure adds another level. Segmentation can assign molecules across cell boundaries [8, 9]. Legitimate cell states, cellular composition and sampling depth can also vary spatially. Correlation models and contamination-aware differential expression address parts of this problem [10, 11]. The SOUR preprint jointly models lineage and location [12]. Lyu and colleagues compared geometry-restricted controls for responses around perturbation sources [13]. Their near–far contrasts concern surrounding cells. Here the response is measured inside the labelled group.

The unresolved question is operational. Given one observed group, does moving its shape around the tissue generate an appropriate comparison? Random shifts can change dependence at boundaries [14, 15]. A method can appear well calibrated by testing only easily moved groups, and a sensitive test may simply start with a high rejection rate. We therefore held counts and target groups fixed, varied the reference law and measured feasibility, null rejection and detection separately. We then asked what changes when the experimental unit is an annotated region rather than a spot.

## Methods

### Question and analysis sequence

For a fixed section, eligibility rule, group size, generator and reference scheme, we estimated the probability of rejection over synthetic assignments. A label was generated without changing any measured count. Baseline rejection is a false attribution only if read as evidence for a direct effect of that label. A difference in regional means can be real. We did not estimate a false discovery rate for naturally occurring lineages.

We first audited two implementations of the same SPACECLONES protocol, designated A (reflected single-group movement) and B (rigid single-group movement). Both historical outcomes were known. We compared accessions, directed the same eligibility rules at shared barcodes and checked count matrices, coordinates and available denominators. We retained each historical analysis under its own pooling and tail rules. Supplement S1 describes the crosswalk. The new comparison was specified internally before testing the additional specimens. It was not externally registered. Training and evaluation patients came from the same study.

### Samples and measured features

We used Xenium breast-panel runs GSM9509156–GSM9509172 from GSE311609, taking the first run per patient and excluding technical repeats of B1 [9, 16]. The first four accessions trained thresholds. The remaining thirteen evaluated them. We matched matrix barcodes to centroids and retained a cell if EPCAM or KRT8 was detected. These epithelial-associated markers provide a reproducible expression gate [17]. A single transcript suffices, so mixed cells and assignment errors may enter. We required at least 1000 eligible observations, known coordinates, all panel genes and a nonconstant summed score.

The prespecified response was the sum of raw CD4, CD8A and MS4A1 molecules in the focal group. We selected these immune-associated genes by annotation and availability [18]. They need not be exclusive to immune cells. Single-gene tests retained zeros. Sensitivities used library size, an epithelial comparator, the sum of per-cell panel fractions of library size, and the sum of log1p-transformed markers scaled to median positive depth. The comparator was CLDN4 where available and otherwise EPCAM, which also enters the gate. We permuted cell scores once within section, recorded broad type and depth decile. The new breast specimens had no independent type stratum, so this shuffle conditions only on depth.

We included context sections from Janesick breast tissue [19, 20], lung Xenium [9, 16] with a dissociated annotation reference [21], PEtracer mouse tumours [2, 22], bead arrays and Slide-tags [3, 23], CosMx [24, 25] and spatial bins [4, 26]. Histories supplied their eligibility masks. Comparisons among technologies were descriptive. In the two Janesick sections we repeated the analysis on the supervised malignant set, proxy-positive cells and all cells. For the malignant set we used counts overlapping nuclei at quality score ≥20 as a sensitivity. The change in counting compartment can alter depth and gene composition.

### How synthetic groups were placed

Coordinates were scaled by the median distance to the nearest other eligible observation. From a uniformly sampled founder we followed directed links to the six nearest eligible neighbours within three such distances. Independent unit-rate exponential traversal times defined the order of first arrival. We retained the first 100 sites. Each field contained two disjoint groups grown sequentially, with at most 20 founder attempts per group. Short growth failed and the second group was redrawn if it overlapped the first. Scattered labels sampled 100 sites uniformly without replacement. The focal statistic used the first compact group or the scattered sample. The second group made it possible to measure distortion after joint movement (Fig. 1).

Each evaluation and training section had 1000 attempts per generator. For the primary geometry comparison, five independent banks of 999 uniform samples each served consecutive batches of 200 attempts. The paired correction experiment used the first 200 compact fields and 199 references per test. We reduced the latter budget after timing placement without evaluating expression. Context designs used 200 attempts and 199 references. Failed placements remained in the planned denominator and contributed no test. We hashed sorted memberships within each label before analysis.

### Reference distributions

All harmonized tests used the same target cells and scores. For observation S and B reference totals, let L and U count reference values ≤ S and ≥ S. We used min{1, 2[1 + min(L,U)]/(B + 1)} and rejected at P ≤ 0.05. This inclusive convention is conservative under ties when assignments are exchangeable [27, 28]. A randomized-rank check assigned the observation a uniform slot among tied totals. Separate checks used an absolute deviation from the eligible mean and a tie-corrected normal approximation to the Wilcoxon rank sum.

![Figure 1](../figures/Fig1.png)

Figure 1. Four sampling patterns on the same breast section. A, uniformly scattered sites. B, two disjoint groups grown on the eligible graph. C, a rotated Perturb-map annotation transferred to the same tissue. D, an accepted joint relocation of B. Points show occupied 60 μm bins, with coloured area increasing with membership. The grey background shows assigned marker counts per eligible cell, saturated at one. Illustrations use the first successful examples on the first shared section. The 1 mm scale applies to each panel.

Uniform sampling (N0) ignores geometry. N0z uses a normal tail for the absolute difference from the eligible mean with the root mean square deviation among uniform draws as its scale. Regrow repeats focal growth. The oracle independently repeats the full two-group generator and retains complete fields, including its overlap and retry rules. This positive calibration control knows how the labels were created. Banks of these reference groups were shared within each scenario, separately from the target draws.

Rigid translates the focal centroid to a uniform eligible anchor. We discarded a proposal if more than 10% of targets lay beyond two distance units of any site, then allocated nearest unused sites in order of increasing initial residual. Reflect uses the same anchors but folds coordinates at the sides of the eligible bounding rectangle and assigns nearest unused sites in membership order. Reflection places points back inside a box, which may contain large gaps in actual tissue. Reflect has no distance cutoff.

Field applies the same reflected vector to both groups, assigning the focal group first and excluding previously used sites across the field. We rejected a proposal if any assignment exceeded six units or if more than 10% exceeded two units in either group. Equal distances were resolved by row index. Requiring all 199 references within 6000 proposals defines a complete test. We separately allowed the historical rigid minimum of 99 draws. We measured collisions, displacement, radius, between-group centroid distances, adjacency and overlap. Additional controls used rotation, paired local swaps and unfiltered field movement (Supplement S2).

### Added counts, matched error and transfer

To measure sensitivity we added independent Poisson counts to each panel gene in each focal cell. Its expected increment was 5%, 10%, 20% or 40% of the mean over that cell and its six nearest neighbours. The 20% condition was primary. We retained the original matching variables and library sizes. Every method saw identical increments. A reference containing focal cells received their increments too. For a sensitivity we froze all reference scores. Detection denotes rejection after injection, including retained baseline calls. We also counted newly positive and lost calls.

We report three operating points. Nominal testing used the fixed 0.05 cutoff. Error matching within an evaluation donor selected the first attainable P threshold at which the baseline rejection fraction reached 5%. If rejection just below the threshold was a and including the boundary gave b, each boundary observation received weight (0.05 − a)/(b − a). We applied this rule to injected observations. This descriptive comparison uses evaluation outcomes. For transfer, each training donor with usable tests contributed equal probability mass to the baseline distribution. The resulting cutoff and boundary weight were applied unchanged to each evaluation donor. Every power comparison is accompanied by its achieved baseline rejection.

### Statistical units and decision rules

We averaged within section, then within donor, with equal weights for donors. We used paired percentile intervals from 10000 resamples of donors, preserving all sections, methods and targets. We show individual estimates without donor intervals where fewer than three donors were available. Monte Carlo uncertainty in the primary mean difference uses the variance among five independent batches per patient. Genes, shifts and repeated assignments do not contribute additional donors.

The primary contrast was compact minus scattered rejection on the summed panel. We compared Rigid, Reflect and Field with N0 on identical feasible masks by two-sided exact sign tests of donor differences, discarding ties, with Holm correction [29]. We also report the intersection across methods. Simultaneous intervals for the three mean shifts use Bonferroni-adjusted bootstrap percentiles. A restricted calibration claim required at least 90% usable targets in each evaluation patient and a simultaneous 95% interval wholly inside 3–7% for the patient mean. The wider 2–10% band is descriptive. Universal support would require complete coverage over the full historical design. Secondary endpoints and post-review analyses are exploratory.

### Annotated regions and experimental replication

We reconstructed tumour annotations in four Perturb-map Visium sections [30, 31, 32]. We considered every allocation of four generic KP annotations against nine others. For each allocation, we compared section-stratified spot ranks [33, 34], Welch tests on region means and log-normalized region totals with section intercepts. We applied Benjamini–Hochberg correction across genes separately within each allocation at 5% [35]. The fractions rejected at nominal P < 0.05 and the counts passing multiplicity correction answer different questions. We repeated the tests with one selected annotation per section, within-section shuffles and spatial patches placed without expression. Supplement S4 gives normalization, feature exclusion and assignment details.

We compared a separate pathologist-defined immune infiltrate with invasive carcinoma using HER2ST annotations [36, 37]. We pooled marker counts per 10000 molecules within each compartment and used all sign flips of patient differences. We required both regions and the complete panel. The historical comparison of connective tissue and invasive cancer used different markers. These checks address regional biology only.

### Computational provenance and AI use

Separate random streams derive from master seed 20261218 and task identifiers by SHA-256. We retained the original studies and distinguished predeclared analyses from follow-up checks. AI systems designed and implemented the analyses, ran the computations, checked references, produced the figures and drafted and revised the text. The critical reviews were internal AI exercises. No independent human review or approval is represented.

## Results

### How much material was independent?

The two historical analyses scheduled 33 and 15 sections. Of 8 shared acquisitions, only 3 used identical eligible populations. The union contained 40 acquisitions. Only two sections had matching eligibility and marker sums in both analyses. These were serial sections from the same Janesick biopsy. Their marker lists differed even there. Ordered barcodes, counts, coordinates and eligibility agreed on both. The historical percentages therefore describe overlapping experiments with different targets (Fig. 2).

The new benchmark included 1388308 eligible observations on 31 sections (Table 1). We recorded 47534 successful placements among 49200 requests across the main and sensitivity designs, including repeated use of the same tissues. All primary breast assignments succeeded. Elsewhere, unavailable templates and poor spatial fits reduced the population that could be tested (Supplement S3).

Table 1. Sampling units in the new benchmark

| Analysis | Sections | Eligible | Sources | Role |
| --- | --- | --- | --- | --- |
| Breast training | 4 | 137061 | 4 | Thresholds |
| Breast evaluation | 13 | 875417 | 13 | Primary |
| Reused tissues | 14 | 375830 | 11 | Sensitivity |
| Total | 31 | 1388308 | 28 | Distinct sections |

Sources count identifiable donor units. The 2 unresolved context sections contribute to descriptive comparisons only. The breast evaluation is entirely Xenium. Cells, nuclei, beads and bins remain distinct measurement units. The regional controls and shape donors are outside these totals.

### Local sampling produced mostly marker deficits

Among 13000 held-out compact groups, 6269 rejected under uniform sampling, compared with 574 scattered groups. The difference of 43.8 percentage points was positive in all 13 patients. Its Monte Carlo standard error was 0.46 points. Leaving one patient out gave estimates from 42.3 to 45.6 points.

Of the compact rejections, 4541 (72.4%) were deficits. Randomizing tied ranks gave 49.5% compact and 5.0% scattered rejection. Compact-group totals varied 8.63 times as much as predicted by uniform sampling without replacement, against 1.01 for scattered labels. Within each compact group a mean 84.8% of nearest-neighbour links stayed inside the group.

![Figure 2](../figures/Fig2.png)

Figure 2. The compact–scattered difference varied across tissues. A, paired rejection fractions in each held-out patient, sorted by difference. B, reused or contextual sections, with one row per section. The first three rows in B are bead arrays. C, historical platform summaries under implementation A or B. These use different panels, templates and denominators. Lines mark 5%.

### Cell selection and expression scale changed the signal

The compact–scattered difference was 38.8 points for CD4, 15.9 for CD8A and 4.2 for MS4A1. It reached 54.0 points for total library size. Dividing the panel by library size left a 40.2-point gap. Matching reference groups by depth decile and by which epithelial markers were detected gave 41.1% rejection for compact groups. Shuffling panel scores within depth strata reduced the gap to 4.1 points (Fig. 3). Local variation beyond our coarse depth adjustment contributed to the signal.

On the two sections of the shared biopsy, compact rejection was 28.0% and 33.0% among supervised malignant cells, 63.5% and 74.0% under the expression gate, and 73.5% and 72.0% using all cells. In a post hoc cross-tabulation, cells outside the supervised malignant set accounted for 88.7% and 90.0% of panel molecules in gate-positive cells. Immune-labelled cells alone contributed 36.5% and 33.8%. The gate therefore captures a mixture of populations in this biopsy. The proportions cannot be transferred to the evaluation series.

Restricting counts to nuclei in the supervised set yielded 21.5% and 22.5% rejection. The reduction could reflect altered molecular assignment, loss of cytoplasmic signal or reduced depth. This comparison does not separate those explanations.

![Figure 3](../figures/Fig3.png)

Figure 3. Composition and measurement affect apparent group differences. A, equal-patient means and 95% patient bootstrap intervals. Fraction denotes panel counts divided by depth. Shuffled denotes permutation within depth deciles. B, supervised malignant cells, the EPCAM or KRT8 proxy and all cells on two serial sections. C, counts assigned to entire cells or restricted to nuclei for the malignant set. Bar colours identify the same sections in B and C.

### Which units can be relabelled?

Perturb-map contributed 4 sections from 3 mice. Only 540–724 tumour spots per section were eligible, below the original 1000-spot minimum. The phenotype labels followed expression clustering, and generic KP labels spanned disconnected components. Imaging of adjacent sections informed annotations but did not give an independent boundary and genotype for every group. We retained this example as a diagnostic of replication (Fig. 4).

Across 715 allocations of the same material, section-stratified ranks rejected 24.98% of 10310 genes on average. The median number passing multiplicity correction was 1107. A Welch comparison of region means rejected 5.05%, with median 0 discoveries. Restricting to 108 section-balanced assignments raised region-mean rejection to 8.62%. For the balanced allocations, region totals with section intercepts gave 4.82%, compared with 5.00% over all 714 estimable splits.

After shuffling spot membership within sections, stratified rank rejection fell to 5.1%. Pooled ranks still rejected 36.5%, despite section centring. Omitting an approximate set of grouping genes left 2388 genes and 19.0% rejection. Matched-size patches placed without consulting expression yielded 12.2% on the expression-selected KP support and 32.3% across annotated tissue. Local sampling can capture regional differences under either rule. Cell composition varies across tissue.

In a fixed-budget simulation from B across 6 paired Xenium sections, a group-level Welch test with 20 groups of 100 cells per arm gave 22.2% detection after a 20% increase, versus 12.0% with five groups of 400. Baseline rejection was 4.5% and 3.9%, respectively. Groups were disjoint within each draw. The comparison does not quantify the benefit of adding animals.

![Figure 4](../figures/Fig4.png)

Figure 4. The unit of replication changes inference. A and B, cumulative fractions of arbitrary KP assignments below each rejection fraction or discovery count. B is linear through one and logarithmic above it. Blocked totals exclude an unestimable split. C, nominal rejection by stratified ranks and region means on annotated groups, within-section shuffles, patches on the KP support (1) and patches on the tissue (2). D, group-level tests with 2000 cells per arm on paired Xenium sections. Dotted lines indicate 5%.

### Relocation reduced average rejection but altered coverage

On the smaller paired design, N0 rejected 47.9% of compact groups. Rigid gave 4.58% (simultaneous 95% interval 3.65–5.73%) and Reflect 4.50% (3.50–5.42%). Each tested every target and met the donor-mean criterion after simultaneous adjustment. Rigid fell inside 3–7% in 10 patients and Reflect in 11 (Fig. 5). Neither range guarantees calibration for a new patient.

Field completed 1342 of 2600 tests. Only 3 patients reached 90% coverage and 3 had no tests. Across 10 evaluable patients Field rejected 6.7% (simultaneous 95% interval 4.97–8.97%), against 52.6% for N0 on the same masks. The upper limit exceeded 7%. Field failed both criteria, so the three methods did not jointly qualify. Sign tests favoured lower rejection for each shift (largest Holm-adjusted P = 0.0020). These tests measure direction. They cannot establish equivalence to 5%.

Weighting masks equally instead of patients, N0 rejected 49.9% of complete Field targets and 45.8% of the remainder. The coverage loss changes the sample being compared. Field and Reflect disagreed on 72 shared calls. In 780 follow-up fields, moving both groups together without the fit filter reproduced every focal Reflect result. The first group was allocated before the second. Requiring fit for both groups changed which translations entered the focal reference. Of 780 follow-up fields, 726 supported a distance filter on the first group alone and 407 supported it on both. On the shared subset the corresponding rejection rates were 7.5% and 6.9%.

Joint reflection did preserve more of the relative geometry. Mean absolute fractional change in centroid distance was 19.5% for an unfiltered shared vector and 108.9% for independent vectors. Cross-group contacts were scarce at baseline. Independent movement produced overlap in 1.0% of proposed fields. Neither transformation guaranteed preservation of intergroup distances.

![Figure 5](../figures/Fig5.png)

Figure 5. Calibration and the cost of requiring a complete field. A, rejection percentages for each patient among complete tests. Asterisks flag less than 90% coverage. Dashes indicate no evaluable masks. B, the percentage of 200 fields meeting the reference requirement. The vertical line marks the coverage threshold. All other displayed methods returned complete tests for these cases.

### Detection depended on how error was matched

At a nominal 5% threshold, adding counts decreased N0 rejection from 47.9% to 45.1% (Table 2). It erased 202 lower-tail calls and generated 130 upper-tail calls. Rigid gained 53 calls and lost 22. The mean realized increase was 19.2% across patients. The local Poisson model added no molecules to 117 focal groups. A positive expected increment need not increase two-sided significance.

Table 2. Detection at three operating points

| Reference | Usable | Base | Added | Matched | Test base | Test added |
| --- | --- | --- | --- | --- | --- | --- |
| N0 | 2600 | 47.9 | 45.1 | 4.9 | 4.5 | 4.3 |
| N0z | 2600 | 43.8 | 42.4 | 7.9 | 3.5 | 5.8 |
| Regrow | 2600 | 4.4 | 5.8 | 6.3 | 7.9 | 9.1 |
| Oracle | 2600 | 4.1 | 5.6 | 6.4 | 6.0 | 7.4 |
| Rigid | 2600 | 4.6 | 5.8 | 6.0 | 4.7 | 5.8 |
| Reflect | 2600 | 4.5 | 5.3 | 5.5 | 4.9 | 5.6 |
| Field | 1342 | 6.7 | 10.0 | 7.7 | 11.4 | 13.5 |

Values after usable counts are percentages. Base and Added use nominal testing without and with the 20% injection. Matched fixes baseline rejection to 5% within each evaluation patient by fractional boundary decisions. The last two columns transfer thresholds from training patients. Each row averages patients with usable tests for that method. Supplement S5 reports the common intersection.

With 199 draws, N0 assigned its minimum P value to an average 32.4% of baseline targets. Reaching 5% therefore required fractional rejection at that minimum. With a fresh uniform bank of 9999 draws, matched detection shifted from 4.9% to 5.6%. Even at that resolution 15.7% of baseline groups reached the floor. The continuous approximation N0z yielded 7.9% matched detection. That approximation also changes the model for the tail. These are sensitivities, not a basis for ranking methods.

With the training patients fixed, Rigid achieved 4.7% baseline rejection (95% interval 3.9–5.6%) and 5.8% detection (4.9–6.9%). Reflect achieved 4.9% (4.0–5.7%) and 5.6% (4.4–6.7%). These pointwise intervals exclude training uncertainty. Field trained on only 2 patients with 1 and 187 complete masks. A single mask therefore carried half the training weight. The resulting 11.4% baseline rejection makes its apparently higher detection difficult to interpret. The same instability affects thresholds learned on the intersection (Fig. 6).

![Figure 6](../figures/Fig6.png)

Figure 6. Detection at nominal, transferred and matched error. A, nominal rejection without and with added counts. B, thresholds transferred from the training set. A and B use available masks for each method. C, mean detection at matched error on common masks, using fractional rejection at each observed boundary. The diagonal marks equal baseline and post-injection rates. Thresholds for C were estimated on evaluation data.

### Limits of biological validation

The Tgfbr2-minus-KP comparison in Perturb-map involved only 2 informative mice. The mean mouse-level stromal contrast was 1.40 log-scale units (two-sided sign-flip P = 0.50). Restricting permutations to preserve the number of labelled groups within each section changed the number of gene-wise stratified rank discoveries from 194 to 0. This changes the reference population and the attainable P values.

In HER2ST, 4 of 5 eligible patients showed higher marker concentration in immune infiltrates. The mean difference was 2.33 per 10000 molecules (exact P = 0.125). The association was inconclusive. An audit of PEtracer reproduced published coefficients after matching the source population, but the specified spatial ranking failed (Supplement S6). We could not estimate the fraction of published discoveries that a validated correction would change.

## Discussion

When labels carry location but no imposed effect, ordinary cell permutation can give persuasive evidence for differences between groups. The strongest evidence here is the paired contrast across previously unused breast specimens. Most calls were deficits. Small contiguous groups can miss immune-rich boundaries that contribute many counts to a section-wide reference, just as a group lying along such a boundary can have an excess. The direction matters when comparing power after adding counts.

The two earlier assessments of relocation asked different questions. One required a complete grid across several challenges. The other accepted fewer references for difficult shapes and compared detection at equal empirical error. In our common experiment the two single-group procedures had quite similar average rejection. Their errors varied among patients and their ability to detect a modest increase was limited. An unfiltered shared vector with unique assignments across both groups reduced centroid-spacing distortion relative to independent shifts that permitted overlap. This comparison changes both constraints. Adding the distance constraint made about half the fields untestable. Removing failures before constructing a comparison changes the scientific target.

These observations complement spatial mixed models, expression-surrogate procedures and methods for joint estimation of lineage and spatial effects [10, 11, 38, 12]. A generative model may ask about variance explained by ancestry across many relatives. A randomization test instead asks whether a particular group differs from a specified distribution of possible groups. Neither question identifies the causal effect of a clone confined to one niche without additional assumptions or replication. The geometry diagnostics extend the concerns raised for perturbation-centred receiver analyses [13] to within-group expression tests.

### Practical recommendations

State what could plausibly have been assigned elsewhere. If the scientific question concerns abundance in a particular region, report that association directly. For lineage attribution, show the occupied area, the distribution of feasible alternative locations and the number of failed proposals. Contrast compact and scattered synthetic labels on the same measurement and population. Use independent donors to evaluate the achieved error of any threshold and report the full distribution of patient estimates. When comparing perturbations, preserve the unit at which the perturbation was assigned and block by donor. For assigned perturbations, prioritize independent animals and matched controls. For natural lineages, sample several independently barcoded families per compartment, seek lineages represented across compartments and identify contrasts without spatial overlap.

### Limitations

The evaluation used one breast panel and one marker gate, and the number of independent patients limits precision in the tails. A better experiment would cross externally imaged compartments and independently read lineage barcodes across donors. The gate can admit immune cells and mixtures. Molecule assignment, genuine signalling, depth and composition remain entangled. Regions constructed from RNA can carry the features later tested. Removing approximate grouping genes changes the population of genes and cannot undo the original selection.

The growth graph and boundary rule are choices. Even the oracle reproduces only our assumed generator. A field with two groups is a minimal joint design, and the rectangular boundary approximates a tissue that can contain disconnected islands. The injected signal uses measured local means and bypasses segmentation. Only training data from the same source study set the transferred cutoffs. The bootstrap represents variation among available patients under this design. It does not account for all prior analytical choices or establish portability to another laboratory.

## Conclusions

Spatially restricted labels frequently identified expression differences without a lineage effect. Average rejection under single-group relocation fell within the prespecified band in a defined synthetic setting. Sensitivity remained modest and whole-field feasibility varied sharply. Evidence for inherited expression still requires biological replication that separates ancestry from place.

## Declarations

### Ethics approval and consent to participate

This secondary computational study used public processed data. No participants were recruited, animals handled or personally identifying information collected for this analysis. Ethical oversight for the original collections is described by their source studies. No new institutional determination is asserted.

### Consent for publication

No identifying patient information or individual clinical images are presented.

### Availability of data and materials

Public accession numbers, source links, checksums and instructions for rebuilding the benchmark are provided in Additional file 1. The accompanying repository contains the analysis code, results, figures and numerical claim ledger. Raw expression matrices remain with the original providers. The software and dataset reuse terms require verification before redistribution beyond the repository.

### Competing interests, funding and contributions

This anonymous version contains no attributed funding, competing-interest or contributor statements. These declarations require confirmation by accountable investigators before submission.

### Acknowledgements and AI disclosure

We acknowledge the investigators who made the original datasets and analysis resources available. AI assistance extended to study design, code, statistical analysis, figure production, writing and internal review. The analysis and interpretation await independent scientific review.

## Abbreviations

BH, Benjamini–Hochberg. KP, Kras and Trp53 mouse lung tumour model. ROC, receiver operating characteristic. N0, unrestricted sampling. N0z, its normal approximation. S2, the shared breast biopsy series. D6, Perturb-map.

## Additional material

Additional file 1 (ZIP). Source tables in CSV format, the numeric evidence ledger and reproducibility instructions. The following supplement is included in this document. The original source reports and full machine-readable diagnostics are retained in the companion repository.

## Supplementary methods and results

### S1. Why the historical estimates differ

We checked 602 historical ledger entries for available source links or agreement with text and reconstructed 40 headline rows. The archived reflected implementation A used exactly sized groups transferred in physical coordinates. The rigid implementation B transferred all points of a shape in scaled units. Its larger size class contained 13 annotated templates spanning 50–148 spots. Treating its label of 100 as an exact count would conflate size and shape. A used marker sums on released counts, with section-specific test choice. B tested absolute deviations of transformed scores. The foreground and neighbouring-type definitions also differed.

Table S1. Historical rejection by assay and endpoint

| History | Assay | Sum rejected | Sum tested | Sum (%) | Gene (%) |
| --- | --- | --- | --- | --- | --- |
| A | MERFISH | 1991 | 10800 | 18.4 | 8.7 |
| A | Slide-tags | 544 | 1046 | 52.0 | 0.9 |
| A | Xenium | 1298 | 4320 | 30.0 | 14.8 |
| B | Visium | 197 | 600 | 32.8 | 7.8 |
| B | Xenium | 190 | 800 | 23.8 | 8.8 |
| B | bead array | 78 | 800 | 9.8 | 4.8 |

Counts refer to mask-by-marker-sum tests. The last column uses separate single-gene denominators. In A the MERFISH sections shared one mouse and the Slide-tags sections another. The Xenium summary in A includes lung tissue, whereas B used two breast sections. The historical bead-array inputs include SUMMIT [39, 40]. These are native summaries without patient reweighting.

A completed 17 of 30 correction settings. Of these, 5 met 3–7% and 4 fell below 2%. On 18377 paired masks, reflected versus uniform rejection was 2.4% versus 6.2% before injection and 6.7% versus 16.2% afterwards. The baseline used 120538935 filtered-gene tests. The injected comparison used 918850 tests on 50 sampled intrinsic genes. These rates cannot be subtracted to estimate changes in calls. Restricting to 1602 masks shared by every method changed uniform baseline rejection to 16.5%. In B the pooled rigid range was 2.67–5.39%, described historically as approximate. Its pooled strata and tolerance for incomplete reference banks differed from A.

In B’s growth simulation at a 20% increase, nominal detection was 22.4% for rigid relocation and 34.4% for N0z. At matched error, the ordering reversed (25.2% versus 16.7%). In its transferred size class, the nominal denominator included unavailable rigid tests as negative results, whereas its empirical curve dropped missing probabilities. B retains a coarse curve but lacks mask memberships and the individual probabilities needed to reconstruct the full empirical curve. We could verify the summary arithmetic, but could not pair those masks with A. We independently compared the algorithms on newly generated masks. Neither historical implementation applied the original whole-field rule.

### S2. Geometric and statistical implementation

The generator graph used directed nearest neighbours to make the growth law explicit and reproducible across platforms. The reference law is conditional on the eligible coordinates, graph, generator, retry limits and successful placement. For each proposal, the reflection map in a dimension of extent w was w − |(x mod 2w) − w| after shifting the lower bound to zero. A spatial grid searched outward to the lower bound on unseen distances. For the rigid pre-fit check, assignment proceeded in order of increasing initial nearest-site distance. The candidate search was exhaustive for 100 sites. These conventions harmonize the historical algorithms while retaining their different fit criteria.

Rotation applied a uniform angle to the focal shape and used the post-assignment distance check. Local pairing selected unused controls by depth decile and distance, searching up to 300 neighbours within 20 pitch units for a group of 100. We independently swapped each pair by a fair coin. The local comparison conditions on a different neighbourhood and requires an additional symmetry assumption. Alternative operations used the first 60 targets in the first two shared sections and in training B17 and evaluation B2. They were diagnostic only.

On the shared biopsy, for the same compact groups with 999 draws, absolute deviation on raw counts rejected in 17.0% and 26.5% of cases. Applying log1p after depth scaling the sum gave 18.0% and 30.5%. Additional file 1 crosses the transforms with both tail rules and draw counts. These single-biopsy sensitivities cannot quantify effects of the different historical marker definitions.

### S3. Failures and changes of placement law

We chose the smallest clade meeting the requested size in each of two PEtracer source mice. For D6 we used the two smallest suitable annotated groups. Subsampling excess members, we centred each shape in units of its source pitch, rotated it and allowed up to 200 anchors. A placement failed if more than 10% of assignments exceeded two recipient pitch units. Probes dispersed a quarter of members to unused sites within ten units or replaced 10% with unused graph neighbours at the boundary. All failed requests, including unavailable sizes, remain in the failure inventory.

Table S2. All unsuccessful target requests

| Generator | Size | Failure | Attempts lost |
| --- | --- | --- | --- |
| KP0 | 400 | template size | 400 |
| KP1 | 100 | template fit | 7 |
| KP1 | 400 | template size | 400 |
| M2 | 100 | template fit | 12 |
| M2 | 400 | template fit | 400 |
| M3 | 100 | template fit | 19 |
| M3 | 400 | template fit | 310 |
| compact | 100 | component | 44 |
| compact | 100 | joint fit | 52 |
| diffuse | 100 | no neighbours | 3 |
| swap | 100 | no neighbours | 19 |

M2 and M3 denote source mice here. KP0 and KP1 denote annotated outlines. Component denotes short growth. Joint fit denotes failure of the second group. No neighbours denotes incomplete dispersal or swapping. Reference failures are recorded separately.

On held-out breast sections, Field attempted 10742833 vectors. The first failing criterion recorded 2654965 excessive single distances and 7759136 cumulative distance violations. Only 328732 proposals were retained, including draws in incomplete banks. In the post-review challenge, we limited both founders to the half of sites closest to a rectangular edge. Rejection was 45.1% under unrestricted sampling, 5.7% for Rigid, 5.4% for Reflect and 4.3% with the altered generator replayed. This positional restriction is a sensitivity test without a claim about growth at biological margins.

### S4. Stratification, label reuse and circularity

The four GSE193460 sections represented mouse 4 twice and mice 5 and 7 once. We retained whole nonperipheral tumour annotations spanning at least ten spots. The original pipeline used k-means grouping, WPRE detection and Leiden clustering before phenotypes were assigned. We kept genes detected in at least 10% of generic KP spots in every section. For the rank and region-mean tests we rescaled counts to the positive median library of selected KP and Tgfbr2 spots within section, applied log1p and centred within the relevant comparison. Van Elteren ranks weighted each section by the reciprocal of one plus its spot count. Pseudobulk tests summed raw counts by region and used log1p after scaling to 10000 molecules.

For the focused annotation contrast we compared four Tgfbr2 groups with all thirteen generic KP groups. We summed Col1a1, Col1a2, Col3a1, Dcn and Lum counts before region normalization to 10000 and log1p. We averaged within-section differences of group means first within each informative mouse and then across mice. Positive values indicate a higher Tgfbr2 score. The original grouping feature vectors were unavailable. For a sensitivity we excluded WPRE and the union of approximate variable-gene lists from both clustering stages. We also used five shuffled layouts and five sets of matched-size spatial groups per support. One assignment separated arms fully by section. The historical zero-variance rank rule returned no discoveries, whereas a blocked linear model could not estimate the group coefficient. These assignments repeatedly use the same material.

For Tgfbr2, both exact gene-wise comparisons used the same absolute stratified rank statistic. Sign flips of the separate panel contrasts assumed symmetric independent paired differences. The Tgfbr2 comparison allowed 2380 assignments without blocking and 240 within section. Exact tests counted absolute statistics at least as large as observed, including the observed assignment. The earliest possible BH crossing rank was 87 without blocking and 860 after blocking. For the balanced KP exercise it was 1910. Absence of BH calls with so few assignments is weak evidence for absence of an effect. Exchangeability of these expression-defined groups remains an assumption.

### S5. Operating points, transfer and uncertainty

Table S3. Common-mask performance at a 20% injection

| Reference | Base | Added | Matched | Test base | Test added |
| --- | --- | --- | --- | --- | --- |
| N0 | 52.6 | 49.9 | 4.7 | 9.2 | 8.8 |
| N0z | 50.2 | 47.1 | 9.0 | 15.8 | 19.9 |
| Regrow | 5.0 | 6.1 | 6.5 | 15.8 | 16.9 |
| Oracle | 4.3 | 5.5 | 6.6 | 16.7 | 17.9 |
| Rigid | 4.7 | 6.0 | 6.3 | 10.8 | 11.5 |
| Reflect | 4.7 | 5.7 | 6.0 | 11.4 | 11.2 |
| Field | 6.7 | 10.0 | 7.7 | 11.4 | 13.5 |

Percentages condition on the 1342 masks in 10 patients that yielded complete results for all arms. The last two columns transfer thresholds from the common training set, which is dominated by a single mask from one training patient. These numbers illustrate selection and instability. The oracle reproduces the generator on its own support. Conditioning observed masks on another method’s success can also invalidate that comparison.

Table S4. Paired changes in baseline rejection

| Method | Mean Δ | Low | High | Donors | Holm P |
| --- | --- | --- | --- | --- | --- |
| Rigid | -43.31 | -52.85 | -33.82 | 13 | 0.00073 |
| Reflect | -43.38 | -52.69 | -34.29 | 13 | 0.00073 |
| Field | -45.93 | -56.04 | -36.14 | 10 | 0.00195 |

Mean differences and simultaneous 95% limits are percentage points relative to N0 on each method’s own support. The sign tests concern paired direction. The intervals estimate means. Each evaluation patient is weighted equally. No correction for multiplicity was applied to transfer analyses.

At the trained P cutoff of 0.06, Rigid and Reflect assigned boundary weights of 0.071 and 0.333. Leaving out one training patient at a time gave achieved baseline ranges of 3.8–5.4% for Rigid and 4.2–6.3% for Reflect. Field spanned 6.4–77.2%. With 999 independent growth draws for each of five batches, the generator control rejected 4.5% and unpaired regrowth 4.6%. We additionally recorded every method’s single-gene responses, threshold discontinuities, tie frequency, frozen-reference sensitivity and power curves. These alternatives were never used to choose the primary panel. The empirical ROC curves are descriptive because the same evaluation masks define the matching target and the injected outcomes.

### S6. Published statistics and controls

In PEtracer, the reconstruction using the source cell population matched the published spatial coefficient to two decimals for 175 of 175 genes [41, 42]. Using the historical restricted population matched 40. The original ranking requirement also failed on the published coefficients themselves. Recovering a number and satisfying that criterion are different outcomes. Without the prespecified fidelity and remedy gates there is no estimate of overturned discoveries.

The separate historical pathology analysis across 8 patients estimated a mean connective-tissue excess of 3.00 stromal counts per 10000 molecules (P = 0.672). In our new immune-panel analysis one section lacked MS4A1 and two lacked an immune compartment. Requiring at least ten spots per compartment retained 4 patients, with a mean difference of 2.22 per 10000 molecules (P = 0.25). No public input supplied both independent replicate labels and an independently defined lineage response for the planned positive control.

### S7. Reproducibility and design changes

The analysis lock is commit 443a5bd in the companion repository. The fixed inputs, scoring decisions and seed fields are specified in the integration directory. Two implementation errors were corrected. A preliminary batched rank used exclusive tails. We replaced it with inclusive counts and regenerated the results on the same masks. An early coverage summary excluded patients without complete tests. Coverage now includes every planned patient. An extreme normal approximation underflow was flagged and floored at the smallest positive floating-point value in the export. Monte Carlo ranks remained strictly positive.

We independently checked the direction of rejected tests and the expression gate after inspecting results. Error matching, simulated transfer and biological replication are distinct targets [43, 44]. The historical studies retain their original decisions. Single-group calibration in the specified evaluation domain does not meet the full protocol remedy criterion. The absence of independently established lineage responses and the historical fidelity failure remain unresolved.

## References

1. Kinsler G, Fagan C, Li H, Kaster J, Dunne M, Vander Velde RJ, et al. SpaceBar enables single-cell-resolution clone tracing with imaging-based spatial transcriptomics. Nat Methods. 2026. https://doi.org/10.1038/s41592-025-02968-w

2. Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. High-resolution spatial mapping of cell state and lineage dynamics in vivo with PEtracer. Science. 2025. https://doi.org/10.1126/science.adx3800

3. Jones MG, Sun D, Min KHJ, Colgan WN, Wang H, Török T, et al. Spatiotemporal lineage tracing reveals the dynamic spatial architecture of tumor growth and metastasis. Nat Genet. 2026. https://doi.org/10.1038/s41588-026-02739-z

4. Gao J, Zhang Z, Chen D, Diao S, Liu S, Wang SW, et al. Spatio-DARLIN enables robust and efficient in situ lineage tracing in mice at single-cell resolution. Nat Methods. 2026. https://doi.org/10.1038/s41592-026-03151-5

5. Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. Nat Commun. 2021. https://doi.org/10.1038/s41467-021-21038-1

6. Squair JW, Gautier M, Kathe C, Anderson MA, James ND, Hutson TH, et al. Confronting false discoveries in single-cell differential expression. Nat Commun. 2021. https://doi.org/10.1038/s41467-021-25960-2

7. Murphy AE, Skene NG. A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. Nat Commun. 2022. https://doi.org/10.1038/s41467-022-35519-4

8. Mitchel J, Gao T, Petukhov V, Cole E, Kharchenko PV. Impact and correction of segmentation errors in spatial transcriptomics. Nat Genet. 2026. https://doi.org/10.1038/s41588-025-02497-4

9. Bilous M, Buszta D, Bac J, Kang S, Dong Y, Tissot S, et al. Resolving sensitivity, specificity and signal contamination in Xenium spatial transcriptomics. Nat Methods. 2026. https://doi.org/10.1038/s41592-026-03089-8

10. Ospina OE, Soupir AC, Manjarres-Betancur R, Gonzalez-Calderon G, Yu X, Fridley BL. Differential gene expression analysis of spatial transcriptomic experiments using spatial mixed models. Sci Rep. 2024. https://doi.org/10.1038/s41598-024-61758-0

11. Vasconcelos AG, McGuire D, Simon N, Danaher P, Shojaie A. Differential expression analysis for spatially correlated data using smiDE. Genome Biol. 2026. https://doi.org/10.1186/s13059-025-03867-1

12. Weine E, Burt D, Abraham KJ, Colgan W, Weissman J, Irizarry RA, et al. SOUR Disentangles Heritable and Microenvironmental Contributions to Intratumoral Heterogeneity in Spatial Lineage Tracing Data. bioRxiv [preprint]. 2026. https://doi.org/10.64898/2026.11.19.767955

13. Lyu Z, Yu Q, Yang R, Shao C, Yang G, Wang Z. Source Geometry and Receiver Ascertainment Limit Spatial Perturbation Inference. Comput Struct Biotechnol J. 2026. https://doi.org/10.34133/csbj.0258

14. Lotwick HW, Silverman BW. Methods for Analysing Spatial Processes of Several Types of Points. J R Stat Soc Series B Methodol. 1982. https://doi.org/10.1111/j.2517-6161.1982.tb01221.x

15. Mrkvička T, Dvořák J, González JA, Mateu J. Revisiting the random shift approach for testing in spatial statistics. Spat Stat. 2021. https://doi.org/10.1016/j.spasta.2020.100430

16. Homicsko K, Gottardo R. Single-cell spatial transcriptomics of archival human lung and breast tumor FFPE samples (GSE311609). NCBI Gene Expression Omnibus [dataset]. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311609 (accessed 18 December 2026).

17. Chen Z, Zhang Y, Li W, Gao C, Huang F, Cheng L, et al. Single cell profiling of female breast fibroadenoma reveals distinct epithelial cell compositions and therapeutic targets. Nat Commun. 2023. https://doi.org/10.1038/s41467-023-39059-3

18. Tietscher S, Wagner J, Anzeneder T, Langwieder C, Rees M, Sobottka B, et al. A comprehensive single-cell map of T cell exhaustion-associated immune environments in human breast cancer. Nat Commun. 2023. https://doi.org/10.1038/s41467-022-35238-w

19. Janesick A, Shelansky R, Gottscho AD, Wagner F, Williams SR, Rouault M, et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. Nat Commun. 2023. https://doi.org/10.1038/s41467-023-43458-x

20. Janesick A, Shelansky R, Gottscho AD, Wagner F, Williams SR, Rouault M, et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis [Xenium] (GSE243168). NCBI Gene Expression Omnibus [dataset]. 2023. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243168 (accessed 18 December 2026).

21. Dong Y, Saglietti C, Bayard Q, Perez AE, Carpentier S, Buszta D, et al. Lung cancer 4 patients archival FFPE samples profiling with Chromium FLEX, dataset version 4ca422ae-e4ad-4884-9073-7c3799cd9143. CZ CELLxGENE Discover [dataset]. 2024. https://cellxgene.cziscience.com/collections/bd552f76-1f1b-43a3-b9ee-0aace57e90d6 (accessed 18 December 2026).

22. Colgan W, Koblan L, Yost K, Zheng P. PEtracer Data, version 1. Figshare [dataset]. 2025. https://doi.org/10.6084/m9.figshare.28473866.v1

23. Jones M, Sun D, Min J, Colgan W, Wang H, Torok T, et al. Processed data for study “Spatiotemporal lineage tracing reveals the dynamic spatial architecture of tumour growth and metastasis”. Zenodo [dataset]. 2026. https://doi.org/10.5281/zenodo.19771805

24. Plummer JT, Dezem FS, Cook DP, Park J, Zhang L, Liu Y, et al. Standardized metrics for assessment and reproducibility of imaging-based spatial transcriptomics datasets. Nat Biotechnol. 2026. https://doi.org/10.1038/s41587-025-02811-9

25. Plummer J, Segato Dezem F, Cook DP, Park J, Zhang L, Liu Y, et al. Standardized metrics for assessment and reproducibility of imaging-based spatial transcriptomics datasets (GSE277080). NCBI Gene Expression Omnibus [dataset]. 2025. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277080 (accessed 18 December 2026).

26. Gao J, Zhang Z, Chen D, Diao S, Liu S, Wang SW, et al. Spatio-DARLIN mouse spatial transcriptomic data (GSE296896). NCBI Gene Expression Omnibus [dataset]. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296896 (accessed 18 December 2026).

27. Phipson B, Smyth GK. Permutation P-values Should Never Be Zero: Calculating Exact P-values When Permutations Are Randomly Drawn. Stat Appl Genet Mol Biol. 2010. https://doi.org/10.2202/1544-6115.1585

28. Hemerik J, Goeman J. Exact testing with random permutations. TEST. 2018. https://doi.org/10.1007/s11749-017-0571-1

29. Holm S. A simple sequentially rejective multiple test procedure. Scand J Stat. 1979. https://www.jstor.org/stable/4615733 (accessed 18 December 2026).

30. Dhainaut M, Rose SA, Akturk G, Wroblewska A, Nielsen SR, Park ES, et al. Spatial CRISPR genomics identifies regulators of the tumor microenvironment. Cell. 2022. https://doi.org/10.1016/j.cell.2022.02.015

31. Rose SA, Dhainaut M, Brown BD. Perturb-map coupled with spatial transcriptomics identifies mutation associated gene signatures in a mouse model of lung adenocarcinoma (GSE193460). NCBI Gene Expression Omnibus [dataset]. 2022. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193460 (accessed 18 December 2026).

32. srose89. Visium Perturb-map data processing, pmap_visium_processing_20211127.Rmd, commit 8e73568. GitHub. 2021. https://github.com/srose89/Perturb-map/blob/8e73568779582c2b93e44457143b24bf84423737/pmap_visium_processing_20211127.Rmd (accessed 18 December 2026).

33. van Elteren P. On the combination of independent two-sample tests of Wilcoxon. Corrected version. Stichting Mathematisch Centrum, Statistische Afdeling SP 68a/60. 1960. https://ir.cwi.nl/pub/8192/ (accessed 18 December 2026).

34. Liang S, Liang Q, Chen R, Chen K. Stratified Test Accurately Identifies Differentially Expressed Genes Under Batch Effects in Single-Cell Data. IEEE/ACM Trans Comput Biol Bioinform. 2021. https://doi.org/10.1109/TCBB.2021.3094650

35. Benjamini Y, Hochberg Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. J R Stat Soc Series B Methodol. 1995. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

36. Andersson A, Larsson L, Stenbeck L, Salmén F, Ehinger A, Wu SZ, et al. Spatial deconvolution of HER2-positive breast cancer delineates tumor-associated cell type interactions. Nat Commun. 2021. https://doi.org/10.1038/s41467-021-26271-2

37. Andersson A, et al. HER2st. Spatial counts and pathologist-labelled regions in HER2-positive breast cancer, commit 85df741. GitHub. 2022. https://github.com/almaan/HER2st/tree/85df7411b987a7dec3feff9718b869a7a82091ec (accessed 18 December 2026).

38. Khatri P, Newton MA, Kendziorski C, Dinh HQ. Spatial Autocorrelation Aware Resampling Improves Cell-Cell Interaction Inference in Spatial Transcriptomics Data. bioRxiv [preprint]. 2026. https://doi.org/10.64898/2026.07.06.736800

39. Bracht SA, Rong J, Gier RA, DeMarshall M, Golden H, Dhakal D, et al. Mitochondrial clone tracing within spatially intact human tissues. bioRxiv [preprint]. 2025. https://doi.org/10.1101/2025.07.11.664452

40. Bracht S, Rong J, Gier R, DeMarshall M, Golden H, Dhakal D, et al. Mitochondrial clone tracing within spatially intact human tissues [spatial transcriptomics] (GSE309560). NCBI Gene Expression Omnibus [dataset]. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309560 (accessed 18 December 2026).

41. Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. PEtracer supplementary tables. Table S26, gene expression autocorrelation (PMC12766569, version 1). Science [supplement]. 2025. https://pmc-oa-opendata.s3.amazonaws.com/PMC12766569.1/NIHMS2114502-supplement-Supplementary_tables.xlsx (accessed 18 December 2026).

42. Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. PEtracer-2025. Tumour lineage and figure analysis, commit 3a8076a. GitHub. 2025. https://github.com/jweissmanlab/PEtracer-2025/tree/3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing (accessed 18 December 2026).

43. Weber LM, Saelens W, Cannoodt R, Soneson C, Hapfelmeier A, Gardner PP, et al. Essential guidelines for computational method benchmarking. Genome Biol. 2019. https://doi.org/10.1186/s13059-019-1738-8

44. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019. https://doi.org/10.1002/sim.8086
