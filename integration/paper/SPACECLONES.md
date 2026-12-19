# How shared location can mimic a lineage effect in spatial transcriptomics

## Abstract

### Background

Cells descended from a common ancestor often occupy the same part of a tumour. If gene expression varies across the tissue, a clone may therefore look unusual simply because of where it grew. We asked how often tests detect an apparent lineage effect under these conditions and whether spatial controls retain sensitivity to an added signal.

### Results

We assigned group labels to cells in real breast tumour sections without altering their measured expression. In each of 13 patients, we formed groups of 100 cells that were either close together or scattered across the section. We then asked whether each group had unusually high or low counts of three immune markers compared with 100 cells drawn at random. At a nominal 5% threshold, this test flagged 48.2% of compact groups and 4.4% of scattered groups. The paired difference was 43.8 percentage points (95% patient bootstrap interval 35.5 to 52.0). Most significant compact groups had fewer marker transcripts than expected.

We next moved the first 200 compact groups per patient to other locations on the same tissue map. Comparing each group with its relocated versions reduced the proportion flagged to 4.6% for rigid shifts and 4.5% for shifts with boundary reflection. When two groups had to move together and fit at the new location, only 51.6% of pairs could be tested. Even the more widely applicable single-group tests had limited sensitivity. With a cutoff learned from 4 other patients, rigid shifts flagged 4.7% of groups at baseline and 5.8% after a simulated 20% increase in marker counts.

### Conclusions

Location alone can produce an apparent lineage effect. Spatial controls reduced this risk, although many groups had few alternative locations and modest increases were difficult to detect. Observing the same lineage in different neighbourhoods would help distinguish inherited expression from local influences.

Keywords    Spatial transcriptomics, lineage tracing, tumour microenvironment, randomization inference, spatial dependence, pseudoreplication

## Background

When cells in a tumour clone share a distinctive expression pattern, how much of that pattern did they inherit? Consider a clone growing along the edge of an immune infiltrate. Its cells may share a regulatory programme inherited from their common ancestor. They may also respond similarly to signals from nearby immune cells, and some transcripts from those neighbours may be assigned to the clone. In breast cancer, genetically distinct clones can occupy territories with different cellular compositions [1, 2]. Distinguishing inheritance from local influences therefore requires an account of what expression would look like if the clone had grown elsewhere.

Spatial lineage tracing allows researchers to investigate this question by measuring ancestry and expression in the same tissue [3, 4, 5, 6]. One way to use these measurements is to compare a clone with groups of the same size sampled at random from the section. Each random group draws cells from many neighbourhoods, so local differences tend to average out. A compact clone may lie entirely inside or outside an immune-rich region. In either case its expression can look extreme compared with a reference that mixes the two environments.

Such a comparison can overstate the evidence for inheritance because it treats cells from different locations as interchangeable. Just as cells from one donor share a biological history [7, 8, 9], neighbouring cells share local exposures and potential errors in transcript assignment [10, 11]. Spatial models and methods that account for contamination address aspects of this dependence [12, 13]. The SOUR preprint goes further by modelling ancestry and position jointly and showing how one can be mistaken for the other [14]. For a particular clone, however, an investigator may want to know whether a group of the same shape would look unusual at other locations in the section.

Moving a group to other locations offers a direct way to make that comparison. In practice, some shapes fit in very few places, and moving cells at a tissue boundary can change the distances between them [15, 16]. Related constraints arise when testing expression around a perturbation site [17]. Here we examined expression inside the group itself. We kept each tissue map fixed, generated groups with known spatial rules and tested the same groups against different references. This design let us ask how often location alone produced a significant difference, which groups each method could test and whether the methods detected a change we deliberately introduced.

## Methods

### Study design and biological samples

We designed a negative control in which group membership could depend on location without causing any change in transcription. We began with the measured coordinates and transcript counts in each section. After defining the eligible cells, we used their positions and a random draw to assign group labels. We call these groups synthetic because we generated the labels. The cells retained their measured expression, their neighbours and any underlying biological relationships. This design lets us measure how often a test detects a difference in the absence of an imposed lineage effect. A significant result can still reflect genuine variation between regions.

Two earlier implementations of the SPACECLONES protocol motivated the choice of spatial controls. One reflected displaced cells at the boundaries of a rectangle around the tissue (implementation A). The other translated an entire group without reflection and checked whether it fitted at the new location (implementation B). To compare the implementations, we first checked which tissue sections, cells and measurements they shared. We then specified a common experiment before testing additional breast specimens. The earlier results were known when we wrote this internal protocol (Supplementary sections S1 and S7).

The primary experiment used one Xenium breast tumour section per patient from GSE311609 (GSM9509156–GSM9509172) [11, 18]. We took the first run for each patient, excluding technical repeats of patient B1. The first four accessions supplied the training set for choosing thresholds. We reserved the other thirteen patients for evaluation, so a threshold could be tested on patients who played no part in choosing it. Both sets came from the same study.

We used an expression criterion to define which cells could enter a group. After linking the count matrix to cell positions by barcode, we retained cells with at least one assigned EPCAM or KRT8 transcript. These markers are associated with epithelial cells [19], but a single transcript gives limited information about cell identity. We therefore checked the composition of the selected population in a separate biopsy with cell annotations.

To measure local variation within the eligible population, we summed the raw counts of CD4, CD8A and MS4A1 across each group. We selected these genes for their association with immune populations [20] and their availability across assays. None determined which eligible cells joined a group. We retained zero counts and required a nonconstant panel score, all three genes, known coordinates and at least 1000 eligible observations per section. The score measures transcripts assigned to the cells, irrespective of where those transcripts originated.

Additional tissues allowed us to examine how the assay and the choice of cells affected the comparison. Two serial breast sections from the Janesick study [21, 22] supplied the cell annotations. Other sections came from lung Xenium data [11, 18] with a dissociated reference [23], PEtracer mouse tumours [4, 24], bead arrays and Slide-tags [5, 25], CosMx [26, 27] and segmented intestinal cells from the BMKMANU S3000 assay [6, 28]. We retained the original eligibility rules for these descriptive comparisons. Section and assay characteristics are listed in Additional file 1.

### Constructing compact and scattered groups

We used two sampling rules to isolate the effect of occupying a small part of a section (Fig. 1). For a scattered group, we drew 100 eligible cells uniformly without replacement. For a compact group, we chose one eligible cell uniformly as the founder and let the group spread from cell to cell. Each cell could reach its six nearest eligible neighbours within three times the median nearest-neighbour distance. We assigned an independent exponential travel time of mean one to each directed link and kept the first 100 cells reached, including the founder.

To test whether preserving the arrangement of several groups matters, we grew a second compact group on the same section. We retried growth if it stopped short of 100 cells or if the second group overlapped the first, allowing up to 20 attempts per group. We refer to the resulting pair as a field. We scored only the first group so that moving both groups together changed the possible comparison locations while keeping the measured outcome fixed.

![Figure 1](../figures/Fig1.png)

Figure 1. Sampling the same tissue in four ways. The grey background shows the mean immune-marker count per eligible cell in 60 μm bins, with shading capped at one transcript. Coloured symbols increase in area with group membership. A, cells sampled across the section. B, two disjoint groups grown from separate founders. C, cells selected using the outline of an annotated mouse tumour region. D, the pair in B after a common shift. Each panel shows the first successful example on the first Janesick section. Scale bars, 1 mm.

### Testing for unusually high or low marker counts

For each group we asked how often a reference group of the same size had a marker total at least as extreme. If L of B reference totals were at or below the observed value and U were at or above it, the two-sided probability was P = min{1, 2[1 + min(L, U)]/(B + 1)}. We counted a group as significant at P ≤ 0.05 and refer to the fraction of significant groups as the rejection rate. Counting ties in both tails makes this test conservative when observed and reference groups are exchangeable [29, 30]. Supplementary section S2 describes the checks on ties, expression scale and alternative statistics.

The primary comparison used the same unrestricted reference for compact and scattered groups. We generated 1000 groups of each kind in each training and evaluation section and compared each batch of 200 with a fresh set of 999 uniform draws. We calculated the percentage of compact groups that gave significant results and subtracted the corresponding percentage for scattered groups in the same patient. This difference estimates how sampling geometry affects the test when the labels themselves have no effect on expression.

### Comparing alternative locations

We compared spatial controls on the first 200 compact fields per patient, using 199 reference draws per test. We chose this smaller design after timing the placement algorithms before scoring expression. We reran unrestricted sampling (N0) at the same resolution to provide a baseline. As a check on calibration, we also drew fresh fields by repeating the exact growth, overlap and retry rules used for the targets (Oracle). A simpler control grew the focal group alone (Regrow). These controls rely on knowing how the synthetic groups were generated.

The two single-group methods instead used the observed shape to define possible locations. Both placed its centroid at a uniformly chosen eligible cell, using the same sequence of candidate locations. Rigid kept the orientation and shape fixed before matching the translated positions to nearby cells. Reflect folded positions back at the sides of the rectangle enclosing the eligible cells. It then assigned each position to the closest unused cell even when the rectangle contained gaps in the tissue.

The whole-field method (Field) applied the same displacement and reflection to both groups. We assigned the first group before the second and prohibited reuse of cells across groups. A proposed move had to satisfy distance limits for both groups (Supplementary section S2). Each method had up to 6000 proposals to obtain its 199 references. We defined coverage as the fraction of planned targets with a complete test. An unsuccessful target reduced coverage and contributed no P value. We report rejection both among the targets available to each method and on the subset all methods could test.

### Measuring sensitivity at comparable baseline error

We tested sensitivity by adding molecules to the first group in each field. For each cell and marker, we drew an independent Poisson increment with mean equal to a specified fraction of the average count in that cell and its six nearest neighbours. The primary fraction was 20%, with 5%, 10% and 40% as additional doses. Every method received the same increments. A reference group that contained a modified cell inherited its added counts. We kept library sizes and matching variables fixed at their original values.

We defined detection as the proportion of groups giving a significant result after the addition. This proportion includes groups that were already significant. We therefore counted which groups gained or lost significance and compared detection at three thresholds. The first used the nominal cutoff of 0.05. The second matched baseline rejection to 5% separately in each evaluation patient. The third used a threshold estimated from the training patients and applied unchanged to the evaluation patients. Only the third comparison tested how a fitted threshold transferred to other patients (Supplementary section S5).

### Uncertainty and calibration criteria

The patient was the independent unit for the breast benchmark. We averaged outcomes within sections and then within patients, giving each contributing patient equal weight. We estimated percentile intervals from 10000 paired bootstrap samples of patients, keeping all observations from a patient together. We withheld patient intervals for fewer than three contributors. To assess simulation noise separately, we used variation across the five batches of groups within each patient.

We specified separate criteria for reducing rejection and bringing it close to 5%. For each of Rigid, Reflect and Field, we compared rejection with N0 on identical targets using a two-sided sign test of patient differences, excluding ties and adjusting the three P values by the Holm method [31]. To assess calibration we used simultaneous 95% intervals for mean rejection with Bonferroni-adjusted bootstrap percentiles. Each method had to place its entire interval within 3–7% and test at least 90% of planned targets in every evaluation patient. Our joint criterion required all three methods to pass. We retained 2–10% as a descriptive range only.

### Testing the choice of experimental unit

We used four mouse tumour sections from Perturb-map to examine what happens when investigators assign labels to regions but test individual measurement spots [32, 33, 34]. We divided 13 regions carrying the same general annotation in the Kras and Trp53 (KP) tumour model into sets of four and nine in every possible way. For each division, we compared spot ranks stratified by section [35, 36], region means by a Welch test and normalized region totals by regression with section intercepts. For each test we recorded the fraction of genes with P < 0.05 and, separately, the number passing Benjamini–Hochberg correction at 5% within that division [37].

To assess how far these comparisons could support biological interpretation, we examined two contrasts with named annotations. We compared stromal expression between Tgfbr2 and generic KP regions within mice, and immune-marker counts between pathologist-defined immune infiltrate and invasive carcinoma in HER2ST breast sections [38, 39]. We evaluated all sign changes of the paired differences across informative animals or patients. Supplementary sections S4 and S6 describe the different panels and eligibility rules for these contrasts.

### Computational provenance and AI assistance

We derived separate random streams from the seed 20261218 and task identifiers using SHA-256. We recorded the main design before examining the new expression outcomes and documented later exploratory analyses separately. AI systems designed and implemented the experiments, ran the analyses, checked references, generated figures from numerical results and drafted and revised the manuscript. The internal reviews also used AI. Independent human scientific review remains outstanding.

## Results

### A common experiment was needed to compare spatial controls

The two earlier studies agreed that compact groups often had unusual expression, but they reached different conclusions about the value of moving those groups. Implementation A found no method that met its criteria across the full set of conditions. Implementation B judged rigid shifts approximately calibrated in its pooled comparisons. To determine whether the movement rule explained this difference, we first looked for measurements that both studies had analysed in the same way.

The overlap proved too limited for a direct comparison. The studies analysed 33 and 15 sections, including 8 shared acquisitions, for a total of 40 distinct acquisitions. The eligible cells matched in only 3 shared sections. Two of those sections contributed marker sums to both studies, but they came from the same Janesick biopsy and the studies used different gene lists. Even on this shared material, the estimates reflected different choices of what to measure (Fig. 2c and Supplementary section S1).

We therefore constructed a common benchmark using 1388308 eligible observations across 31 sections and 6 assay classes (Table 1). Across all sampling rules, including transfers of measured shapes, we generated 47534 groups or pairs in 49200 attempts. All planned compact and scattered groups in the primary breast experiment could be generated. We could thus compare the two sampling rules in every evaluation patient before asking which groups could be moved.

Table 1. Tissue sections and biological sources in the sampling experiment

| Sample | Sections | Eligible | Donors | Use |
| --- | --- | --- | --- | --- |
| Breast training | 4 | 137061 | 4 | Thresholds |
| Breast evaluation | 13 | 875417 | 13 | Primary test |
| Other sections | 14 | 375830 | 11 | Sensitivity |
| Total | 31 | 1388308 | 28 | All assays |

Eligible observations are cells, nuclei or beads, depending on the assay. The donor column counts identifiable individuals. The 2 sections of uncertain origin contributed only to descriptive comparisons. These totals exclude tissue used solely to supply group outlines or to evaluate regional contrasts.

### Neighbouring cells varied together, widening the range of group totals

The clearest illustration of the effect of spatial sampling came from patient B1. Groups of 100 neighbouring cells averaged 63.8 marker transcripts and scattered groups averaged 62.9. Despite these similar means, the totals varied far more among compact groups. Their variance was 19.96 times the variance expected under uniform sampling. For scattered groups the ratio was 1.00. As a result, the uniform reference classified 643 of 1000 compact groups as unusual, compared with 37 of 1000 scattered groups.

Compact groups were more likely than scattered groups to give significant results in all 13 evaluation patients (Fig. 2a). Of 13000 groups of each kind, 6269 compact groups (48.2%) and 574 scattered groups (4.4%) gave significant results. The mean paired difference was 43.8 percentage points (95% bootstrap interval 35.5 to 52.0). When we omitted one patient at a time, the estimates ranged from 42.3 to 45.6 points. The effect was less consistent in the other tissues, including sections where both rates were close to zero (Fig. 2b).

![Figure 2](../figures/Fig2.png)

Figure 2. Compact groups more often had unusual marker totals in the breast cohort. A, each line joins the two rejection rates for one evaluation patient, ordered by their difference. B, each line represents a section from the additional tissues. The first three rows are bead arrays. S2 denotes the Janesick biopsy. C, the earlier studies used different gene panels, group definitions and denominators. A and B on the horizontal axis identify the implementations described in Methods. Dashed lines mark 5%.

Most significant compact groups had fewer marker transcripts than the section-wide reference predicted. Deficits accounted for 4541 significant results (72.4%), compared with 1728 excesses. A deficit can arise when a group falls entirely in an area with low marker counts. Such local sampling was common. On average, 84.8% of nearest-neighbour links from compact groups stayed inside the group. Across patients, the variance of marker totals relative to uniform sampling averaged 8.63 for compact groups and 1.01 for scattered groups. One possible explanation was that some areas yielded fewer transcripts of every kind.

### Transcript abundance and cell composition shaped the apparent differences

The effect of sampling nearby cells extended beyond the three immune markers (Fig. 3a). For the individual markers the gap in rejection was 38.8 percentage points for CD4, 15.9 for CD8A and 4.2 for MS4A1. For the total number of measured transcripts across all genes it reached 54.0 points. Yet expressing each cell’s marker count as a fraction of its total count reduced the original 43.8-point gap only to 40.2 points. Differences in measurement depth alone therefore seemed unlikely to explain the result.

To separate the contribution of transcript abundance from that of local marker distribution, we shuffled marker scores among cells with similar total counts in each section. This preserved broad differences in measurement depth while disrupting the spatial arrangement of the marker scores. The gap fell to 4.1 percentage points. Simply matching the reference cells by depth and by which epithelial markers were detected still left 41.1% of compact groups significant. Together these checks point to spatial variation in the marker counts beyond what these broad categories capture.

Cell annotations from the separate Janesick biopsy revealed one way in which that variation could arise. In its two serial sections, the EPCAM or KRT8 rule retained 98.9% and 99.2% of cells annotated as malignant. Yet cells outside that annotation accounted for 88.7% and 90.0% of all immune-marker transcripts among the selected cells. Cells annotated as immune contributed 36.5% and 33.8%, respectively. Thus a rule that retained nearly all malignant cells also admitted other cells carrying most of the measured signal.

Changing the eligible population in this biopsy changed the outcome of the test (Fig. 3b,c). Among annotated malignant cells, 28.0% and 33.0% of compact groups were significant. The corresponding rates were 63.5% and 74.0% under the expression rule and 73.5% and 72.0% across all cells. Counting only transcripts overlapping nuclei in the malignant set lowered the rates to 21.5% and 22.5%. This restriction also removes cytoplasmic transcripts and reduces depth, so the change cannot tell us how many molecules were assigned to the wrong cell.

![Figure 3](../figures/Fig3.png)

Figure 3. Cell selection and counting rules change the frequency of significant results. A, mean rejection and 95% patient bootstrap intervals in the evaluation cohort. Fraction divides each cell’s marker count by its library size. Shuffled redistributes scores within depth deciles. B, compact groups drawn from malignant cells, cells selected by EPCAM or KRT8, or all cells in the Janesick biopsy. C, comparison of whole-cell and nuclear counts among annotated malignant cells. Colours in B and C distinguish the two sections of this biopsy.

### Moving a single group brought mean rejection close to 5%

If neighbouring cells tend to have similar counts, other compact groups might provide a more informative comparison. We tested this possibility by keeping each target group fixed and varying how we sampled its reference groups. For the first 200 compact groups in each evaluation patient (2600 in total), unrestricted sampling gave 47.9% significant results with 199 reference draws per test. When the reference groups grew by the same rules as the targets, this proportion fell to 4.1%. Knowing the growth process therefore provided a benchmark for methods that could use only the observed shape (Fig. 4).

Both single-group methods approached this benchmark and could test every target. Mean rejection was 4.58% for rigid translation (simultaneous 95% interval 3.65–5.73%) and 4.50% for reflection (3.50–5.42%). Both intervals lay within the prespecified 3–7% range. The individual patient estimates fell inside that range for 10 patients with Rigid and 11 with Reflect. The two procedures thus performed similarly on identical targets, despite the different assessments in the earlier studies.

### Requiring both groups to fit excluded entire patients

A more restrictive comparison required the second group to move with the first. Only 1342 of 2600 pairs (51.6%) could be moved often enough to complete the test. Only 3 patients reached the required 90% coverage, and in 3 others Field could not complete a single test. Among the 10 patients with any results, mean rejection was 6.7% (simultaneous 95% interval 4.97–8.97%) and reached 13.0% in one patient. The upper confidence limit exceeded 7%. Field therefore failed both criteria, and the three methods did not jointly qualify.

![Figure 4](../figures/Fig4.png)

Figure 4. Patient averages conceal differences in how often a test is possible. A, entries show the percentage of significant results among completed tests for each evaluation patient. An asterisk indicates coverage below 90%. A dash indicates that no test was possible. B, the percentage of the 200 planned pairs per patient for which Field obtained all 199 references. The dotted line marks the coverage requirement. Each other method shown completed all tests.

Did Field exclude the pairs most likely to appear unusual under unrestricted sampling? When we counted each pair once, unrestricted sampling flagged 49.9% of the testable pairs and 45.8% of the excluded pairs. The pairs that Field retained were therefore slightly more likely to be significant. Giving patients equal weight, as in the main analysis, brought the unrestricted rate on the retained pairs to 52.6%. All three shifts reduced rejection relative to unrestricted sampling on their respective sets of testable groups (largest Holm-adjusted P = 0.0020, Table S4). This consistent reduction alone could not establish calibration.

To see why Field lost so many pairs, we separated the act of moving two groups together from the requirement that both fit. In 780 follow-up pairs, moving both groups without distance limits reproduced every result from Reflect because we assigned cells to the focal group before placing the second group. Applying the distance limits to the focal group alone left 726 pairs testable. Applying them to both groups left 407. Among those same pairs, mean rejection was 4.16% without limits, 7.48% with limits on the first group and 6.94% with limits on both. The distance rule thus selected both the pairs we could test and the locations we could use as controls.

### Adding marker transcripts erased some apparent differences

Adding transcripts to a group with unusually low counts can bring its total closer to the section average. To understand how often this happened, we traced each group through the experiment with a simulated 20% increase based on local marker abundance. The mean realised increase was 19.2% across patients. The simulation added an average of 10.1 molecules per group and added none to 117 groups. The effect of these additions depended on where each group started in the reference distribution.

Under unrestricted sampling, 202 groups lost significance because an initial deficit became less extreme, while 130 groups acquired a significant excess. Consequently, the percentage of significant groups fell from 47.9% to 45.1% after the addition (Fig. 5a). Rigid shifts showed the opposite pattern. They identified 53 newly significant groups and lost 22 of the initial 119, leaving 150 significant groups after the addition. Thus a high proportion of significant tests after an increase can reflect a high starting rate. To compare sensitivity fairly, we needed to account for that starting rate.

### At comparable error rates, the added signal was difficult to detect

We first matched the methods at 5% baseline rejection within each patient. With this adjustment, the 20% addition yielded 6.0% detection for Rigid and 5.5% for Reflect. Even the reference that reproduced the growth process reached only 6.4%. The limited increase above baseline therefore persisted when the correct sampling process was known (Table 2).

Table 2. Detection of a simulated 20% increase under three threshold rules

| Reference | Tested | Before | After | Matched | Transfer 0% | Transfer +20% |
| --- | --- | --- | --- | --- | --- | --- |
| N0 | 2600 | 47.9 | 45.1 | 4.9 | 4.5 | 4.3 |
| N0z | 2600 | 43.8 | 42.4 | 7.9 | 3.5 | 5.8 |
| Regrow | 2600 | 4.4 | 5.8 | 6.3 | 7.9 | 9.1 |
| Oracle | 2600 | 4.1 | 5.6 | 6.4 | 6.0 | 7.4 |
| Rigid | 2600 | 4.6 | 5.8 | 6.0 | 4.7 | 5.8 |
| Reflect | 2600 | 4.5 | 5.3 | 5.5 | 4.9 | 5.6 |
| Field | 1342 | 6.7 | 10.0 | 7.7 | 11.4 | 13.5 |

Tested gives the number of groups with complete results. All other columns are percentages averaged over patients with results. Before and After use the nominal 0.05 cutoff. Matched shows detection at 5% baseline rejection within each patient. The two Transfer columns apply a threshold learned from other patients to baseline and modified counts, respectively. Table S3 restricts all methods to the same groups. N0z uses a normal approximation to unrestricted sampling.

Matching the error rate within a patient requires knowing that patient’s baseline. To ask how the same methods would perform without that information, we learned thresholds from the four training patients (Fig. 5b). In the evaluation patients, Rigid gave 4.7% baseline rejection (95% interval 3.9–5.6%) and 5.8% detection (4.9–6.9%). Reflect gave 4.9% (4.0–5.7%) and 5.6% (4.4–6.7%), respectively. These intervals describe variation among evaluation patients with the training set held fixed.

For Field, the shortage of feasible locations also limited training. Only 2 patients contributed usable pairs, with 1 pair from one and 187 from the other. Equal patient weighting gave a single pair half the influence on the threshold. In the evaluation patients that threshold produced 13.5% detection, but it already flagged 11.4% of groups before any counts were added. The higher detection rate therefore came with a higher baseline error rate.

![Figure 5](../figures/Fig5.png)

Figure 5. Detection depends on how baseline rejection is controlled. A and B, open circles show rejection before adding transcripts and diamonds show rejection afterwards. A uses the nominal cutoff. B transfers a threshold from the training patients. Both panels include all groups testable by the indicated method. C, mean detection when the baseline rate is matched within each evaluation patient on groups testable by all methods. The diagonal marks equal baseline and post-addition rates. The three panels have different horizontal scales.

### The unit of replication changed which genes appeared to differ

The breast experiment showed how sampling a neighbourhood can make a group appear unusual. The mouse sections allowed us to ask a related question. If a label applies to a whole region, how much evidence for a difference comes from measuring many spots in that region? Perturb-map supplied 4 sections from 3 mice, with 540–724 eligible tumour spots per section. This fell below the original threshold of 1000, so we used the sections for a separate analysis of replication.

We began with regions carrying the same general KP annotation and assigned arbitrary labels to sets of four and nine regions. Across 715 ways of dividing these regions, a test that ranked spots within sections identified an average of 24.98% of 10310 genes as significant. Comparing the same groups using one mean per region reduced that fraction to 5.05%. After correction for multiple testing, the median number of discoveries per division fell from 1107 to 0 (Fig. 6a,b). Every division reused the same animals and the same tissue.

The discrepancy largely disappeared when we shuffled spots among regions within each section. With this local structure disrupted, the stratified spot test identified 5.1% of genes. The original annotation procedure had used expression itself to define regions, so we also constructed patches of matching size without consulting the marker counts. The fraction was 12.2% when we placed patches within the original KP areas and 32.3% when we allowed placement across annotated tissue (Fig. 6c). Restricting placement to the original areas retained some of the original selection, while expanding it also changed the cell populations available for sampling.

Would sampling more groups help if the total number of cells stayed fixed? A separate simulation in study B distributed 2000 cells per arm in each of 6 human Xenium sections. After a 20% increase, a Welch test on group means detected a difference in 22.2% of gene tests with 20 groups of 100 cells and 12.0% with five groups of 400. Baseline rates were 4.5% and 3.9%, respectively (Fig. 6d). Sampling more disjoint groups improved detection in these sections without increasing the number of independent donors.

![Figure 6](../figures/Fig6.png)

Figure 6. Testing spots and testing regions give different answers on the same tissue. A and B, cumulative fractions of the 715 divisions of KP regions at or below each fraction of significant genes or number of discoveries. The horizontal scale in B becomes logarithmic above one discovery. The model with section effects could estimate 714 divisions. C, annotated regions, shuffled spots and patches placed within KP areas (1) or across annotated tissue (2). D, mean percentage of significant gene tests across sections, with 2000 cells per arm per section allocated to either 20 or five groups. Reference lines mark 5% in A and C.

### Few animals contributed independent evidence for a stromal response

The mouse data illustrate why even well-defined regional contrasts require independent animals. In the 2 mice with Tgfbr2 and generic KP regions in the same section, stromal scores were higher in Tgfbr2 regions by 1.21 and 1.59 log units. The mean paired difference was 1.40. With only two independent differences, even complete agreement in direction gave a two-sided sign-flip P value of 0.50. Collecting more spots in those sections would leave this limit unchanged.

An independent set of pathology annotations allowed us to return to the immune markers in breast tissue. In HER2ST, immune infiltrates had higher marker counts than invasive carcinoma in 4 of 5 informative patients. The mean difference was 2.33 transcripts per 10000 molecules (two-sided P = 0.125). The evidence for regional enrichment was inconclusive. In both examples, the absence of an independently established lineage effect limited what we could learn about biological sensitivity.

## Discussion

A group of neighbouring cells can look transcriptionally unusual even when its label has no influence on the expression of any cell. In the breast sections, the reason was apparent in the distribution of marker counts. Scattered samples repeatedly mixed neighbourhoods with high and low counts, so their totals clustered around the section average. Compact samples varied much more from place to place. A test calibrated to the narrow distribution of scattered totals consequently identified many ordinary neighbourhoods as exceptional.

The direction of these differences matters for biological interpretation. An investigator looking for an immune-rich clone might anticipate an excess of immune markers. Most significant groups in our experiment showed a deficit. A compact group can miss an immune-rich area entirely, even when that area contributes substantially to the section average. Such a deficit might motivate a hypothesis about immune exclusion, but the same observation arose here from the choice of cells used for comparison. An experiment that adds marker transcripts to these groups can even remove the initial evidence for a difference.

### What a spatial control can establish

Rigid and reflected shifts gave similar mean rejection rates when we tested them on identical groups. Why, then, had the earlier studies reached different conclusions? The two studies used different gene panels, tolerated different numbers of failed moves and judged success across different combinations of tissues and shapes. One study also compared detection after matching baseline error. Within that study, changing the error criterion alone reversed the ordering of two methods. A recommendation therefore depends on which targets enter the comparison and how error is measured.

The whole-field experiment shows why the set of testable targets deserves biological scrutiny. A location may be suitable for one group but unsuitable for a second group that has to move with it. As the number of allowable moves shrinks, the reference increasingly represents a restricted part of the tissue. Some patients disappear from the analysis altogether. A low rejection rate among the remaining groups gives little guidance about a clone in a patient for whom too few moves were possible to complete a test.

Even a reference that exactly reproduced the simulated growth process detected few of the imposed increases. The added counts depended on local abundance, so a group in a marker-poor neighbourhood could receive very few additional molecules. The two-sided test also counted deficits that persisted after the increase. These features limit what this experiment can say about power for other responses. A coordinated change across many abundant genes or a change in the proportion of cells expressing a marker would require its own sensitivity analysis.

### Implications for experimental design

The biological question determines which comparison is informative. If the aim is to describe a clone’s neighbourhood, the difference between that neighbourhood and the rest of the tumour may itself be of interest. If the aim is to attribute a transcriptional state to ancestry, the comparison must allow location and ancestry to vary separately. Spatial mixed models, resampling methods and joint models of lineage and position offer complementary ways to use such variation [12, 13, 40, 14]. Where a single lineage occupies a unique niche, the data provide little direct evidence about how that lineage would behave elsewhere.

A study designed to distinguish ancestry from place should therefore seek overlap between lineages and tissue compartments. Observing several independently barcoded lineages within each compartment allows comparisons at similar locations. Finding members of the same lineage in different compartments then permits a complementary comparison across environments. For an assigned perturbation, repeating the intervention in independent animals with matched controls serves a related purpose. Each design makes clear which observations supply independent evidence and where a comparison is missing.

Investigators can evaluate a spatial control before interpreting a lineage contrast. On each representative tissue map, they can generate compact and scattered groups under plausible growth rules and record how often the proposed test rejects in the absence of an imposed effect. They can then add a biologically relevant change and count which groups gain or lose significance. Reporting these results alongside the number of feasible locations and patients with no complete tests lets readers judge both sensitivity and the population to which the comparison applies.

### Limits of inference

The main estimates describe a particular breast assay, a permissive epithelial marker rule and a three-gene score. The annotated biopsy showed that cells outside the malignant population can supply much of this score. We could not determine the corresponding proportions in the evaluation patients or separate genuine transcription, local cell composition and errors in molecule assignment. The less consistent results in other tissues further limit extrapolation of the breast estimates to other assays.

The simulated groups also represent a limited range of growth patterns. The graph describes how nearby cells enter a group, and a rectangle approximates a tissue boundary that may contain holes or disconnected islands. Two groups are the simplest case in which a shared movement can constrain their relative positions. Larger fields and growth restricted to anatomical compartments may behave differently. Thresholds learned from four patients in the same study leave transfer to another laboratory unresolved.

The rejection rates in this benchmark cannot tell us what fraction of published lineage associations are false. We reproduced the published spatial coefficients in PEtracer after matching the source population, yet the published values themselves failed the ranking check in our original protocol (Supplementary section S6). Without that check and a validated correction for the relevant biological setting, we cannot estimate how many reported lineage associations would change.

## Conclusions

A clone samples a location as well as a lineage. In the breast tissue benchmark, moving individual groups to alternative locations brought average rejection close to 5%, but modest changes in expression remained difficult to detect. Requiring two groups to move together also excluded many potential comparisons. The strongest evidence for inheritance will come from studies in which different lineages share neighbourhoods and individual lineages span more than one environment.

## List of abbreviations

BH, Benjamini–Hochberg. KP, Kras and Trp53 mouse lung tumour model. N0, unrestricted sampling. N0z, normal approximation to unrestricted sampling. ROC, receiver operating characteristic. S2, Janesick breast biopsy series. WPRE, woodchuck hepatitis virus posttranscriptional regulatory element.

## Declarations

### Ethics approval and consent to participate

This secondary analysis used publicly available processed data. The original studies describe the oversight of sample collection. The present analysis involved no recruitment, animal procedures or collection of identifying information. We make no claim of a separate institutional determination for this secondary use.

### Consent for publication

The article contains no personally identifying information or individual clinical images.

### Availability of data and materials

The original providers host the expression data. Additional file 1 lists accessions, source links, checksums and instructions for reconstructing the benchmark. The companion repository contains the analysis code, aggregate results, figure sources and numerical evidence ledger. Anyone redistributing these materials should first check the terms of the individual data and software providers.

### Competing interests

The investigators responsible for a submission must declare any competing interests. This anonymous version makes no declaration on their behalf.

### Funding

Funding sources and sponsor roles remain to be confirmed by the responsible investigators.

### Authors’ contributions

This anonymous version attributes no individual contributions. The responsible investigators must establish authorship and contributions before submission.

### Acknowledgements and AI disclosure

We thank the investigators who made the source data and analysis resources available. AI assistance covered study design, programming, statistical analysis, figure production, drafting, revision and internal review. The analysis and interpretation await independent scientific evaluation.

## Additional material

Additional file 1 (ZIP). Numerical evidence and reproduction guide. The archive contains the source tables in CSV format, the data underlying each figure, a ledger linking reported numbers to individual rows, and instructions for reconstructing the analyses. The supplementary methods and results follow below.

## Supplementary methods and results

### S1. Why the earlier studies assessed spatial correction differently

We traced 602 entries in the two earlier studies to their source files or manuscript text and reconstructed 40 reported estimates and counts. We kept each study’s original denominators so that differences in the underlying experiments would remain visible. Table S1 shows why the unit of measurement matters even before comparing spatial corrections. A sum of markers from a neighbouring cell type and an individual gene from that panel can give very different rejection rates on the same assay.

Table S1. Rejection rates for marker sums and individual genes in the earlier studies

| Study | Assay | Significant | Tests | Sum (%) | Gene (%) |
| --- | --- | --- | --- | --- | --- |
| A | MERFISH | 1991 | 10800 | 18.4 | 8.7 |
| A | Slide-tags | 544 | 1046 | 52.0 | 0.9 |
| A | Xenium | 1298 | 4320 | 30.0 | 14.8 |
| B | Visium | 197 | 600 | 32.8 | 7.8 |
| B | Xenium | 190 | 800 | 23.8 | 8.8 |
| B | bead array | 78 | 800 | 9.8 | 4.8 |

Significant and Tests count comparisons of one group with one marker sum. Gene uses the separate denominators for individual genes in audit/reconciliation.csv in Additional file 1. In A, the MERFISH sections shared one mouse and the Slide-tags sections shared another. A included lung tissue in the Xenium summary. B used two breast sections and included SUMMIT in the bead-array comparison [41, 42]. The percentages retain the original weighting.

The studies differed in how they reproduced the shape of a group. A transferred an exact number of cells using physical coordinates. B scaled a template to the local spacing of the recipient tissue and transferred every point. The 13 annotated templates in its larger class, labelled 100, actually contained 50–148 spots. Consequently, matching groups by the nominal size alone would have left systematic differences in the number of observations contributing to each score.

The score and the definition of an extreme result differed as well. A formed marker sums from the released counts and chose a test by section. B used absolute deviations of transformed scores. The marker lists and definitions of neighbouring cell types also differed. To isolate the consequences of the statistical choices, we applied both tail rules to the same newly generated groups in the Janesick biopsy.

With 999 uniform reference draws, testing the absolute distance of the raw marker sum from its expectation flagged 17.0% and 26.5% of compact groups in the two sections. Doubling the smaller inclusive tail probability on the same raw scores gave 27.0% and 31.5%. Keeping the absolute-deviation rule but applying log1p to the depth-scaled sum gave 18.0% and 30.5%. Thus changing the tail rule alone could move the estimate within a section. These comparisons cannot apportion the original discrepancy among the many choices that differed simultaneously.

The studies also used different standards for judging a correction. A required a complete set of comparisons across assays and departures from the assumed growth process. Its reflected method completed 17 of 30 settings. Of the completed settings, 5 fell within the 3–7% range and 4 fell below 2%. B allowed the rigid method to proceed with fewer reference draws and judged pooled rates of 2.67–5.39% approximately calibrated. Neither method moved multiple groups together as envisaged in the original protocol.

The choice of which groups to retain changed the comparison even within A. On the 18377 groups testable by both reflected and unrestricted sampling, baseline rejection was 2.4% and 6.2%, respectively. Restricting the comparison to 1602 groups testable by all five methods changed those rates to 1.9% and 16.5%. The change in the unrestricted rate shows how deleting incomplete cases can change the reference against which a correction is judged.

Comparing sensitivity introduced a further difference in denominators. In A, the paired baseline rates used 120538935 tests on genes passing the original filters. After counts were added, the corresponding percentages were 6.7% and 16.2%, based on 918850 tests of 50 sampled genes classified as intrinsic to the target cells. Subtracting these percentages from the baseline rates would combine a change in expression with a change in the genes tested.

In B, matching the error rate reversed the apparent ranking of two methods. In its growth simulation with a 20% increase, rigid relocation detected 22.4% of cases and the normal approximation to unrestricted sampling detected 34.4% at nominal thresholds. The corresponding baseline rates were 3.3% and 16.2%. When B compared them at the same empirical error rate, detection was 25.2% and 16.7%, respectively. In a separate template experiment, the nominal denominator included failed rigid tests as negative results, whereas the empirical curve omitted missing probabilities. The archive retains summary rates and a coarse curve but lacks the group memberships and individual probabilities required for a paired reconstruction. This is why the main experiment used newly generated groups.

### S2. How the reference groups were constructed and scored

We measured distances in units of the median distance from each eligible cell to its nearest eligible neighbour in that section. For Rigid, we checked the distance from each translated position to the closest eligible cell before allocating cells uniquely. We discarded a translation if more than 10% of positions were farther than two units from any eligible cell. For an accepted proposal, we allocated cells in order of increasing initial distance, always choosing the nearest unused cell. The distance at final assignment could therefore exceed the distance used for screening.

For Reflect and Field, we set the lower coordinate bound to zero and folded each coordinate x into its interval of width w using w − |(x mod 2w) − w|. We allocated cells in group membership order, using row index to break equal-distance ties. Field checked the distances after unique assignment. It rejected a proposed shift if any distance exceeded six units or if more than 10% exceeded two units in either group. For every method, a spatial grid bounded the search for the nearest unused cell. We recorded collisions, displacements, changes in radius and spacing, overlap and contacts between groups.

The reference draws for the correction experiment differed in how they could be reused. For N0, Regrow and Oracle we generated separate sets of 199 reference groups per section and scenario and used each set across the corresponding targets. N0z used the N0 draws to estimate the root mean square deviation from the expected uniform total and evaluated a two-sided normal tail. The relocation methods instead used a separate set of proposals for each observed shape. They shared candidate locations for that shape but could accept different subsets. An additional version of Rigid allowed the historical minimum of 99 draws. It gave the same primary results because every focal group received all 199 draws.

Exploratory controls asked whether orientation or proximity to a particular cell changed the comparison. One control rotated the group by a uniform random angle before translation and checked the proportion of distant assignments. Another paired each cell with an unused control, favouring similar depth deciles and then proximity among up to 300 neighbours within 20 distance units. Independent fair coin flips exchanged members of each pair. The latter test assumes that either member of a pair could have been selected. We used the first 60 targets in each Janesick section and in training patient B17 and evaluation patient B2 for these controls.

Ties were a potential source of conservative tests because several groups could have the same total count. Assigning the observed total a uniformly random rank among tied totals gave 49.5% rejection for compact groups and 5.0% for scattered groups. The large gap therefore persisted when ties were resolved at random. The Monte Carlo standard error of the original paired difference across patients was 0.46 percentage points. Additional file 1 also reports a tie-corrected normal approximation to the Wilcoxon rank sum.

We varied the score to assess how library size and cell identity influenced the results. For the fraction score, we divided the marker count in each cell by its total transcript count and summed these fractions over the group. The log score summed log1p counts after scaling each marker to the median positive library size. We used CLDN4 as an epithelial comparator where available and otherwise used EPCAM, which also entered the eligibility rule. For the shuffle control, we grouped cells by section, recorded cell type and depth decile, then permuted marker scores once within each stratum. The new breast sections lacked an independent type annotation, so only depth constrained this shuffle. In the Janesick sections the nuclear score counted transcripts overlapping nuclei at quality score ≥20.

### S3. When a group could be placed or moved

Failure to generate a target and failure to move an existing target have different consequences. The former changes the set of groups that enter the experiment. To track these losses, we recorded every attempt and hashed the sorted cell indices in each successful group. Table S2 includes requests for which no template of the required size existed. We retained these in the planned totals, even though no expression comparison was possible.

For the shape transfers, we chose the smallest clade meeting the requested size in each of two PEtracer mice and the two smallest suitable Perturb-map annotations. We sampled the requested number of points, centred them in units of the original tissue spacing, rotated the outline and tried up to 200 recipient locations. A placement failed if more than 10% of assignments exceeded two recipient distance units. Other tests moved a quarter of the group to unused sites within ten units or exchanged 10% of boundary members for unused neighbouring sites. The additional tissue comparisons generally used 200 targets and 199 reference draws per condition.

Table S2. Target groups that could not be generated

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

M2 and M3 identify source mice. KP0 and KP1 identify annotated outlines. Template size means no outline of sufficient size was available. Template fit means none of the proposed locations met the distance limit. Component and joint fit indicate incomplete growth of the first or second group. No neighbours indicates insufficient replacements.

Even a successfully generated pair could be difficult to move. Across the evaluation sections Field proposed 10742833 displacements. The first recorded reason for failure was an individual distance above six units for 2654965 proposals and too many distances above two units for 7759136. The 328732 accepted moves include those from pairs that never accumulated enough moves for a complete test. Among pairs with complete tests, Field and Reflect disagreed on 72 significance decisions.

The advantage of sharing a displacement was greater preservation of the spacing between groups. Without a distance filter, a shared displacement changed the distance between group centres by an average of 19.5% in absolute relative terms. Independent displacements changed it by 108.9%. The independent moves also permitted groups to overlap, which occurred in 1.0% of proposed fields. Because both the displacement and overlap rules changed, we cannot attribute the entire difference to the shared displacement.

We tested sensitivity to the location of the founding cells by restricting them to the half of eligible sites nearest a rectangular boundary. Under this rule, unrestricted sampling gave 45.1% rejection, compared with 5.7% for Rigid and 5.4% for Reflect. Repeating the altered growth process for the references gave 4.3%. This exploratory restriction probes a change in spatial sampling. A rectangular boundary need not coincide with a biological margin.

### S4. How section, region and animal labels constrain the comparison

The four GSE193460 sections represented mouse 4 twice and mice 5 and 7 once. We retained whole nonperipheral tumour annotations spanning at least ten spots. Some generic KP annotations extended across disconnected areas. The original analysis used k-means clustering, detection of WPRE and Leiden clustering before assigning phenotypes. Protein barcode imaging on adjacent sections informed those assignments [32, 34]. We could therefore recover the annotated regions, but we could not independently verify every spot’s genotype or establish that each annotation corresponded to a distinct lesion.

We tested genes detected in at least 10% of generic KP spots in every section. For the spot ranks and region means, we rescaled counts to the median positive library size of selected KP and Tgfbr2 spots in the section, applied log1p and centred within section over the spots in the comparison. The van Elteren statistic weighted the rank sum from each section by the reciprocal of one plus its spot count. For the regression on region totals, we summed raw counts across spots within each region, scaled to 10000 molecules and applied log1p before fitting section effects.

To examine the role of section balance, we repeated the analysis on the 108 divisions with exactly one selected KP region in each section. The proportion of significant genes for the test of region means rose from 5.05% overall to 8.62%. With section effects in the regression on region totals, the proportion was 5.00% over all 714 estimable divisions and 4.82% in the balanced subset. In one division the label was completely determined by section. The regression could not estimate a label effect, and the original rank procedure returned no discoveries under its zero-variance rule.

Preserving the section structure also mattered for the shuffled control. Across five shuffles of spot membership within sections, pooling the ranks across sections still gave 36.5% significant genes, even after centring. Ranking within sections reduced this to 5.1%. We therefore used the stratified test when comparing the observed regions with five sets of matched-size patches on each of the two tissue areas shown in Fig. 6c.

Because the original annotations relied on expression clustering, we examined how much the result depended on the genes that might have contributed to that clustering. The exact feature lists were unavailable. Excluding WPRE and the union of approximate variable-gene lists from both clustering stages left 2388 genes. Of these, 19.0% were significant on average. Exclusion changed the set of genes under test while retaining the original expression-defined regions, so it could only partly address circularity.

For the stromal contrast, we compared four Tgfbr2 annotations with all thirteen generic KP annotations. The original comparison distinguished ten canonical KP labels from three infiltrated labels [34]. Our broader comparison used the deposited annotations without assuming a common control genotype. For each region we summed Col1a1, Col1a2, Col3a1, Dcn and Lum counts, normalized to 10000 molecules and applied log1p. We calculated the mean Tgfbr2 score minus the mean KP score within each informative section. We then averaged these differences within mice and finally across mice. The paired sign-flip test assumes independent differences symmetric about zero under the null.

A separate gene-wise analysis illustrates the effect of restricting which regions can exchange labels. Using the same absolute stratified rank statistic, we counted assignments at least as extreme as the observed assignment, including the observation itself. Allowing all 2380 assignments yielded 194 discoveries after BH correction. Keeping the number of Tgfbr2 labels fixed within sections left 240 assignments and yielded 0 discoveries. This restriction changed both the comparison and the smallest attainable P value.

The number of possible assignments limits the resolution of multiple testing. Even if several genes attained the minimum P value, the ordered P values could first cross the BH threshold at rank 87 under unrestricted assignment and rank 860 under assignment within sections. In the balanced KP exercise the earliest possible rank was 1910. With so few allocations, a lack of discoveries gives limited evidence about the absence of an effect.

### S5. Matching baseline error and transferring thresholds

We matched baseline rejection separately for each method and evaluation patient. We chose the first attainable P value for which the cumulative proportion of baseline tests reached 5%. If the proportions below and at or below this cutoff were a and b, we gave each observation exactly at the cutoff weight (0.05 − a)/(b − a). Smaller P values received weight one and larger values zero. Applying the same weights after adding transcripts gives the expected detection rate under a randomized decision at the boundary.

With few reference draws, many groups can share the smallest attainable P value. With 199 draws under N0, an average of 32.4% of baseline groups attained the smallest possible two-sided P value. Matching at 5% therefore required accepting only a fraction of those tied results as significant. With a fresh set of 9999 draws, the proportion at the minimum was still 15.7%, and matched detection changed from 4.9% to 5.6%. The new draws changed both the resolution and the realised reference sample. N0z gave 7.9% matched detection under a different model for the tail. These differences caution against ranking the methods by small differences in matched detection.

To transfer thresholds, we pooled the baseline distributions of the training patients with usable groups, giving each patient equal weight. We estimated the cutoff and boundary weight once for each method and applied them to the evaluation patients. Rigid and Reflect both used a cutoff of 0.06 with boundary weights of 0.071 and 0.333, respectively. Omitting each training patient in turn gave evaluation baseline rates of 3.8–5.4% for Rigid and 4.2–6.3% for Reflect. For Field the range widened to 6.4–77.2%. The upper extreme arose when only one testable pair remained in training.

Requiring a result from every method also changed the training sample. We took the intersection of groups available for N0, N0z, Regrow, Oracle, Rigid, its 99-draw variant, Reflect and Field. This left 188 training pairs. After refitting on this intersection, the Rigid cutoff rose to 0.11 and the Reflect cutoff to 0.12. Table S3 therefore reflects changes in both the population used to set the threshold and the population on which we evaluated it.

Table S3. Detection on the groups that all methods could test

| Reference | Before | After | Matched | Transfer 0% | Transfer +20% |
| --- | --- | --- | --- | --- | --- |
| N0 | 52.6 | 49.9 | 4.7 | 9.2 | 8.8 |
| N0z | 50.2 | 47.1 | 9.0 | 15.8 | 19.9 |
| Regrow | 5.0 | 6.1 | 6.5 | 15.8 | 16.9 |
| Oracle | 4.3 | 5.5 | 6.6 | 16.7 | 17.9 |
| Rigid | 4.7 | 6.0 | 6.3 | 10.8 | 11.5 |
| Reflect | 4.7 | 5.7 | 6.0 | 11.4 | 11.2 |
| Field | 6.7 | 10.0 | 7.7 | 11.4 | 13.5 |

Percentages average over 10 evaluation patients with 1342 testable pairs in total. The columns use the conventions of Table 2. Restricting observed groups to those that Field can move also changes the distribution of observed shapes. Oracle continues to sample from the original growth process. Its reference groups may therefore differ systematically from this restricted set.

Table S4. Paired changes in baseline rejection relative to unrestricted sampling

| Method | Mean Δ | Low | High | Donors | Holm P |
| --- | --- | --- | --- | --- | --- |
| Rigid | -43.31 | -52.85 | -33.82 | 13 | 0.00073 |
| Reflect | -43.38 | -52.69 | -34.29 | 13 | 0.00073 |
| Field | -45.93 | -56.04 | -36.14 | 10 | 0.00195 |

Mean differences and simultaneous 95% limits are percentage points. For each row we compared the indicated method with N0 on the groups both could test. Negative differences indicate less rejection. Holm-adjusted sign tests concern the direction of patient differences. The transfer intervals in the main text are pointwise and condition on the training patients.

We checked the sensitivity of the growth controls to reusing reference samples by drawing 999 independent growth references for each of five batches. Rejection averaged 4.5% when we repeated the full growth process and 4.6% when we grew only one group. Additional file 1 gives gene-specific results, changes in significance, analyses holding reference scores fixed after injection and receiver operating characteristic (ROC) curves. The curves in Fig. 5c describe the evaluation sample because the same groups supplied the baseline thresholds and the outcomes after injection.

### S6. What the published data could validate

The PEtracer comparison required us first to reproduce a published measure of spatial autocorrelation. Using the source cell population, the reconstruction matched the spatial coefficient to two decimals for 175 of 175 genes [43, 44]. Restricting the population as in the earlier protocol gave 40 matches. Restoring the original population resolved the numerical discrepancy. The protocol also required a particular ordering of the coefficients, which failed even on the published values. We therefore retained the original decision to withhold any estimate of changes in published discoveries.

The HER2ST annotations supported two distinct comparisons with invasive carcinoma. The earlier stromal analysis found a mean excess of 3.00 stromal transcripts per 10000 molecules in connective tissue across 8 patients (P = 0.672). For the new immune analysis we pooled counts within each annotated compartment and compared rates per 10000 molecules by paired sign flips. One section lacked MS4A1 and two lacked the immune compartment. Requiring at least ten spots per compartment retained 4 patients, with a mean immune-marker difference of 2.22 per 10000 molecules (P = 0.25). Neither comparison supplied an independently established lineage effect.

### S7. Reproducing the analyses and tracing design changes

The companion repository records the primary design at commit 443a5bd. The integration directory contains the section identifiers, input hashes, random seed specification, analysis code and numerical claim ledger. The ledger identifies each source table, row selector, column and rounding rule. These records allow the reader to distinguish the planned benchmark from the exploratory checks prompted by its results [45, 46].

Two implementation errors required correction. The first batched test used strict inequalities in the tails. We restored inclusive counting, verified the group memberships against the original draws and recomputed the affected results. A preliminary coverage estimate also omitted patients with no complete tests. We restored those patients to the coverage denominator while continuing to calculate rejection only for completed tests. One extreme normal-tail probability fell below floating-point precision. We flagged it in the export and stored the smallest positive floating-point value. All randomization probabilities remained positive.

After inspecting the main outcomes, we examined the direction of the significant results, the composition of the selected cells, the separate distance requirements and the influence of individual training patients. These exploratory checks helped explain the findings. They left the primary panel, evaluation patients, calibration limits and original study decisions unchanged.

## References

1. Lomakin A, Svedlund J, Strell C, Gataric M, Shmatko A, Rukhovich G, et al. Spatial genomics maps the structure, nature and evolution of cancer clones. Nature. 2022. https://doi.org/10.1038/s41586-022-05425-2

2. Danenberg E, Bardwell H, Zanotelli VRT, Provenzano E, Chin SF, Rueda OM, et al. Breast tumor microenvironment structures are associated with genomic features and clinical outcome. Nat Genet. 2022. https://doi.org/10.1038/s41588-022-01041-y

3. Kinsler G, Fagan C, Li H, Kaster J, Dunne M, Vander Velde RJ, et al. SpaceBar enables single-cell-resolution clone tracing with imaging-based spatial transcriptomics. Nat Methods. 2026. https://doi.org/10.1038/s41592-025-02968-w

4. Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. High-resolution spatial mapping of cell state and lineage dynamics in vivo with PEtracer. Science. 2025. https://doi.org/10.1126/science.adx3800

5. Jones MG, Sun D, Min KHJ, Colgan WN, Wang H, Török T, et al. Spatiotemporal lineage tracing reveals the dynamic spatial architecture of tumor growth and metastasis. Nat Genet. 2026. https://doi.org/10.1038/s41588-026-02739-z

6. Gao J, Zhang Z, Chen D, Diao S, Liu S, Wang SW, et al. Spatio-DARLIN enables robust and efficient in situ lineage tracing in mice at single-cell resolution. Nat Methods. 2026. https://doi.org/10.1038/s41592-026-03151-5

7. Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. Nat Commun. 2021. https://doi.org/10.1038/s41467-021-21038-1

8. Squair JW, Gautier M, Kathe C, Anderson MA, James ND, Hutson TH, et al. Confronting false discoveries in single-cell differential expression. Nat Commun. 2021. https://doi.org/10.1038/s41467-021-25960-2

9. Murphy AE, Skene NG. A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. Nat Commun. 2022. https://doi.org/10.1038/s41467-022-35519-4

10. Mitchel J, Gao T, Petukhov V, Cole E, Kharchenko PV. Impact and correction of segmentation errors in spatial transcriptomics. Nat Genet. 2026. https://doi.org/10.1038/s41588-025-02497-4

11. Bilous M, Buszta D, Bac J, Kang S, Dong Y, Tissot S, et al. Resolving sensitivity, specificity and signal contamination in Xenium spatial transcriptomics. Nat Methods. 2026. https://doi.org/10.1038/s41592-026-03089-8

12. Ospina OE, Soupir AC, Manjarres-Betancur R, Gonzalez-Calderon G, Yu X, Fridley BL. Differential gene expression analysis of spatial transcriptomic experiments using spatial mixed models. Sci Rep. 2024. https://doi.org/10.1038/s41598-024-61758-0

13. Vasconcelos AG, McGuire D, Simon N, Danaher P, Shojaie A. Differential expression analysis for spatially correlated data using smiDE. Genome Biol. 2026. https://doi.org/10.1186/s13059-025-03867-1

14. Weine E, Burt D, Abraham KJ, Colgan W, Weissman J, Irizarry RA, et al. SOUR Disentangles Heritable and Microenvironmental Contributions to Intratumoral Heterogeneity in Spatial Lineage Tracing Data. bioRxiv [preprint]. 2026. https://doi.org/10.64898/2026.11.19.767955

15. Lotwick HW, Silverman BW. Methods for Analysing Spatial Processes of Several Types of Points. J R Stat Soc Series B Methodol. 1982. https://doi.org/10.1111/j.2517-6161.1982.tb01221.x

16. Mrkvička T, Dvořák J, González JA, Mateu J. Revisiting the random shift approach for testing in spatial statistics. Spat Stat. 2021. https://doi.org/10.1016/j.spasta.2020.100430

17. Lyu Z, Yu Q, Yang R, Shao C, Yang G, Wang Z. Source Geometry and Receiver Ascertainment Limit Spatial Perturbation Inference. Comput Struct Biotechnol J. 2026. https://doi.org/10.34133/csbj.0258

18. Homicsko K, Gottardo R. Single-cell spatial transcriptomics of archival human lung and breast tumor FFPE samples (GSE311609). NCBI Gene Expression Omnibus [dataset]. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311609 (accessed 18 December 2026).

19. Chen Z, Zhang Y, Li W, Gao C, Huang F, Cheng L, et al. Single cell profiling of female breast fibroadenoma reveals distinct epithelial cell compositions and therapeutic targets. Nat Commun. 2023. https://doi.org/10.1038/s41467-023-39059-3

20. Tietscher S, Wagner J, Anzeneder T, Langwieder C, Rees M, Sobottka B, et al. A comprehensive single-cell map of T cell exhaustion-associated immune environments in human breast cancer. Nat Commun. 2023. https://doi.org/10.1038/s41467-022-35238-w

21. Janesick A, Shelansky R, Gottscho AD, Wagner F, Williams SR, Rouault M, et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. Nat Commun. 2023. https://doi.org/10.1038/s41467-023-43458-x

22. Janesick A, Shelansky R, Gottscho AD, Wagner F, Williams SR, Rouault M, et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis [Xenium] (GSE243168). NCBI Gene Expression Omnibus [dataset]. 2023. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243168 (accessed 18 December 2026).

23. Dong Y, Saglietti C, Bayard Q, Perez AE, Carpentier S, Buszta D, et al. Lung cancer 4 patients archival FFPE samples profiling with Chromium FLEX, dataset version 4ca422ae-e4ad-4884-9073-7c3799cd9143. CZ CELLxGENE Discover [dataset]. 2024. https://cellxgene.cziscience.com/collections/bd552f76-1f1b-43a3-b9ee-0aace57e90d6 (accessed 18 December 2026).

24. Colgan W, Koblan L, Yost K, Zheng P. PEtracer Data, version 1. Figshare [dataset]. 2025. https://doi.org/10.6084/m9.figshare.28473866.v1

25. Jones M, Sun D, Min J, Colgan W, Wang H, Torok T, et al. Processed data for study “Spatiotemporal lineage tracing reveals the dynamic spatial architecture of tumour growth and metastasis”. Zenodo [dataset]. 2026. https://doi.org/10.5281/zenodo.19771805

26. Plummer JT, Dezem FS, Cook DP, Park J, Zhang L, Liu Y, et al. Standardized metrics for assessment and reproducibility of imaging-based spatial transcriptomics datasets. Nat Biotechnol. 2026. https://doi.org/10.1038/s41587-025-02811-9

27. Plummer J, Segato Dezem F, Cook DP, Park J, Zhang L, Liu Y, et al. Standardized metrics for assessment and reproducibility of imaging-based spatial transcriptomics datasets (GSE277080). NCBI Gene Expression Omnibus [dataset]. 2025. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277080 (accessed 18 December 2026).

28. Gao J, Zhang Z, Chen D, Diao S, Liu S, Wang SW, et al. Spatio-DARLIN mouse spatial transcriptomic data (GSE296896). NCBI Gene Expression Omnibus [dataset]. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296896 (accessed 18 December 2026).

29. Phipson B, Smyth GK. Permutation P-values Should Never Be Zero: Calculating Exact P-values When Permutations Are Randomly Drawn. Stat Appl Genet Mol Biol. 2010. https://doi.org/10.2202/1544-6115.1585

30. Hemerik J, Goeman J. Exact testing with random permutations. TEST. 2018. https://doi.org/10.1007/s11749-017-0571-1

31. Holm S. A simple sequentially rejective multiple test procedure. Scand J Stat. 1979. https://www.jstor.org/stable/4615733 (accessed 18 December 2026).

32. Dhainaut M, Rose SA, Akturk G, Wroblewska A, Nielsen SR, Park ES, et al. Spatial CRISPR genomics identifies regulators of the tumor microenvironment. Cell. 2022. https://doi.org/10.1016/j.cell.2022.02.015

33. Rose SA, Dhainaut M, Brown BD. Perturb-map coupled with spatial transcriptomics identifies mutation associated gene signatures in a mouse model of lung adenocarcinoma (GSE193460). NCBI Gene Expression Omnibus [dataset]. 2022. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193460 (accessed 18 December 2026).

34. srose89. Visium Perturb-map data processing, pmap_visium_processing_20211127.Rmd, commit 8e73568. GitHub. 2021. https://github.com/srose89/Perturb-map/blob/8e73568779582c2b93e44457143b24bf84423737/pmap_visium_processing_20211127.Rmd (accessed 18 December 2026).

35. van Elteren P. On the combination of independent two-sample tests of Wilcoxon. Corrected version. Stichting Mathematisch Centrum, Statistische Afdeling SP 68a/60. 1960. https://ir.cwi.nl/pub/8192/ (accessed 18 December 2026).

36. Liang S, Liang Q, Chen R, Chen K. Stratified Test Accurately Identifies Differentially Expressed Genes Under Batch Effects in Single-Cell Data. IEEE/ACM Trans Comput Biol Bioinform. 2021. https://doi.org/10.1109/TCBB.2021.3094650

37. Benjamini Y, Hochberg Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. J R Stat Soc Series B Methodol. 1995. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

38. Andersson A, Larsson L, Stenbeck L, Salmén F, Ehinger A, Wu SZ, et al. Spatial deconvolution of HER2-positive breast cancer delineates tumor-associated cell type interactions. Nat Commun. 2021. https://doi.org/10.1038/s41467-021-26271-2

39. Andersson A, et al. HER2st. Spatial counts and pathologist-labelled regions in HER2-positive breast cancer, commit 85df741. GitHub. 2022. https://github.com/almaan/HER2st/tree/85df7411b987a7dec3feff9718b869a7a82091ec (accessed 18 December 2026).

40. Khatri P, Newton MA, Kendziorski C, Dinh HQ. Spatial Autocorrelation Aware Resampling Improves Cell-Cell Interaction Inference in Spatial Transcriptomics Data. bioRxiv [preprint]. 2026. https://doi.org/10.64898/2026.07.06.736800

41. Bracht SA, Rong J, Gier RA, DeMarshall M, Golden H, Dhakal D, et al. Mitochondrial clone tracing within spatially intact human tissues. bioRxiv [preprint]. 2025. https://doi.org/10.1101/2025.07.11.664452

42. Bracht S, Rong J, Gier R, DeMarshall M, Golden H, Dhakal D, et al. Mitochondrial clone tracing within spatially intact human tissues [spatial transcriptomics] (GSE309560). NCBI Gene Expression Omnibus [dataset]. 2026. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309560 (accessed 18 December 2026).

43. Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. PEtracer supplementary tables. Table S26, gene expression autocorrelation (PMC12766569, version 1). Science [supplement]. 2025. https://pmc-oa-opendata.s3.amazonaws.com/PMC12766569.1/NIHMS2114502-supplement-Supplementary_tables.xlsx (accessed 18 December 2026).

44. Koblan LW, Yost KE, Zheng P, Colgan WN, Jones MG, Yang D, et al. PEtracer-2025. Tumour lineage and figure analysis, commit 3a8076a. GitHub. 2025. https://github.com/jweissmanlab/PEtracer-2025/tree/3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing (accessed 18 December 2026).

45. Weber LM, Saelens W, Cannoodt R, Soneson C, Hapfelmeier A, Gardner PP, et al. Essential guidelines for computational method benchmarking. Genome Biol. 2019. https://doi.org/10.1186/s13059-019-1738-8

46. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019. https://doi.org/10.1002/sim.8086
