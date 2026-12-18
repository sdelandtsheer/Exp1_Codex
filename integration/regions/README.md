# What does a Perturb-map region replicate?

**Four sections, three animals, two animals with a within-section Tgfbr2 comparison.** The archived split results reproduce. Their interpretation depends on the unit of analysis. A spot test rejected about a quarter of genes when we assigned arbitrary labels to 13 generic KP regions. A region test rejected about a twentieth on average, with appreciable sensitivity to the allocation scheme. Both calculations reuse expression-defined regions. Neither estimates a biological false discovery rate.

[Frozen design](design.md) · [Figure PDF](regions.pdf) · [Checks](tables/replay.tsv) · [Input hashes](tables/run.json)

![Four lung sections grouped by mouse, cumulative distributions of rejection fractions and discoveries after arbitrary KP labelling or within-section shuffling, and the effect of group count at fixed sampling budgets.](regions.png)

**Figure.** A, Visium coordinates at a common scale. Colours distinguish the two sets of analysed annotations. Grey includes every other annotated spot. B and C, empirical cumulative distributions over 715 assignments to the observed groups (solid) and 3,575 assignments to five within-section shuffles (dashed). The spot test uses section-stratified ranks. The region test compares mean centred log expression by Welch's test. C uses a linear axis up to one discovery and a log scale thereafter. D, archived R3 group-level tests averaged equally over sections with both designs, with section counts in parentheses. Each arm has either 20 groups of 25 or five of 100 observations at budget 500, and 20 of 100 or five of 400 at budget 2,000. The three effect panels have different horizontal scales. Dotted lines indicate 5% in B and in the unspiked panel of D.

## M0 • Who and what was measured?

[GSE193460](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193460) identifies three mice. Sample titles and the authors' [section keys](https://github.com/srose89/Perturb-map/blob/main/pmap_visium_processing_20211127.Rmd#L268-L386) link sections 4.1 and 4.3 to mouse 4. We joined filtered matrices, coordinates and released spot labels by barcode, preserving matrix order. Here “tumour” follows the deposited k-means annotation. “Region” requires tumour status and a recorded nonperipheral phenotype.

| Section | Mouse.section | Matrix | Annotated | Tumour | WPRE ≥4 | In regions | Generic KP | Tgfbr2 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| KP_1 | 4.1 | 1,906 | 1,903 | 540 | 478 | 328 | 232 | 75 |
| KP_2 | 4.3 | 1,931 | 1,872 | 639 | 577 | 383 | 280 | 62 |
| KP_3 | 5.1 | 1,244 | 1,233 | 713 | 498 | 329 | 265 | 0 |
| KP_4 | 7.2 | 2,546 | 1,355 | 724 | 453 | 349 | 262 | 87 |

Every section passes a threshold of 1,000 annotated spots. **None passes the protocol threshold of 1,000 eligible tumour spots.** Among 6,363 annotated spots, the 2,006 with WPRE ≥4 exactly matched those with a Leiden assignment. Within each section phenotype and Leiden label corresponded one-to-one, including periphery. Intersecting with tumour and removing periphery retained 1,389 spots in 20 regions, including two Ifngr2 and one Jak2 regions. Every generic KP region and three of the four Tgfbr2 regions split into multiple components on a six-neighbour Visium lattice (100 µm pitch). This is a geometric check. Gaps in measured support cannot identify distinct biological lesions. The [19 outlines](tables/outlines.tsv) of at least 25 spots match the archived E1 templates in order and within 3.2 × 10⁻¹⁴ pitch. Actual sizes span 35–148 spots. The labels 25 and 100 denote size classes.

[Dhainaut et al., Fig. 5 and Fig. S5](https://pmc.ncbi.nlm.nih.gov/articles/PMC8992964/) report protein barcode imaging on adjacent sections, supporting perturbation assignments in imaged areas. The [processing code](https://github.com/srose89/Perturb-map/blob/main/pmap_visium_processing_20211127.Rmd#L61-L266) describes expression clustering followed by phenotype assignment. We recovered those annotations without independently segmenting lesions or verifying the genotype of each spot. The [published contrast](https://github.com/srose89/Perturb-map/blob/main/pmap_visium_processing_20211127.Rmd#L430-L468) distinguishes ten canonical KP labels from three infiltrated ones. The R1 analysis below uses all 13 generic KP labels, so it addresses a different comparison. We cannot assume that all 13 carry one shared control genotype.

## M4 • Reanalysis of arbitrary KP assignments

We implemented the [archived R1](../archive/Exp1_Claude/spaceclones/results/R1/tables/) independently. We retained the 10,310 genes detected in at least 10% of KP spots in every section, scaled each library to its section median across KP and Tgfbr2 regions, applied log1p and centred within section over the analysed spots. For every choice of four KP regions against nine others we tested two-sided van Elteren ranks with tie correction and weight 1/(N + 1) per section of N spots, pooled ranks, and Welch contrasts of unweighted region means. For new pseudobulk analyses we summed raw counts per region, normalized by the all-feature total to 10,000, applied log1p and used Welch tests or ordinary least squares with section intercepts and a common group coefficient. We used two-sided nominal P < 0.05 and applied Benjamini–Hochberg (BH) at 5% per method, assignment and gene family.

| Test | Rejection fraction across all splits | Median BH count (range) | Splits with BH calls | Rejection fraction with one selected region per section |
|---|---:|---:|---:|---:|
| Pooled ranks | 46.14% | 3,992 (274–7,706) | 715/715 | 35.71% |
| Section-stratified ranks | 24.98% | 1,107 (0–4,636) | 714/715 | 25.62% |
| Region means, Welch | 5.05% | 0 (0–406) | 45/715 | 8.62% |
| Pseudobulk, Welch | 5.12% | 0 (0–77) | 80/715 | 4.04% |
| Pseudobulk, section intercepts | 5.00% | 0 (0–27) | 38/714 | 4.82% |

The [historical split counts, rates, shuffles, variance ratios and annotation tests](tables/replay.tsv) all matched within the recorded tolerances. One allocation assigned all four KP regions of KP_4 to one side and every other section to the other. The historical stratified test returned zero discoveries by its zero-variance rule. The blocked model was unestimable. Of the 715 splits, 360 had both arms in at least one section of each of the three mice, 315 in two mice, 39 in one and one in none. The 108 balanced splits use all three mice but still share material. The higher balanced region-mean rejection fraction cautions against concluding that averaging over regions generally controls error.

**Controls and sensitivity.** Shuffling spot membership within section five times gave [mean rejection fractions](tables/split_summary.tsv) of 5.07% for stratified ranks, 4.76% for region means and 36.48% for pooled ranks. The earlier failed control labelled `fpr_spot` in the archived `relabel_checks.json` agrees with the pooled test. Centre adjustment alone leaves section differences in rank distributions. Dropping WPRE gave 24.98% for stratified ranks. The original grouping feature vectors were unavailable. Excluding WPRE and the union of approximate variable-gene lists across both clustering stages left 2,388 genes and reduced that fraction to 18.98%. This changes the tested gene population and does not remove all selection effects.

In five layouts formed without using expression to place matched-size patches on annotated tissue, stratified spot ranks rejected 32.30% and blocked pseudobulks 4.95%. Restricting placement to the original KP support gave 12.20% and 4.99%. We sampled nearest unused spots around random unused anchors, keeping section, group sizes and the gene family fixed. The tissue-wide comparison includes heterogeneous cell mixtures. KP support itself depends on expression. The controls demonstrate sensitivity to local sampling without isolating an effect of geometry alone.

## What can the observed Tgfbr2 labels establish?

The [annotation contrast](tables/annotation.tsv) compared four Tgfbr2 regions with 13 generic KP regions. At adjusted P < 0.05, stratified ranks called 2,743 genes, region means 158, unblocked pseudobulks 168 and blocked pseudobulks 261. Enumerating all 2,380 assignments of four labels to 17 regions gave 194 BH calls for absolute stratified ranks. Preserving the observed counts per section (1, 1, 0, 2) left 240 assignments. Neither exact stratified ranks nor exact blocked pseudobulks made BH calls for the observed assignment, despite 1,667 and 1,784 nominal rejections. Conditioning changes both the reference distribution and its resolution. The assignments rely on unverified exchangeability, particularly when sections share a mouse.

The exact tests counted all absolute statistics at least as large as observed, including ties within 10⁻⁹ and the observed assignment itself. At 10,310 genes the [first possible BH crossing rank](tables/resolution.tsv) is 87 for 2,380 assignments, 860 for 240 and 1,910 for the 108 balanced KP assignments. Under both balanced KP enumerations, 5/108 assignments per gene had P < 0.05 on average and none yielded a BH call. This near-5% fraction follows from enumeration. A discrete floor permits larger BH sets, as illustrated by three of 540 balanced tissue-wide synthetic assignments with exact stratified rank discoveries.

The prespecified stromal score sums Col1a1, Col1a2, Col3a1, Dcn and Lum counts within each region before the same pseudobulk transformation. [Within-section differences](tables/panel_sections.tsv) in mean score (Tgfbr2 minus generic KP) were +1.12 and +1.30 for mouse 4 and +1.59 for mouse 7. Mouse 5 lacked a Tgfbr2 region. After averaging sections within mouse, the [equal-mouse difference](tables/annotation_panel.tsv) was +1.40 log1p units. With two informative mice the smallest two-sided sign-flip P under independent sign symmetry was 0.50, also the observed value. The score reflects mixed spots. It cannot identify a cancer-cell-intrinsic response.

**Biological validation remains unresolved.** [Lyu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13748624/) analysed nearby receiving spots in these same mice and also distinguished animal replication from region-label enumeration. The [historical independent histology comparison](../../spaceclones/reports/revision/control.md) found mixed directions in eight patients (four positive, exact P = 0.672). Another public [barcoded liver study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823398/) reports probabilistic combinations of eight perturbations in two animals across eleven specimens ([data](https://zenodo.org/records/10986436)). It cannot independently validate the specified KP lung comparison. A biological test would need independently ascertained boundaries, perturbation and control identities, and replication across additional animals. D6 remains outside the original control gate and all prospective validation.

## R3 • Replication at a fixed sampling budget

We aggregated [archived group-versus-group tests](../archive/Exp1_Claude/spaceclones/results/R3/tables/design_power.tsv) over gene strata within section, then averaged rates over sections supporting both designs. The [source implementation](../archive/Exp1_Claude/spaceclones/workflows/rev.py) sampled disjoint synthetic groups and added Poisson counts proportional to smoothed expression with the original library scale fixed. Reusing the same group bank across draws limits independence. All supported pairs below had 300 successful draws per design per section. No Visium section supported a pair.

| Platform | Observations per arm | Paired sections | Unspiked, 20 vs 5 groups | +20%, 20 vs 5 groups | +40%, 20 vs 5 groups |
|---|---:|---:|---:|---:|---:|
| Xenium | 500 | 6/6 | 4.41 vs 3.59% | 12.26 vs 6.83% | 24.51 vs 13.64% |
| Xenium | 2,000 | 6/6 | 4.47 vs 3.90% | 22.21 vs 11.99% | 46.01 vs 26.39% |
| Bead array | 500 | 4/5 | 4.05 vs 3.42% | 7.61 vs 5.41% | 14.42 vs 9.34% |
| Bead array | 2,000 | 3/5 | 4.78 vs 4.22% | 14.36 vs 8.87% | 30.63 vs 17.30% |

More groups increased nominal group-level detection in all four paired settings. Unspiked rejection also rose slightly. Pooled-observation tests had unspiked rates of 13.36–32.24% on Xenium and 5.95–14.18% on bead arrays. These [comparisons](tables/r3_budget.tsv) do not equalize actual error or show the effect of adding animals. The groups were disjoint within draws, with possible shared spatial exposures.

## Reproduction

Run from the repository root in the integration environment. If the historical `spaceclones/data/raw/D6` cache is absent, first run `python -m integration.regions.fetch` to populate ignored `integration/regions/data/D6` with the 17 pinned public inputs. The audit verifies the hashes before analysis. The deposited code was consulted as text only.

```sh
python -m integration.regions.analysis
python -m integration.regions.figure
python -m pytest -q integration/tests/test_regions.py
```

The [tables](tables/) include the full `all_splits.parquet` keyed by layout, replicate, split, family and method. `annotated_splits.tsv` links split IDs to original region names. `panel_splits.parquet` contains the per-mouse contrasts. In `conditional_assignments.tsv`, assignment indexes `split` in `annotation_panel.tsv`. `r3_sections.tsv` records paired support and denominators for both budgets. The source schema uses `clone` and `cell` for group and pooled units across platforms. `d6.load_outlines(root)` provides centred template coordinates in pitch units and original coordinates in µm for M1. Input paths, hashes and seeds are in `inputs.tsv`, `run.json` and `seeds.tsv`. No raw matrices or per-spot exports are included.
