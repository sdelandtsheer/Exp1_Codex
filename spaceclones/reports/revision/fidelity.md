# PEtracer fidelity audit

This is a supplementary investigation after the original analysis. The [audit plan](fidelity_design.md) preceded the additional calculations. No gate, estimate or call in the primary analysis was changed.

## Why the original target failed

The original PEtracer [fidelity check](../../results/E5/tables/fidelity.tsv) **failed**. The protocol required Cldn4 to have higher lineage autocorrelation and lower spatial autocorrelation than both Fgf1 and Fgfbp1. In the published data Cldn4 has the largest coefficient on **both** axes. The numerical result can therefore be reproduced while the prespecified ranking fails.

| Gene   |   Published lineage |   Published spatial |   Reconstructed lineage |   Spatial, malignant |   Spatial, all types |
|:-------|--------------------:|--------------------:|------------------------:|---------------------:|---------------------:|
| Cldn4  |                0.39 |                0.13 |                  0.3924 |               0.1685 |               0.1311 |
| Fgf1   |                0.20 |                0.06 |                  0.1980 |               0.0906 |               0.0636 |
| Fgfbp1 |                0.13 |                0.03 |                  0.1259 |               0.0660 |               0.0335 |

Sources are [Koblan et al., supplementary Table S26](https://pmc-oa-opendata.s3.amazonaws.com/PMC12766569.1/NIHMS2114502-supplement-Supplementary_tables.xlsx) and the [matched target records](../../results/revision/fidelity/targets.tsv). The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12766569/) describes Fgf1 and Fgfbp1 as spatially restricted. Its [figure code](https://github.com/jweissmanlab/PEtracer-2025/blob/3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing/plot.py#L1128-L1142) compares the two coordinates of each gene. The prose does not establish a strict between-gene ordering of spatial coefficients. The [original target](../../../SPACECLONES_PROJECT.md) remains in force.

## Agreement across the whole expression panel

We paired all expression features by name for M3-T1, excluding module scores. The lineage calculation agreed with the [unrounded release](https://raw.githubusercontent.com/jweissmanlab/PEtracer-2025/3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing/results/heritability.csv) for **175/175** genes, with a maximum absolute difference of 2e-14. At the precision of the published table (2 decimals), **175/175** lineage coefficients and **175/175** spatial coefficients from the source population matched. Restricting the graph to malignant cells within sections matched **40/175** spatial coefficients. These are numerical checks on a shared specimen. The genes are not biological replicates.

![Published target coefficients and spatial agreement](../../results/revision/fidelity/agreement.png)

**Figure.** The left panel shows the [target genes](../../results/revision/fidelity/targets.tsv). The right panel shows the [cumulative distribution](../../results/revision/fidelity/agreement_curve.tsv) of absolute discrepancies across 175 genes from the same tumour. Each curve gives the fraction within the discrepancy on the horizontal axis. The dashed line marks half a rounding step in the published table.

## Why the populations differ

The Methods describe malignant cells within 100 μm. The released scripts assign every M3 cell to the same tumour, remove M3-3 and query the aligned grid without a section key. The reconstructed source graph retained 104,218 cells and 78 cross-section edges. The primary graph retained 46,862 malignant cells and forbade cross-section edges. These differences occur together. The comparison does not isolate a contribution from either one. The [source audit](../../results/E5/tables/source_audit.tsv) identifies the exact scripts and line ranges.

The paper specifies 1,000 permutations and Benjamini–Hochberg adjustment. The plotting script uses a normal approximation. The comparisons here concern observed coefficients only. Neither tail probabilities nor discovery lists were retrospectively substituted. The local permutation analysis remains exploratory and cannot establish a changed published call.

## Independent checks

Before the new tissue calculation we evaluated all 720 labelings of a 6-vertex path. The mean Moran coefficient was -0.200, equal to the exact null expectation. The inclusive upper-tail rank test rejected 4.72% at the nominal 5% level. Dense and edge-sum calculations differed by at most 2.2e-16. This [numerical check](../../results/revision/fidelity/null.tsv) verifies the implementation on the synthetic graph. It does not certify local matching on tissue.

We independently enumerated leaf pairs at their branching node, using a time distance of at most 20 days for the 10-day ancestor criterion. The graph retained 5,433 cells in 23,856 undirected pairs. Spatial pairs were rebuilt within each retained section. Standardizing raw counts after removing isolates gives the same statistic as normalizing by centered sums of squares. Recomputed target coefficients differed from E5 by at most 1.3e-13 for lineage and 4.3e-08 for space, within the prespecified software tolerance of 1e-06. [Independent graph counts](../../results/revision/fidelity/graph_check.tsv), [agreement summary](../../results/revision/fidelity/agreements.tsv), [per-gene discrepancies](../../results/revision/fidelity/differences.tsv) and [strict rank comparisons](../../results/revision/fidelity/rankings.tsv) preserve the denominators and differences.

## Other potential studies

The [SpaceBar publication](https://www.nature.com/articles/s41592-025-02968-w) links to a [repository](https://github.com/grantkinsler/SpatialBarcodes/tree/bde5a854a5115114999c464e9cbd61e4f32df6cc) whose revision was unchanged on review. Its [tumour inventory](../../results/DATA/tables/D1_inventory.tsv) contains scores and selected annotations. The complete tumour count matrix and spatial assignments needed to rerun the analysis were unavailable. Reusing the reported scores would be circular.

The [SPACE-seq paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13401910/) identifies [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327939) as the lineage source and the Single Cell Portal as the spatial expression source. The [portal download instructions](https://singlecell.zendesk.com/hc/en-us/articles/360061005991-Downloading-data) require a login. The linked code repository was unavailable at review. The anonymous [GEO inventory](../../results/DATA/tables/D3_manifest.tsv) lacks the matched expression matrices and coordinates. We could not rerun the published C-SIDE analysis. The authors’ experimental validation of SELENOP stands.

## Reproduction

After the main analysis, run `python -m spaceclones.revisit_fidelity` from the project directory with `PYTHONPATH=src` in the pinned environment. The first run reads the article supplement as ZIP transport and parses only bounded literal XML tables. It also reads the public release CSV. No office application or depositor code is executed. [Source digests](../../results/revision/fidelity/sources.tsv) and [run metadata](../../results/revision/fidelity/run.json) describe the deterministic audit. The cache stays under `data/revision/fidelity`.
