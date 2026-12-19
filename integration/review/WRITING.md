# Editorial revision, 19 December 2026

## What the paper now asks

If a tumour clone occupies one neighbourhood, would its expression look unusual elsewhere? The new opening separates three possible explanations for a shared expression pattern. Related cells can inherit a programme, react to similar surroundings, or receive molecules from nearby cells during transcript assignment. The negative control isolates the role of where cells are sampled. It cannot determine which of these explanations accounts for a particular patient’s biology.

## Writing guidance and worked examples

I used [Texas A&M University’s guide to paragraph construction](https://writingcenter.tamu.edu/guides/resources/paragraph-construction.html) to check paragraph unity and [Harvard College Writing Center’s advice on transitions](https://writingcenter.fas.harvard.edu/transitions) to check how each paragraph picks up an idea from the previous one. [Mensh and Kording’s guide to structuring scientific papers](https://doi.org/10.1371/journal.pcbi.1005619) informed the progression from a question to evidence and then to its implication. The editing pass followed the topic sentences separately from the numerical detail to see whether the argument still made sense.

Three research articles in *Nature Genetics* offered useful examples of how to move between experiments.

| Article | Structural choice used here |
|---|---|
| [Breast tumor microenvironment structures are associated with genomic features and clinical outcome](https://www.nature.com/articles/s41588-022-01041-y) | Follow an observed cellular pattern with a plausible measurement explanation and a check on that explanation. Here the depth shuffle leads into the biopsy with independent cell annotations. |
| [Quantitative characterization of cell niches in spatially resolved omics data](https://www.nature.com/articles/s41588-025-02120-6) | Give the reader an interpretable tissue example before asking how well a result generalizes. Patient B1 illustrates why the spread of group totals matters. The complete held-out series supplies the estimate. |
| [Interpretable, flexible and spatially aware integration of multiple spatial transcriptomics datasets from diverse sources](https://www.nature.com/articles/s41588-026-02579-x) | Make each comparison test a specific assumption. The revision progresses from a known growth process to shifts of one group, then to the extra constraints imposed by a second group. |

These papers informed the organization of the prose. The article cites biological evidence only where it supports a scientific claim. The two added background references are [Lomakin and colleagues](https://www.nature.com/articles/s41586-022-05425-2) on genetically mapped clone territories and [Danenberg and colleagues](https://www.nature.com/articles/s41588-022-01041-y) on cellular organization in breast tumours. Their metadata and claim descriptions are in [the reference inventory](../literature/references.tsv).

## Checks on interpretation

- **Eligibility and membership.** The new text explicitly identifies EPCAM or KRT8 as the criterion for entering the eligible population. The sampling rule then selected from that population without using the three immune-marker counts. The expression measurements remained fixed in the negative control.
- **Illustration and primary estimate.** Patient B1 was chosen retrospectively for its unusually clear variance contrast. The reported counts per 100 cells multiply the original per-cell means by 100. The estimated effect across patients uses the full evaluation cohort. The patient example has no role in setting thresholds.
- **Direction and sensitivity.** Most significant compact groups had deficits. The intervention could therefore erase an existing difference. This observation motivates reporting newly significant groups alongside all groups significant after the addition. Error matching within an evaluation patient and transfer from training patients use different information.
- **Tissue and assay labels.** The section called Bins in the original joint tables uses segmented cells from BMKMANU S3000, according to [its source record](../../spaceclones/results/DATA/tables/D7.json). The figure and manuscript now give the actual assay. The display bins in Fig. 1 only aggregate positions for drawing.
- **Experimental units.** The fixed-budget experiment reports the proportion of gene tests rejected, averaged over [six human Xenium sections](../regions/tables/r3_sections.tsv). The mouse region example separates repeated assignments, animals, gene-wise results and paired stromal scores.
- **Continuity of figures.** The single-group comparison, two-group placement and added-count experiment now run consecutively in the Results. Their displays are Figs. 4 and 5. The region example follows as Fig. 6. Numbering, captions, embedded images, source CSVs and verification mappings were changed together.

This revision used the existing results. It introduced no new statistical test, intervention, acceptance threshold, eligibility rule or patient split. It retained the failed joint calibration criterion and the absence of an independent lineage control. The original source studies remain frozen.
