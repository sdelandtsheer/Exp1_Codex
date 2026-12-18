# S2 epithelial eligibility audit

## Design recorded before the additional cross-tabulation

This is a post hoc response to the [first experimental review](../review/experimentalist.md). The reviewer had already seen the [geometry and eligibility results](../results/m1.tsv), including the differing rejection rates under the historical annotation and the EPCAM/KRT8 proxy. This descriptive analysis asks which released supervised classes contribute the cells and marker molecules entering the proxy. The original population, tests and cutoffs stay fixed.

Use the two [GSE243168](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243168) Xenium sections GSM7780153 and GSM7780154 separately. They share one biopsy. Match the released supervised Cluster labels by unique Barcode in matrix order. Preserve original classes and show the historical broad mapping separately. Keep every matrix cell, with missing labels explicitly recorded. Verify inputs against the historical manifest. Check cell totals against the all-cell, historically malignant-labelled and epithelial proxy populations in [sections.tsv](../results/sections.tsv) and panel means against M1.

For each cell sum the assigned EPCAM and KRT8 counts. Separate zero, exactly one, and two or more molecules. The proxy includes the latter two strata together. The one-molecule stratum is a composition diagnostic only. Within each section, tabulate cells, CD4, CD8A and MS4A1 molecules and their sum by gate stratum and annotation. Report each class's share of gated cells and gated panel molecules, and corresponding shares within each stratum. Also show the fraction of cells in each class entering the gate. Use missing values for undefined fractions. Distinguish the historical malignant-labelled set from its complement and give the contribution of the historical immune category separately. Check that partitions sum back to all observed cells and molecules.

Use no pooled inference, new eligibility cutoff, reference calibration or reanalysis of rejection rates. Neither the supervised classes nor the gate identify transcript origin. Any differences could reflect biology, segmentation, transcript assignment, or the use of expression to define classes. Only aggregate outputs are saved.

**Join correction after the first pass.** A literal string join left one unmatched matrix identifier and one unmatched label per section. Both label files rendered an integer identifier in scientific notation. Match an otherwise unmatched annotation to the canonical integer string only if the value is exactly integral, the matrix contains that identifier and the resulting join remains one-to-one. Retain the original mismatch and correction counts. The historical malignant set must still match its archived hash.

## Results

The proxy retained 98.9% and 99.2% of historically malignant-labelled cells in the two sections. It also admitted 49,991 and 38,275 other cells. **Those additional cells accounted for 88.7% and 90.0% of the immune-associated panel molecules assigned to proxy-positive cells.** Cells with an immune annotation alone contributed 36.5% and 33.8% of the panel molecules.

| Among cells with EPCAM or KRT8 | GSM7780153 | GSM7780154 |
|---|---:|---:|
| Cells and panel molecules | 112,065 and 113,613 | 72,814 and 80,896 |
| Outside historical malignant set, cells / panel molecules | 44.6% / 88.7% | 52.6% / 90.0% |
| Immune-labelled, cells / panel molecules | 9.3% / 36.5% | 9.5% / 33.8% |
| Exactly one gate molecule, cells / panel molecules | 17.4% / 35.3% | 22.1% / 40.7% |

These rows overlap. Within the stratum with two or more gate molecules, 82.8% and 83.2% of panel molecules still fell outside the historical malignant set. The composition difference thus extends beyond cells carrying a single gate molecule. This observation from one biopsy cautions against interpreting the proxy as a malignant population. It gives no estimate of misassignment, of the fraction of rejection due to cell mixture, or of the composition of the separate 13-specimen evaluation series.

## Reproduction and tables

From the repository root run `python -m integration.eligibility.audit` and `python -m pytest -q integration/tests/test_eligibility.py`. The two supervised label tables and two ZIP member ranges listed in [inputs.tsv](inputs.tsv) are read from the historical S2 raw cache or from ignored `integration/eligibility/data/` using the listed names. For the ZIP files the `bytes=` entry in the version column specifies the inclusive HTTP range. Only the checksummed matrix member is decompressed in memory.

[Checks](checks.tsv) verify barcode order, historical malignant membership, matched label counts and all six M1 population means. [Composition](composition.tsv) is keyed by section, level, stratum and label. Levels show the full population, historical membership, broad categories or original classes. The [mapping](classes.tsv) lists all classes, retaining hybrid labels separately in the original classification. Fractions use the entire indicated stratum, class across all cells, or positive gate as denominator, respectively. All figures above are within-section percentages.
