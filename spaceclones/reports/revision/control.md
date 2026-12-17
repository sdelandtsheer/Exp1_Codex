# A pathology-based check of stromal expression

**The additional real-data control did not detect the expected enrichment.** In eight patients, the mean connective tissue score exceeded the mean invasive cancer score by 3.00 panel counts per 10,000 total counts. The patient bootstrap interval ranged from −6.88 to +13.12. Four patients showed enrichment and four showed the reverse. The exact two-sided *p* was 0.672. These data are compatible with appreciable effects in either direction. They cannot establish equivalence.

This analysis was designed after the SPACECLONES run. The [design](control_design.md) was fixed before measuring expression in the additional cohort. It leaves the original gates unchanged. Both protocol controls remain `not_evaluable`, so the protocol's positive-control evidence still rests on synthetic spike-ins.

## Can either protocol control be recovered?

* **D5, xenograft.** The [reference series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309537) lists a single xenograft expression matrix. The [sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9268843) names both cell lines together. The [spatial sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9269159) includes expression cluster identifiers and technical metrics. These records do not supply the separate line samples required to derive the E6 reference contrast. We excluded serialized R objects.
* **D6, Perturb-map.** The four annotation tables in [GSE193460](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193460) contain 540, 639, 713 and 724 tumour spots, all below the minimum of 1,000. Within each section, the nonperipheral phenotype labels correspond one-to-one with Leiden clusters. The [published analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC8992964/) describes assigning identities to expression clusters with the aid of imaging. A generic KP group can include multiple perturbations. The annotation tables lack independent lesion identifiers with unambiguous control labels. We therefore ran no cluster or patch substitute.

The [source audit](../../results/revision/control/protocol_audit.json) records the inspected fields and exclusions. These conclusions apply to the inspected public processed files.

## External cohort and replication

[Andersson and colleagues](https://doi.org/10.1038/s41467-021-26271-2) describe pathologist annotations of breast tumour sections using histology. We joined the [released coordinates and counts](https://github.com/almaan/HER2st/tree/85df7411b987a7dec3feff9718b869a7a82091ec) by array location. We used the pathologist labels in `ST-pat/lbl` to define regions independently of the RNA comparison. Morphology provides a regional label. The expected enrichment is a biological prediction, and its magnitude is unknown.

We included one labelled section per patient. Of 3,496 [annotation rows](../../results/revision/control/alignment.tsv), nine lacked array coordinates and six lacked matching count rows. All 3,481 count rows had a match and a positive library size. We compared the 617 connective tissue and 1,758 invasive cancer spots. Other histological categories were outside the contrast. For each region in each patient, we divided the pooled counts of COL1A1, COL1A2, COL3A1, DCN and LUM by the pooled count of all genes and scaled by 10,000. We averaged the paired differences across patients, giving every patient equal weight irrespective of spot count.

![Regional scores and paired differences by patient](../../results/revision/control/compartment_control.png)

The left panel shows each patient's regional expression scores. The right panel shows the differences and a local comparison restricted to adjacent grid locations. The intervals at the bottom use 2,000 patient bootstrap samples with seed 20261215. With so few independent patients, the percentile intervals offer only approximate uncertainty estimates.

| Comparison | Patients with enrichment | Mean connective | Mean invasive | Difference (95% interval) | Exact two-sided *p* |
|---|---:|---:|---:|---:|---:|
| All eligible region spots | 4 / 8 | 52.27 | 49.27 | +3.00 (−6.88, +13.12) | 0.672 |
| Adjacent pairs, descriptive | 3 / 7 | 61.41 | 60.93 | +0.48 (−9.09, +10.68) | 0.922 |

The [patient-level table](../../results/revision/control/patient_contrasts.tsv) reports counts, scores and omissions. Matching maximized the number of disjoint neighbouring pairs, including diagonals, then minimized their total distance. We found 171 such pairs. Patient H lacked neighbouring spots in these two regions. The effect of proximity cannot be isolated from the change in patient and spot composition. The [leave-one-patient-out estimates](../../results/revision/control/leave_one_out.tsv) ranged from −0.51 without D to +6.82 without G.

## What the calibration check establishes

Under independent, equally probable signs conditional on each patient's absolute contrast, every sign assignment is a possible null data set. Before the directional decision we enumerated all assignments and evaluated the absolute mean difference, counting ties. At the 0.05 threshold, [12 of 256 assignments](../../results/revision/control/conditional_null.tsv) rejected for the primary test and six of 128 for the local sensitivity. Both conditional rates were 4.6875%. Only the primary contrast carried a decision, which required a positive mean and a two-sided *p* at most 0.05.

The enumeration checks the exact test under its sign assumption. It cannot verify that assumption in observational sections or establish calibration of a spatial clone test. Histological regions can contain several cell types, and the contrast may vary across patients. HER2ST has no independent clone effect for this comparison. The check therefore cannot measure retention under a selected clonal null, even if the regional signal were strong. We made no change to the panel, region definitions or decision rule after seeing the results.

## Reproduction and data handling

The [analysis summary](../../results/revision/control/summary.json) records the design digest, parameters and decisions. The [source inventory](../../results/revision/control/sources.tsv) records versions, URLs, file sizes and SHA-256 digests. The author repository did not declare a licence in the inspected metadata. Review reuse rights before any release. Downloaded files remain in the ignored data area.

Use the pinned environment from the project directory with `PYTHONPATH=src` and the original D5 and D6 metadata and input files available in their existing locations.

```text
python -m spaceclones.revisit_control
python -m pytest -q tests/test_revisit_control.py
```

An initial lookup for the repository tree failed during name resolution. A subsequent public read succeeded. A delayed duplicate fetch stopped at the exclusive file check, preserving the existing file. The successful run verified the cached files before analysis. No deposit code was run. The [validation record](../../results/revision/control/validation.json) uses a separate CSV parser and summation routine to reconstruct the regional counts and a separate enumeration to check the primary exact *p*.
