# Internal review and revisions

This record covers the two review rounds of 18 December 2026. The [19 December editorial revision](WRITING.md) reorganized the article and added two biological background references. The current [bibliography](../paper/bibliography.tsv) and [checks](../paper/checks.json) supersede the counts in these earlier reports.

The assessments below are internal AI reviews. The reviewers had access to the project, and some participated in its analysis. No editor or independent human reviewer was involved.

| Perspective | First assessment | Reassessment |
|---|---|---|
| Experimentalist | [Major concerns](experimentalist.md) | [Minor revisions](experimentalist_round2.md) |
| Spatial statistician | [Major concerns](statistics.md) | [Minor revisions](statistics_round2.md) |
| Computational biology reviewer | [Major revision](editorial.md) | [Minor revisions](editorial_round2.md) |

## What changed

**Eligibility, marker specificity and origin.** The text now calls the main study population a transcript-defined set. The [composition audit](../eligibility/README.md) reconstructed counts, supervised labels, unmatched barcodes and the two serial sections. It shows the immune-labelled fraction separately from the total outside the supervised malignant set. Nuclear measurements, shuffled scores and depth matching are explicit sensitivities. These data cannot distinguish true cellular expression from spillover or segmentation error.

**Randomization, power and selection.** The original mean coverage calculation omitted patients without a successful field. We restored all 13 in coverage, identified the ten contributing a conditional estimate and displayed both the interval and support rule in Results. The [fit sensitivity](../results/fit_summary.tsv) specified in the [revision plan](plan.md) held the first anchors and distance thresholds fixed. Testing just the focal group was feasible on 726 of 780 targets, compared with 407 when both had to fit. On their intersection, rejection was 4.2% without filtering, 7.5% under focal filtering and 6.9% under two-group filtering. Selection and the distribution of retained shifts both matter. The unfiltered geometry experiment and its overlap convention are explicitly identified.

The [direction replay](../direction/README.md) identified deficits in most baseline rejections. An upward perturbation can erase an earlier rejection. We report gains, losses and the realized dose, including groups receiving no added counts. The manuscript distinguishes nominal rejection, within-sample matching and transfer with achieved baseline error. The [training omissions](../results/omit_training.tsv) expose the instability of the whole-field threshold. Transfer intervals condition on the training sample. Holm-adjusted sign tests address baseline direction only. Simultaneous interval limits, the failed joint criterion and the absence of a general recommendation are explicit.

**Biological replication.** The [regional reconstruction](../regions/README.md) gives separate denominators for sections, mice, regions, annotations and assignments. All 715 splits reuse the same material. Patches drawn on KP support still inherit selection by expression. The stromal panel, direction and averaging rule are specified in S4. The observed comparison has only two informative mice. The 194 versus zero discoveries are a separate gene-wise comparison under two allocation rules. The practical recommendations distinguish repeated interventions across animals from observed lineage overlap across compartments.

**Novelty and reporting.** Background and Discussion acknowledge the overlapping literature. Supplement S1 separates the historical denominators for marker sums and individual genes. The region, detection and historical tables identify the measured endpoint. The revision distinguishes positive controls in simulations, descriptive patient-level biological comparisons and the failed source ranking criterion. The 44 cited records are traceable to the larger [reference inventory](../literature/references.tsv). The [release verification](REPLAY.md) covers figures, ledgers, processing stages and the document.

## Decision

The follow-up experiments and the second-round corrections support a narrower benchmark paper. The remaining scientific concerns require new independent biological information or a new prospectively evaluated method. Further selection of favourable masks, markers or patients in the current data would compromise the evaluation. See the [final assessment](READINESS.md).
