# Submission assessment

**A complete, anonymous journal manuscript is available. The project meets six of nine fixed criteria. It remains below the project’s seven-criterion threshold and is unsuitable for direct submission.** No paper was submitted, posted, deposited or sent to a third party.

[Read the PDF](../FINAL_MANUSCRIPT.pdf) · [Edit the manuscript](../FINAL_MANUSCRIPT.docx) · [Inspect the ledger](claims.tsv) · [Compare assessments](../../results/revision/assessment.json)

## Fixed checklist

| Criterion | Protocol run | After follow-up | Evidence |
|---|---|---|---|
| Breadth | Yes | Yes | [Scheduled sections](../../results/E4/tables/sections.tsv) across six platforms. The summed-marker comparison uses only three. |
| Instrument | Yes | Yes | [Original screen](../../results/E3/tables/instrument_check.tsv) and [additional score diagnostics](../../results/revision/scores/instrument.tsv). |
| Real shapes | Yes | Yes | [Template inventory](../../results/revision/shapes/templates.tsv) and [alternative clades](shapes.md). |
| Mechanism | Yes | Yes | [Two contrasts](../../results/E3/tables/h3_contrasts.tsv) were estimated. Their directions do not establish misassignment. |
| Remedy | No | No | [Structural gaps](grid.md) make full coverage impossible on these inputs. [Matched injection tests](remedy.md) show limited detection. [Replaying the generator](known_law.md) assumes a known sampling law. |
| Positive control | No | No | [Eligibility audit](control.md) found no separate cell-line reference and no qualifying lesion-level comparison. The added pathology test is regional and inconclusive. |
| Re-analysis | No | No | [Numerical audit](fidelity.md) matched the published supplement for all 175 genes on both axes with the source population. The supplement itself contradicts the protocol’s spatial ranking. |
| Reproducible | No | Yes | The [clean replay](rebuild.md) completed the Makefile target and tests and reproduced the original estimates, placements and gate decisions. |
| No open deviation | Yes | Yes | No threshold or fixed parameter was changed after observing outcomes. The historical [deviations](../DEVIATIONS.md) and follow-up designs are retained. |

These judgements apply the original criteria to the original experiment. Failure of the ranking check does not imply a failed numerical reproduction of PEtracer. Relabelling the post hoc regional comparison as a clone control or treating the known placement law as a deployable method would answer a different question.

## Evidence still missing

* **Remedy.** A new evaluation would need independent tissue permitting every planned perturbation and a reference method that can be applied without the true growth rule. Lock an achievable coverage design before sampling. Evaluate the intended marker endpoint on the same labels before and after injection. Do not revise the historical grid.
* **Biological sensitivity.** Separate expression profiles for the two xenograft lines or independent lesion assignments and adequate tumour coverage would enable the specified test. A further control needs a known effect defined independently of the measured outcome and replication at the level where the effect was assigned.
* **Fidelity.** No implementation can both match the published spatial coefficients and reverse their ordering. An independent study with complete expression, position and clonal labels would support a new fidelity test. A prospective protocol could instead specify numerical concordance with a source table, publicly distinguishing that question from the original one.

## Editorial and release checks

The [journal choice](JOURNAL.md) explains why this study fits a statistical methods readership. The manuscript contains a full disclosure of autonomous AI work, without a byline or named AI product. The intended venue requires substantive author-led scientific work, verification, accountability and specific disclosures. Human investigators need to assess the underlying research, independently lead the argument and writing, validate citations, code and figures, and establish authorship, ethics, funding and competing interests. This cannot be accomplished by attaching a name to the current file.

The [original handover](../HANDOVER.md) also requires a review of reuse rights and contact with the teams whose data were reanalysed before any preprint. Resolve source licences and provide authorized reproducibility materials with stable access details. The [citation and licence audit](references.md) lists outstanding questions.

The primary protocol article preserves its direction-specific title. This separate journal edition narrows the title and interpretation, adds numbered dataset and supplementary-source references for credit, and distinguishes post hoc analyses from the original design. Sources for the added HER2ST analysis are identified separately. These editorial choices leave the original decisions intact.

## Verification

The [document audit](../../results/revision/article.json) checked the PDF, Word and Markdown deliverables. The [expanded suite](../../results/revision/tests.json) passed all 102 tests with three warnings from an interaction-analysis dependency. See the [referee report](REVIEW.md), [plan](PLAN.md), [response](RESPONSE.md) and [reproduction guide](REPRODUCE.md).
