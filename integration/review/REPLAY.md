# Release verification, 18 December 2026

**Result.** In two separate local clones, 121 of 122 comparisons were byte-identical. The remaining file recorded a different hash of a Markdown input with Windows line endings. Its other fields agreed. No numerical tolerance was needed. The [comparison manifest](replay.tsv) records both SHA-256 digests and the source revision of every comparison. The [article checks](../paper/checks.json) contain the hashes of the distributable documents.

## Independent execution

1. A local Git clone at `0fa375c` ran the computational benchmark from previously downloaded source files and historical processed matrices on CPython 3.13.18, with three section workers and single numerical threads per job. It regenerated the mask banks, observations, reference scores, donor estimates and sensitivity experiments. The benchmark took 993 seconds including verification and startup. The regional run initially stopped before analysis because the clone lacked the series file list. After staging that list it ran through reconstruction, assignment tests, controls and figure generation. The corrected staging procedure reads the full manifest.
2. A second clone at `78d5c2f` rebuilt the manuscript from the committed tables and figures generated afresh. A new [41-package environment](../requirements.txt) was created from cached distributions. A missing runtime dependency discovered during the first test collection was added to the pins. Dependency validation and all 38 tests passed. The historical ledger and numerical checks ran separately in the clone. The driver now invokes both in the audit stage.
3. For the review experiments the second clone used the regenerated mask banks from step 1 with the same verified inputs. It reran the fit, training omissions, grouped illustration, direction and eligibility checks. The outputs were compared with the tracked tables used in the paper. These stages were verified separately. We did not refetch all public data or rebuild each archived study from raw material in a single run.
4. The comparison used `python integration/verify_replay.py integration/local/replay --release integration/local/release --save`. The two clones were disposable, and no archived analysis controller ran. For a single new clone see [the reproduction guide](../REPRODUCE.md). The comparator checks supplied files. It cannot itself establish that the producer was run.

| Scope | Files | Agreement |
|---|---:|---|
| Benchmark | 35 | Exact, including placements, scores and moves |
| Region analysis | 22 | 21 exact, one input digest affected by line endings in regions/design.md |
| Post-review computations | 19 | Exact |
| Historical audit | 9 | Exact |
| Figures and panel data | 30 | Exact, with six each of PDF, SVG and PNG plus 12 CSVs |
| Manuscript and summary | 7 | Exact, including PDF, DOCX, Markdown, selected bibliography, ledger, ZIP and report table |

The comparator accepts TSV, CSV and Parquet numerical rounding up to absolute and relative tolerances of 1e-12 after verifying row and column alignment. For a changed regional metadata digest it verifies both input hashes and requires identical input bytes after newline normalization. Other binary differences fail. A different OS or typography stack may require a separate rendering audit.

## Evidence and presentation

[Checks](../check.py) independently filtered all 358 numerical entries against 27 tables, tested recorded denominators and rounding, verified citation order and membership, checked 6980 source records across 12 figure files, reconstructed nominal panel rates on both supports and checked all 27 regional replay diagnostics. Each entry is also bound to a specific text or table block at build time. The historical provenance audit separately checked 602 ledger pointers, of which 376 contributed to those earlier manuscripts. The headline extractor verified 40 summary rows. These pointer checks have narrower scope than the 49 numerical comparisons in [reconciliation.tsv](../audit/reconciliation.tsv).

All 27 final PDF pages were inspected as rendered images, including the supplementary material and bibliography. Figure lettering, legends, axes, table fit, page flow, citations, margins, line numbers and the revised paragraph on page 12 were checked. The six individual figures were also inspected separately. The editable document was checked structurally and against PDF text. Its pagination in a specific Word installation was not independently inspected. PDF proof images are regenerated locally during typesetting. Uncommitted downloaded material, individual masks and caches are excluded from the release.

Both frozen source trees and all 145 archived files passed the Git verifier before and after the checks. No external publication or journal submission took place.
