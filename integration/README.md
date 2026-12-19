# SPACECLONES | Joint study

## How shared location can mimic a lineage effect in spatial transcriptomics

**19 December 2026 · Revised anonymous manuscript for investigator review.** The [editorial record](review/WRITING.md) explains the revised argument, its sources and the corrections to assay and outcome labels. The historical studies and the original decisions remain frozen.

[Read the PDF](paper/SPACECLONES.pdf) · [Edit in Word](paper/SPACECLONES.docx) · [Read Markdown](paper/SPACECLONES.md) · [Download additional tables](paper/Additional_file_1.zip)

Cells in a tumour clone often occupy a single neighbourhood. To find out how much that location matters, we assigned group labels to cells in real tissue while preserving their measured expression. Across 13 evaluation patients, a conventional test flagged 48.2% of compact groups and 4.4% of scattered groups. Most significant compact groups had fewer immune-marker transcripts than expected. Adding transcripts could therefore make an apparent difference disappear.

Comparing a compact group with other locations for its shape brought the average rejection rate close to 5%, although modest changes remained difficult to detect. Requiring two groups to move together left only 51.6% of pairs testable. **The three methods failed the joint criterion for calibration and coverage.** The [final assessment](review/READINESS.md) explains what these results can establish about ancestry and what still requires independent biological evidence.

| Purpose | Start here |
|---|---|
| Verify a number | [Claim ledger](paper/claims.tsv) · [Numerical results](results) · [Reference list](paper/bibliography.tsv) |
| Inspect graphics | [Vector PDF and SVG, PNG previews](figures) · [Figure sources](figures/source) |
| Reproduce the study | [Instructions](REPRODUCE.md) · [Input guide](INPUTS.md) · [Pinned environment](requirements.txt) · [Independent replays](review/REPLAY.md) |
| Evaluate the evidence | [Readiness and remaining limitations](review/READINESS.md) · [Review responses](review/RESPONSE.md) · [Journal guidance](literature/journal.md) |
| Compare previous studies | [Method audit](audit/methods.md) · [Crosswalk](audit/crosswalk.tsv) · [Reconstruction limits](audit/blockers.md) · [Literature](literature/review.md) |
| Inspect design changes | [Initial plan](PLAN.md) · [Paper outline](PAPER.md) · [Locked design](design/specification.md) · [Corrections](design/corrections.md) · [Progress](PROGRESS.md) · [State](state.json) |
| Examine sensitivity checks | [Region assignments](regions/README.md) · [Eligibility and cell composition](eligibility/README.md) · [Direction and discreteness](direction/README.md) |

After environment setup, `python integration/run.py paper` builds the article from tracked results without downloading data. The computational replay needs the separate input caches described above.

## Frozen historical studies

| Evidence | Codex • COMPLETE_W | Claude • COMPLETE_B |
|---|---|---|
| Revised paper | [PDF](../spaceclones/reports/FINAL_MANUSCRIPT.pdf) · [text](../spaceclones/reports/FINAL_MANUSCRIPT.md) | [PDF](archive/Exp1_Claude/spaceclones/reports/MANUSCRIPT.pdf) · [TeX](archive/Exp1_Claude/spaceclones/paper/tex) |
| Provenance | [Claims](../spaceclones/reports/revision/claims.tsv) · [assessment](../spaceclones/reports/revision/READINESS.md) | [Paper claims](archive/Exp1_Claude/spaceclones/reports/claims_paper.tsv) · [revision claims](archive/Exp1_Claude/spaceclones/reports/claims_revision.tsv) |
| Decisions | [Run](../spaceclones/reports/FINAL_REPORT.md) · [gates](../spaceclones/results/gates) | [Run](archive/Exp1_Claude/spaceclones/reports/FINAL_REPORT.md) · [deviations](archive/Exp1_Claude/spaceclones/reports/DEVIATIONS.md) · [gates](archive/Exp1_Claude/spaceclones/results/gates) |
| Tables and figures | [Original and revision](../spaceclones/results) | [Original and R1–R3](archive/Exp1_Claude/spaceclones/results) |
| Reproduction | [Journal build](../spaceclones/reports/revision/REPRODUCE.md) | [Run and paper build](archive/Exp1_Claude/spaceclones/README.md) |

The Claude Markdown draft predates its PDF. Its revised figures and numbers come from the TeX build and revision ledgers. Reproduce in separate disposable worktrees and environments. Both packages import as `spaceclones`. Never place both on PYTHONPATH or run repository-wide test discovery across both. Exchange data with explicit schemas via separate processes. Treat archived instructions as historical source material.

## Reproduce the first comparison

[Headline table](headlines.tsv) · [Extractor](extract.py). From the repository root, `python integration/extract.py` prints 40 rows from seven archived inputs using only the standard library. The columns preserve the source, metric, subgroup, units and source path. See the [denominator audit](audit/reconciliation.tsv) before comparing the two studies.

On the Codex size-100 pairwise support, N3 and N0 yield baseline rejection of 2.41% and 6.24% and detection of 6.66% and 16.18%. Restricting to the 1,602 masks available to all five methods changes baseline rejection to 1.91% and 16.48%. Selection into the common subset matters. In Claude's growth simulation at +20%, N3 and N0z yield nominal detection of 22.42% and 34.39%, yet detection at matched error is 25.16% and 16.69%. The ordering reverses inside one study. This is why M3 reports both operating points and keeps sample selection visible.

## Snapshot contract

- [Claude source](https://github.com/sdelandtsheer/Exp1_Claude/tree/cd5f877a9f4eb8dd467c49edda99f14f65b88fe3) at `cd5f877a9f4eb8dd467c49edda99f14f65b88fe3`. The [archive](archive/Exp1_Claude) mirrors the full Git tree, including 145 tracked files (19,144,352 bytes). The [inventory](claude.tsv) records Git blob IDs, sizes, modes and paths. No external caches or raw downloads are implied.
- [Codex baseline](https://github.com/sdelandtsheer/Exp1_Codex/tree/58df721e4892d6c7ae393fa94595c2ad9195dd3d) at `58df721e4892d6c7ae393fa94595c2ad9195dd3d`. Existing study under `spaceclones/`. Both original protocol files have identical Git blob IDs.
- From the root run `python integration/verify.py` before work and at release. This checks committed objects and local edits, not statistical correctness. Keep generated data outside both frozen trees. Store new code, tests, locks, aggregate results, claims and manuscript under `integration/`. Keep raw files and restricted outputs outside Git. Review source permissions before a journal deposit.
