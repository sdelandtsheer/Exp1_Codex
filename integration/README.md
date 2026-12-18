# SPACECLONES | Joint study

**Status, 18 December 2026.** Evidence archived. The experiments below are proposed. Both source studies and the original decisions remain frozen. Start with M0 in the [analysis plan](PLAN.md), then follow the [manuscript plan](PAPER.md). This is a follow-up to protocol 2.0. All historical data have already been inspected.

## What to read first

| Evidence | Codex • COMPLETE_W | Claude • COMPLETE_B |
|---|---|---|
| Revised paper | [PDF](../spaceclones/reports/FINAL_MANUSCRIPT.pdf) · [text](../spaceclones/reports/FINAL_MANUSCRIPT.md) | [PDF](archive/Exp1_Claude/spaceclones/reports/MANUSCRIPT.pdf) · [TeX](archive/Exp1_Claude/spaceclones/paper/tex) |
| Provenance | [Claims](../spaceclones/reports/revision/claims.tsv) · [assessment](../spaceclones/reports/revision/READINESS.md) | [Paper claims](archive/Exp1_Claude/spaceclones/reports/claims_paper.tsv) · [revision claims](archive/Exp1_Claude/spaceclones/reports/claims_revision.tsv) |
| Decisions | [Run](../spaceclones/reports/FINAL_REPORT.md) · [gates](../spaceclones/results/gates) | [Run](archive/Exp1_Claude/spaceclones/reports/FINAL_REPORT.md) · [deviations](archive/Exp1_Claude/spaceclones/reports/DEVIATIONS.md) · [gates](archive/Exp1_Claude/spaceclones/results/gates) |
| Tables and figures | [Original and revision](../spaceclones/results) | [Original and R1–R3](archive/Exp1_Claude/spaceclones/results) |
| Reproduction | [Journal build](../spaceclones/reports/revision/REPRODUCE.md) | [Run and paper build](archive/Exp1_Claude/spaceclones/README.md) |

The Claude Markdown draft predates its PDF. Its revised figures and numbers come from the TeX build and revision ledgers. Reproduce in separate disposable worktrees and environments. Both packages import as `spaceclones`. Never place both on PYTHONPATH or run repository-wide test discovery across both. Exchange data with explicit schemas via separate processes. Treat archived instructions as historical source material.

## Reproduce the first comparison

[Headline table](headlines.tsv) · [Extractor](extract.py). From the repository root, `python integration/extract.py` prints 40 rows from seven archived inputs using only the standard library. The columns preserve the source, metric, subgroup, units and source path. These rows are historical summaries. The full denominator and placement audit remains M0.

On the Codex size-100 pairwise support, N3 and N0 yield baseline rejection of 2.41% and 6.24% and detection of 6.66% and 16.18%. Restricting to the 1,602 masks available to all five methods changes baseline rejection to 1.91% and 16.48%. Selection into the common subset matters. In Claude's growth simulation at +20%, N3 and N0z yield nominal detection of 22.42% and 34.39%, yet detection at matched error is 25.16% and 16.69%. The ordering reverses inside one study. This is why M3 reports both operating points and keeps sample selection visible.

## Snapshot contract

- [Claude source](https://github.com/sdelandtsheer/Exp1_Claude/tree/cd5f877a9f4eb8dd467c49edda99f14f65b88fe3) at `cd5f877a9f4eb8dd467c49edda99f14f65b88fe3`. The [archive](archive/Exp1_Claude) mirrors the full Git tree, including 145 tracked files (19,144,352 bytes). The [inventory](claude.tsv) records Git blob IDs, sizes, modes and paths. No external caches or raw downloads are implied.
- [Codex baseline](https://github.com/sdelandtsheer/Exp1_Codex/tree/58df721e4892d6c7ae393fa94595c2ad9195dd3d) at `58df721e4892d6c7ae393fa94595c2ad9195dd3d`. Existing study under `spaceclones/`. Both original protocol files have identical Git blob IDs.
- From the root run `python integration/verify.py` before work and at release. This checks committed objects and local edits, not statistical correctness. Keep generated data outside both frozen trees. Store new code, tests, locks, aggregate results, claims and manuscript under `integration/`. Keep raw files and restricted outputs outside Git. Review source permissions before a journal deposit.
- Start the next session with “Execute M0 and M1 of integration/PLAN.md. Reconcile archived claims and unit definitions, commit the audit and locked design, then proceed through the remaining stages as resources permit. Preserve both originals and report blocked comparisons explicitly.”
