# Reproducing the journal edition

Run from the `spaceclones` directory in the project's pinned Python environment. The original controller and the journal build are separate so a post hoc comparison cannot silently replace a protocol decision.

## Regenerate the journal files from the archived tables

```powershell
$env:PYTHONPATH = (Resolve-Path src).Path
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = (Resolve-Path ../.venv/Scripts/python.exe).Path
& $python tools/journal.py --proofs
& $python tools/journal.py --check-only
& $python -m pytest -q
```

On other systems use the pinned interpreter and equivalent environment variables. The first command builds the new section plot and the anonymous [PDF](../FINAL_MANUSCRIPT.pdf), [editable document](../FINAL_MANUSCRIPT.docx), [Markdown](../FINAL_MANUSCRIPT.md) and [claim ledger](claims.tsv). It needs the archived primary tables, the primary manuscript's machine-generated claim ledger, figure files, revision tables and verified bibliography. The generator imports fixed method descriptions and results only from uniquely identified rows of the earlier ledger, retaining their underlying source paths and row selectors. New passages and table cells are assembled from the revision tables. The command keeps page previews under the ignored data directory. Omit `--proofs` to skip previews.

The check compares the actual PDF and Word text in order, validates document relationships, page and line numbering, graphics, anonymous metadata, structured abstract length, evidence paths, figure and table callouts and numbered citations. It checks hashes for the unchanged protocol configuration, assessment and gates during the build. The [build record](../../results/revision/article.json) records output digests for this copy. Pagination can differ in a word processor. The DOCX package contains editable tables and embedded figures with continuous line numbering. Scientific reproducibility does not depend on file timestamps, compression or byte-identical PDFs.

## Recompute the exploratory analyses

After a complete primary run with the processed section matrices and original archives available, run

```powershell
& $python tools/journal.py --analyses --proofs
```

The optional analyses flag runs the regional control, source coefficient check, matched injection analysis, coverage decomposition, endpoint and depth audit, template sensitivity, placement moment analysis and known-law calibration control before regenerating the article. Analyses use public processed data only. The first control and fidelity runs need their public source files under `data/revision` or anonymous network access. The [regional sources](../../results/revision/control/sources.tsv) and [coefficient sources](../../results/revision/fidelity/sources.tsv) identify the versions and checksums. Reuse the same versions. No study software is executed. Do not fetch restricted files or substitute inferred lesion identities. The [analysis plan](PLAN.md) and individual design notes state which results were already known.

Read [the score audit](scores.md) before joining results across tests. The broad row pointers in the historical decision JSON can include a second Xenium test. Use its exact section assignments or the [exact strata table](../../results/revision/scores/exact_strata.tsv) restricted to preferred rows and the required measurement, feature class and generator. Historical decision rates are correct. Fresh analyses check their archived counts directly.

## Rebuild the primary experiment

Use the repository's [primary instructions](../../README.md) and [clean replay record](rebuild.md). The measured full replay is of the protocol benchmark at the recorded commit. The journal extensions were run and tested separately. The frozen protocol assessment in `results/assessment.json` predates the replay. Use the [new assessment](../../results/revision/assessment.json) for the updated checklist. Nothing in this workflow sends a file to a journal or a public repository.
