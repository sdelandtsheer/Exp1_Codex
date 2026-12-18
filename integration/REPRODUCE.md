# Reproducing the joint SPACECLONES study

Use a Git clone of [the repository](https://github.com/sdelandtsheer/Exp1_Codex) at the release revision. A source ZIP omits the Git objects checked by the verifier. Run these commands from the repository root. The tested platform is 64-bit Windows with CPython 3.13.18. Other releases and operating systems can change random sampling, floating point, font metrics or filesystem conventions. All new code and outputs are in `integration/`.

## Clean environment and offline reproduction

```powershell
git clone https://github.com/sdelandtsheer/Exp1_Codex.git
Set-Location Exp1_Codex
uv venv integration/local/env --python 3.13.18
$py = 'integration/local/env/Scripts/python.exe'
uv pip sync --python $py integration/requirements.txt
uv pip check --python $py
& $py integration/run.py audit
& $py integration/run.py paper
```

The version pins cover the joint workflow. The larger original working environment is recorded in [design/environment.txt](design/environment.txt). The last two commands need neither a network nor expression matrices. The audit reconstructs the historical comparisons from tracked files. The paper command regenerates the six illustrations and their source CSVs, a summary table, Markdown, editable Word document, PDF, ledger, selected bibliography and additional ZIP. It runs the unit and release checks. To verify the supplied article without typesetting, use `& $py integration/run.py check`. The check regenerates the ZIP and checksums. Allow several minutes for full rendering. Page images are in `integration/local/proofs`. The PDF reading copy and the editable document share one sequence of blocks. Word pagination depends on local fonts and printer settings.

## Recompute the joint experiments

Follow [INPUTS.md](INPUTS.md) to stage the required historical caches in a new checkout. This step is essential for the computational replay. Do not mix regenerated historical outputs with the frozen trees. With local matrices, labels and region data available, run

```powershell
& $py integration/run.py all --workers 3
```

The same command resumes valid completed sections. The program fetches the 34 breast inputs if absent, verifies the pins and refuses a changed signature or a damaged checkpoint. Run with one worker on memory-constrained machines. BLAS and numerical worker threads inside each job are limited to one. Use an empty checkout for changed scientific inputs or code. Keep one checkout per concurrent run.

| Stage | What runs | Intermediate or output |
|---|---|---|
| audit | Numerical reconstruction of both historical reports | audit/reconciliation.tsv and claim_checks.tsv |
| benchmark | Mask banks, shared placements and scores, patient analysis, probes and stress tests | local/jobs, results/*.parquet and results/*.tsv |
| regions | D6 count and label reconstruction, assignment tests, controls and figure | regions/tables and regions/regions.pdf |
| extensions | Review-stage fit and training omissions, grouped illustration coordinates, direction and eligibility audits | results/fit*.tsv, training_range.tsv, map.tsv, direction and eligibility |
| paper | Source figures, article and checks | figures and paper |

The stages can be invoked separately by replacing `all` in the command. Run benchmark before extensions. The historical audits of sample provenance and source permissions use the retained [inventory](audit/inputs.tsv) and [technical audit](audit/methods.md). The joint driver does not rerun historical controllers, the source literature search or the one-time design pilots. Missing historical caches prevent a fresh computational replay of the corresponding stage. Committed tables still support the offline reconstruction. Scope limits are listed in [audit/blockers.md](audit/blockers.md).

## Verification and interpretation

The [design](design/specification.md), [parameters](design/lock.json), [probes](design/probes.md), [stress tests](design/stress.md), [corrections](design/corrections.md) and [revision decisions](review/plan.md) distinguish the primary comparison from later checks. Seed 20261218 is combined with stable identifiers. The published run used three workers. Checkpoint manifests preserve the exact input and output digests locally. The JIT compiler, individual coordinates, selected cell indices and raw observations stay out of version control.

`paper/claims.tsv` links reported quantities to tables. Filter the source TSV by all fields in the JSON selector, require one row, and read the named column. The raw value is on its original scale. A format of p1 or p2 multiplies a fraction by 100 and rounds to the indicated decimal place. The code n denotes an integer. Other digits give the number of decimal places. Denominators are extracted from that row where applicable. Block numbers index the article generator, including captions and tables. Methods constants are specified in the design and code. Blank estimates denote missing support. Paired sign tests, calibration intervals and transferred detection answer different questions.

Figure sources are in `figures/source`, indexed by figure and panel. The ledger, bibliography, selected manifests, designs and tables are also in `paper/Additional_file_1.zip` with CSV instead of TSV extensions. The large numerical arrays remain in the repository. PDF and SVG are provided for each figure. Source visuals are generated entirely from data by plotting code.

For an independent replay with a complete historical cache in the parent checkout, `& $py integration/replay.py` creates a disposable clone in an unused `integration/local/replay` directory, copies cached inputs and runs each stage there. Then use `& $py integration/verify_replay.py integration/local/replay`. Compare exact bytes first, normalize line endings for text, and require matching row order, fields, missingness and numeric values within absolute and relative tolerances of 1e-12 if serialization differs. The comparison never substitutes an unavailable result. The release report describes the separate clones used during development.
