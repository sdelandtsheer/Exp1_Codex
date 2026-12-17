# Clean reconstruction of the protocol benchmark

**Pass.** The clean checkout completed the full scheduled run and its Makefile test recipe with exit code zero. All 50 primary tests passed. Three warnings concerned conversion of an AnnData view in the interaction integration test. [Run and input record](../../results/revision/rebuild/verification.json) · [Paired outputs](../../results/revision/rebuild/comparison.tsv) · [Ancillary checks](../../results/revision/rebuild/ancillary.json)

## Scope of the test

The primary replay used commit `a412836a614cefda6b2207fc1e3888809b6d67bc` in a fresh local sparse Git checkout. It reused the pinned Python 3.13.18 environment on Windows with single-threaded BLAS. The checkout started clean, without a processed cache, experimental results, decisions or state. We supplied acquisition records, admission plans, literature and source provenance and the archived L2 schedule. We copied 371 raw files totalling 23,749,477,205 bytes from the manifests and checked each size and SHA-256 digest before running and after completion. No original scientific output was substituted during the replay.

The controller started at 20:23:38 UTC on 16 December 2026. The final controller update was at 01:16:09 UTC on 17 December, and the tests finished at approximately 01:17:22 UTC. The rebuilt controller followed the same stage decisions, including the eligibility and branching skips for E6 and E7. It again selected direction W. The build re-estimated the timing budget at L3 but deliberately replayed L2. A fresh scale choice would have changed the experiment.

On this machine `make all` used the [Windows wrapper](../../tools/windows/make.cmd) and [limited Makefile interpreter](../../tools/windows/read_makefile.py), which reads the checked-in phony target and calls the selected Python executable for each recipe. The two commands were `python run.py --rebuild` and `python -m pytest -q`. This was a verified execution of the project recipes on Windows. GNU Make itself, fresh installation, live literature searches and data availability on another date were outside the test. The additional revision analyses and the [expanded test suite](../../results/revision/tests.json) were run separately in the main project.

## What matched

All 22 comparison tables and five gate records agreed. The comparison sorted records on scientific keys, excluded elapsed seconds, compared every placement's ordered membership as a SHA-256 digest of little-endian 64-bit indices and checked the decision inputs, branches and verdicts. The numeric tolerance was an absolute 1e-10. No nonzero numerical difference was needed in these 22 comparisons. All 54,911 original placements were recovered.

The additional diagnostic audit found differences of at most 6.44e-13 micrometres in the D4 coordinate check and 1.56e-15 in E3 observed quantiles. The E4 section fingerprints, timing estimates and cache identifier changed as expected. Configuration otherwise agreed. This test measures scientific equivalence. Logs, compressed files, run metadata and PDF timestamps need not agree byte for byte.

## Repeating the check

From the main project directory, with a new empty destination and the Python variable set as in the [reproduction guide](REPRODUCE.md), use this PowerShell sequence. The path under data is ignored by Git. Keep that parent path short on Windows.

```powershell
$ErrorActionPreference = 'Stop'
if (Test-Path -LiteralPath 'data/r') { throw 'Use an unused destination' }
git clone --local --no-hardlinks --no-checkout .. data/r
if ($LASTEXITCODE) { throw 'Clone failed' }
git -C data/r sparse-checkout set --no-cone '/*' '!/spaceclones/results/' '!/spaceclones/reports/' '!/spaceclones/state.json' '/spaceclones/reports/LITERATURE.md' '/spaceclones/reports/RUN_NOTES.md' '/spaceclones/results/DATA/' '/spaceclones/results/EL/' '/spaceclones/results/E3/tables/scale.json' '/spaceclones/results/E5/tables/source_audit.tsv'
if ($LASTEXITCODE) { throw 'Sparse checkout failed' }
git -C data/r checkout --detach a412836a614cefda6b2207fc1e3888809b6d67bc
if ($LASTEXITCODE) { throw 'Checkout failed' }
& $python tools/rebuild_inputs.py data/raw data/r/spaceclones/data/raw
if ($LASTEXITCODE) { throw 'Raw verification failed' }
Push-Location data/r/spaceclones
$previousPath = $env:PATH
$previousPythonPath = $env:PYTHONPATH
try {
    if (git status --porcelain) { throw 'Checkout is dirty' }
    if (Test-Path data/processed) { throw 'Processed cache exists' }
    $env:PYTHON = $python
    $env:PYTHONPATH = (Resolve-Path src).Path
    $env:PATH = (Resolve-Path tools/windows).Path + ';' + $previousPath
    make all
    if ($LASTEXITCODE) { throw 'Makefile target failed' }
} finally {
    $env:PATH = $previousPath
    $env:PYTHONPATH = $previousPythonPath
    Pop-Location
}
& $python tools/replay_compare.py data/r/spaceclones
if ($LASTEXITCODE) { throw 'Review differences' }
& $python tools/replay_ancillary.py data/r/spaceclones
```

[Recording utility](../../tools/record_replay.py) rechecks hashes and outputs and records observed exit, test and warning counts. The recorded verdict applies only to the primary benchmark at the specified revision.
