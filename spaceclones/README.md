# SPACECLONES

The project tests whether clustered labels lead to spurious evidence for a clone effect. Start with the [run report](reports/FINAL_REPORT.md), [draft](reports/MANUSCRIPT.md), [claim ledger](reports/claims.tsv) and [handover](reports/HANDOVER.md). Check [state.json](state.json) for the actual outcome. The code never submits a paper.

## Environment

From this directory, create the environment using `conda env create -f environment.yml` or use Python 3.13.18 and `uv pip install -r requirements.txt`. The two Appendix A files in the parent directory are required. No authentication is needed. The design is computationally intensive, requires substantial disk space and may run for days. Keep the environment and network available.

## Execution

* `python run.py` resumes using the last saved state. A finalised checkout renders the existing reports.
* `python run.py --until G2` stops after the real-tissue decision. Other controller steps work similarly.
* `make all` runs the reconstruction and tests. On Windows without Make use `python run.py --rebuild` followed by `python -m pytest -q`. Run a rebuild in a clean worktree with the same parent reference files. Raw downloads are ignored by Git. Supply the original `data/raw` directory and manifests for offline reconstruction. A clean checkout without the raw inputs depends on public repositories remaining available.
* `python -m pytest -q` tests the geometry, test statistics, gates, null models, synthetic execution and report generation. The toy regression test checks archived tables. The controller runs the separate full simulation.

Source modules are under `src/spaceclones`. Workflow entry points invoke the controller through a named experiment, respecting earlier gates. The output of each experimental stage is in `results/E*/tables`. Section inputs, mask caches and per-condition working files live under `data/processed`. Configuration changes require a fresh worktree and a separate run. A resumed run assumes identical files, seeds and code. Check decisions in `results/gates`; pooled rates can be reconstructed from the clone summaries.

## Interpretation

The simulation has a known generating law. Real tissue has observational expression and synthetic assignments. A rejection under that assignment scheme concerns a lineage interpretation of the test. It does not establish a causal effect of segmentation, and the number of placements does not measure biological replication. See the [limitations and deviations](reports/DEVIATIONS.md).
