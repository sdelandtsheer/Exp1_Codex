# SPACECLONES

## Journal revision

Read the complete anonymous article as a [PDF](reports/FINAL_MANUSCRIPT.pdf), [editable Word file](reports/FINAL_MANUSCRIPT.docx) or [Markdown source](reports/FINAL_MANUSCRIPT.md). Start with the [updated checklist](reports/revision/READINESS.md) for what the study establishes and what remains unresolved. The [claim ledger](reports/revision/claims.tsv) maps the text and all table cells to their evidence.

The [journal choice](reports/revision/JOURNAL.md), [simulated review](reports/revision/REVIEW.md), [revision plan](reports/revision/PLAN.md), [response](reports/revision/RESPONSE.md) and [reproduction guide](reports/revision/REPRODUCE.md) document the follow-up work. The original controller decisions and protocol manuscript are preserved below. There has been no submission.

## Protocol edition

The project tests whether clustered labels lead to spurious evidence for a clone effect. Read the [paper (PDF)](reports/MANUSCRIPT.pdf), [editable manuscript](reports/MANUSCRIPT.md), [run report](reports/FINAL_REPORT.md), [claim ledger](reports/claims.tsv) and [handover](reports/HANDOVER.md). The [controller state](state.json) and [self-assessment](results/assessment.json) distinguish completed work from scientific limitations.

## Reading the results

The [primary figure](results/E3/figures/primary_endpoints.png) separates marker sums from tests of individual genes. The [placement table](results/E3/tables/placement_coverage.tsv) gives planned and achieved sizes by section. The [matched comparison](results/E3/tables/matched_geometries.tsv) uses equal section weights. The primary decision in [G2](results/gates/G2.json) pools tests.

The [calibration grid](results/E4/tables/selection.json) uses individual genes. The [additional score analysis](results/E4/figures/score_rates.png) shows what happened to the marker sums on labels with usable reference draws. The [source population audit](results/E5/tables/source_audit.tsv) documents why two populations were evaluated in the PEtracer reconstruction. Neither diagnostic alters the decisions.

## Environment

From this directory, create the environment using `conda env create -f environment.yml` or use Python 3.13.18 and `uv pip install -r requirements.txt`. The two Appendix A files in the parent directory are required. No authentication is needed. The design is computationally intensive, requires substantial disk space and may run for days. Keep the environment and network available.

## Execution

* `python run.py` resumes using the last saved state. A finalised checkout renders the existing reports.
* `python run.py --until G2` stops after the real-tissue decision. Other controller steps work similarly.
* `make all` runs the reconstruction and tests. On Windows without Make use `python run.py --rebuild` followed by `python -m pytest -q`. Run a rebuild in a clean worktree with the same parent reference files. Raw downloads are ignored by Git. Supply the original `data/raw` directory and manifests for offline reconstruction. A clean checkout without the raw inputs depends on public repositories remaining available.
* `python -m pytest -q` tests the geometry, test statistics, gates, null models, synthetic execution and report generation. The toy regression test checks archived tables. The controller runs the separate full simulation.
* `python -m pytest -q tests/test_archived_results.py` checks the saved results, decision inputs, claim ledger, PDF structure and relative links without the raw data. The [verification record](results/verification.json) describes the completed run and the scope of testing.

Source modules are under `src/spaceclones`. Workflow entry points invoke the controller through a named experiment, respecting earlier gates. The output of each experimental stage is in `results/E*/tables`. Section inputs, mask caches and per-condition working files live under `data/processed`. Configuration changes require a fresh worktree and a separate run. A resumed run assumes identical files, seeds and code. Check decisions in `results/gates`; pooled rates can be reconstructed from the clone summaries.

## Interpretation

The simulation has a known generating law. Real tissue has observational expression and synthetic assignments. A rejection under that assignment scheme concerns a lineage interpretation of the test. It does not establish a causal effect of segmentation, and the number of placements does not measure biological replication. See the [limitations and deviations](reports/DEVIATIONS.md). All research files are local. Check reuse rights and complete the handover before sharing.
