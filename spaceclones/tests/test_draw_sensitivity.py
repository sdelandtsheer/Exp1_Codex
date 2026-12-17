import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse
import yaml

from spaceclones import draw_sensitivity as draws, graph, nulls


def _gate():
    strata = [dict(dataset="D1", section_id="test", size=n, test="T2") for n in (25, 100, 100)]
    primary = dict(platform="mock", state="released", exact_strata=strata,
                   candidates=[dict(exact_strata=[dict(dataset="D1", section_id="test", size=400)])])
    other = dict(platform="mock", state="nuclear",
                 exact_strata=[dict(dataset="D1", section_id="other", size=100)])
    return dict(generator="transplant", inputs=dict(platforms=[primary, other]))


def test_targeting_uses_exact_released_strata():
    row = dict(platform="mock", dataset="D1", section_id="test", size=100, generator="transplant",
               state="released", clone=0, indices=np.arange(100))
    masks = pd.DataFrame([row, dict(row, size=25), dict(row, size=400), dict(row, platform="else"),
                          dict(row, state="nuclear"), dict(row, section_id="other"),
                          dict(row, generator="fpp"), dict(row, dataset="S1")])
    target = draws._targets(_gate(), masks)
    assert len(target) == 1
    assert target.iloc[0][draws.MASK].tolist() == [row[k] for k in draws.MASK]
    with pytest.raises(ValueError, match="Duplicate"):
        draws._targets(_gate(), pd.concat([masks, masks]))
    assert draws._targets({}, masks).empty


@pytest.fixture
def trial(tmp_path):
    """Generate an independent 199-draw comparator via E4 on a synthetic lattice."""
    import anndata as ad

    cfg = yaml.safe_load((Path(__file__).parents[1] / "config.yaml").read_text())
    cfg["bootstrap_draws"] = 100
    xy = np.indices((24, 24)).reshape(2, -1).T
    labels = np.where(xy[:, 1] < 18, "tumour", "other")
    counts = np.random.default_rng(42).poisson(.7, size=(len(xy), 53))
    counts[:, -1] = (xy[:, 1] >= 17).astype(int)
    # This marker is detected in just four eligible cells. E3's score
    # includes it even though the individual-gene analysis filters it out.
    rare = (xy[:, 1] >= 18) | ((xy[:, 0] < 4) & (xy[:, 1] == 17))
    counts = np.column_stack([counts, 2 * rare])
    obs = pd.DataFrame(dict(eligible=labels == "tumour", cell_type=labels, section_id="test",
                            sample_id="animal"), index=[str(i) for i in range(len(xy))])
    data = ad.AnnData(sparse.csr_matrix(counts), obs=obs)
    data.obsp["spatial_connectivities"] = graph.build(xy)
    data.obsm["spatial"] = xy
    data.uns["platform"] = "mock"
    path = tmp_path / "data/processed/D1/test.h5ad"
    path.parent.mkdir(parents=True)
    data.write_h5ad(path)
    exp = nulls.Experiment(path, cfg, True)
    exp.selected = np.empty(0, dtype=int)
    x, y = exp.s.xy.T
    members = np.flatnonzero((x >= 7) & (x < 17) & (y >= 4) & (y < 14))
    assert len(members) == 100
    row = dict(platform="mock", dataset="D1", section_id="test", size=100, generator="transplant",
               clone=0, actual_size=100)
    seed = nulls.key(nulls.key(exp.seed, 100, "transplant", "base"), 0)
    metrics = pd.DataFrame([
        dict(**row, null=method, scenario="base", origin="E3", reason="",
             **exp.evaluate(method, members, "base", seed))
        for method in draws.METHODS
    ])
    for column in ("platform", "dataset", "section_id", "generator", "null", "scenario", "origin", "reason"):
        metrics[column] = metrics[column].astype("category")
    base = tmp_path / "results"
    for directory in ("E3/tables", "E4/tables", "gates"):
        (base / directory).mkdir(parents=True)
    (base / "gates/G2.json").write_text(json.dumps(_gate()))
    (base / "admission.tsv").write_text("dataset\tstatus\nD1\tadmitted\n")
    pd.DataFrame([dict(**row, indices=members, state="released")]).to_parquet(
        base / "E3/tables/masks.parquet", index=False)
    metrics.to_parquet(base / "E4/tables/clone_metrics.parquet", index=False)
    return cfg, base / "E4/tables"


def test_nested_references_and_no_spikes(tmp_path, trial, monkeypatch):
    cfg, tables = trial
    monkeypatch.setattr(nulls.Experiment, "_spikes", lambda *args: pytest.fail("unexpected spikes"))
    archive = (tables / "clone_metrics.parquet").read_bytes()
    status, note = draws.run(tmp_path, cfg)
    assert status == "done" and "5/5 matched" in note
    assert (tables / "clone_metrics.parquet").read_bytes() == archive
    summary = pd.read_csv(tables / "draw_sensitivity.tsv", sep="\t")
    assert set(summary.scope) == {"platform", "section", "platform_size", "section_size"}
    assert set(summary.alpha) == {.01, .05}
    assert set(summary.null) == set(draws.METHODS)
    assert (summary.matched == 1).all() and (summary.tests == 53).all()
    assert (summary.gained - summary.lost == summary.positives_399 - summary.positives_199).all()
    np.testing.assert_allclose(summary.difference, summary.rate_399 - summary.rate_199, atol=1e-14)
    np.testing.assert_allclose(summary.low, summary.difference)
    assert (summary.unit == "clone").all()


def test_score_endpoint_reuses_all_draws_and_e3_sparse_markers(tmp_path, trial, monkeypatch):
    from spaceclones.benchmark import Section

    cfg, tables = trial
    path = tmp_path / "data/processed/D1/test.h5ad"
    section = Section(path, cfg["seed"])
    assert len(section.genes) == 53 and section.foreign["other"].tolist() == [52, 53]
    expected = section.features("released")[section.s.ids, len(section.genes):].toarray()
    panel = draws._ScorePanel(path)
    np.testing.assert_array_equal(panel.x.toarray(), expected)
    observed_mask = pd.read_parquet(tmp_path / "results/E3/tables/masks.parquet").indices.iloc[0]
    observed = expected[observed_mask].sum(0)
    original = nulls.sums
    references = []

    def capture(matrix, indices):
        if len(indices) == draws.EXTENDED:
            references.append(indices.copy())
        return original(matrix, indices)

    monkeypatch.setattr(nulls, "sums", capture)
    assert draws.run(tmp_path, cfg)[0] == "done"
    assert len(references) == len(draws.METHODS)
    detail = pd.read_parquet(tables / "score_sensitivity_masks.parquet").set_index("null")
    for method, indices in zip(draws.METHODS, references):
        scores = expected[indices].sum(1)
        for b in (199, 399):
            low, high = (scores[:b] <= observed).sum(0), (scores[:b] >= observed).sum(0)
            ranks = np.minimum(b + 1, 2 * (1 + np.minimum(low, high)))
            np.testing.assert_array_equal(detail.at[method, f"rank_{b}"], ranks)
    panels = pd.read_csv(tables / "score_sensitivity_panels.tsv", sep="\t")
    assert panels.score.tolist() == ["sum_other"] and panels.markers.tolist() == [2]
    summary = pd.read_csv(tables / "score_sensitivity.tsv", sep="\t")
    assert set(summary.scope) == {"platform", "section", "platform_size", "section_size"}
    assert (summary.tests == 1).all() and (summary.matched == 1).all()
    assert summary.support.str.contains("conditional").all()
    assert (summary.gained - summary.lost == summary.positives_399 - summary.positives_199).all()
    assert "score_rank_199" not in pd.read_parquet(tables / "draw_sensitivity_masks.parquet")


def test_absent_score_panel_leaves_gene_comparison_intact(tmp_path, trial, monkeypatch):
    cfg, tables = trial
    monkeypatch.setattr(draws.spill, "foreign", lambda *args: {})
    assert draws.run(tmp_path, cfg)[0] == "done"
    genes = pd.read_csv(tables / "draw_sensitivity.tsv", sep="\t")
    scores = pd.read_csv(tables / "score_sensitivity.tsv", sep="\t")
    assert (genes.matched == 1).all()
    assert (scores.matched == 0).all() and (scores.unavailable == 1).all()
    assert scores.rate_199.isna().all() and scores.rate_399.isna().all()


def test_failures_preserved_and_excluded_from_comparison(tmp_path, trial, monkeypatch):
    cfg, tables = trial
    path = tables / "clone_metrics.parquet"
    archive = pd.read_parquet(path)
    archive = archive[archive.null != "N0"].copy()
    archive["reason"] = archive.reason.astype(str)
    archive.loc[archive.null == "N1", "reason"] = "original failure"
    archive.loc[archive.null == "N3", "seed"] += 1
    archive.to_parquet(path, index=False)
    original = draws._paired

    def compare(exp, row):
        assert row.null not in {"N0", "N1"}
        if row.null == "N2":
            raise draws.PlacementError("extended failure")
        return original(exp, row)

    monkeypatch.setattr(draws, "_paired", compare)
    assert draws.run(tmp_path, cfg)[0] == "partial"
    detail = pd.read_parquet(tables / "draw_sensitivity_masks.parquet").set_index("null")
    assert detail.status.to_dict() == {"N0": "base_missing", "N1": "base_failure",
                                        "N2": "extended_failure", "N3": "mismatch", "N4": "matched"}
    summary = pd.read_csv(tables / "draw_sensitivity.tsv", sep="\t")
    assert summary[summary.null != "N4"].rate_199.isna().all()
    assert (summary[summary.null != "N4"].tests == 0).all()
    assert pd.read_csv(tables / "draw_sensitivity_failures.tsv", sep="\t").clones.sum() == 4
    scores = pd.read_csv(tables / "score_sensitivity.tsv", sep="\t")
    assert scores[scores.null != "N4"].rate_199.isna().all()
    assert (scores[scores.null == "N4"].matched == 1).all()


def test_summary_pools_paired_counts_over_sections():
    common = dict(platform="mock", dataset="D1", size=100, generator="transplant", null="N2",
                  status="matched", hits_199=2, hits_399=3, hits_gained=2, hits_lost=1,
                  strict_199=1, strict_399=0, strict_gained=0, strict_lost=1)
    rows = [dict(**common, section_id=f"S{i}", tests=tests) for i, tests in enumerate([20, 40, 60])]
    rows.append(dict(rows[0], status="extended_failure", tests=200))
    table = pd.DataFrame(draws._summaries(pd.DataFrame(rows), {"seed": 91, "bootstrap_draws": 200}))
    pooled = table[(table.scope == "platform") & (table.alpha == .05)].iloc[0]
    assert pooled.targets == 4 and pooled.matched == 3 and pooled.extended_failure == 1
    assert pooled.tests == 120 and pooled.unit == "section"
    assert pooled.difference == pytest.approx(3 / 120)
    assert pooled.low < pooled.difference < pooled.high


def test_no_data_or_budget(tmp_path, trial, monkeypatch):
    cfg, tables = trial
    monkeypatch.setattr(nulls, "Experiment", lambda *args: pytest.fail("unexpected section load"))
    assert draws.run(tmp_path, cfg, seconds=0)[0] == "partial"
    assert set(pd.read_parquet(tables / "draw_sensitivity_masks.parquet").status) == {"budget"}
    (tmp_path / "results/admission.tsv").write_text("dataset\tstatus\nD1\trejected\n")
    assert draws.run(tmp_path, cfg)[0] == "partial"
    assert set(pd.read_parquet(tables / "draw_sensitivity_masks.parquet").reason) == {"not admitted"}
    pd.DataFrame().to_parquet(tables / "clone_metrics.parquet")
    assert draws.run(tmp_path, cfg)[0] == "partial"
    empty = pd.read_csv(tables / "draw_sensitivity.tsv", sep="\t")
    assert empty.rate_199.isna().all() and empty.rate_399.isna().all()
    assert (empty.base_missing == empty.targets).all()
    (tmp_path / "results/gates/G2.json").write_text("{}")
    assert draws.run(tmp_path, cfg)[0] == "skipped"
    assert draws.run(tmp_path / "empty", cfg)[0] == "skipped"
