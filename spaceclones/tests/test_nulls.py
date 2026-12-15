import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spaceclones import graph, nulls
from spaceclones.placement import Grid, nearest


@pytest.fixture
def trial(tmp_path):
    import anndata as ad
    import yaml
    from pathlib import Path

    cfg = yaml.safe_load((Path(__file__).parents[1] / "config.yaml").read_text())
    cfg["bootstrap_draws"] = 100
    xy = np.indices((24, 24)).reshape(2, -1).T
    rng = np.random.default_rng(42)
    labels = np.where(xy[:, 1] < 18, "tumour", "other")
    counts = rng.poisson(.7, size=(len(xy), 53))
    counts[:, -1] = (labels == "other").astype(int)
    counts[(xy[:, 1] == 17), -1] = 1
    obs = pd.DataFrame(dict(eligible=labels == "tumour", cell_type=labels,
                            section_id="test", sample_id="animal"), index=[str(i) for i in range(len(xy))])
    data = ad.AnnData(sparse.csr_matrix(counts), obs=obs)
    data.obsp["spatial_connectivities"] = graph.build(xy)
    data.obsm["spatial"] = xy
    data.uns["platform"] = "mock"
    path = tmp_path / "data/processed/D1/test.h5ad"
    path.parent.mkdir(parents=True)
    data.write_h5ad(path)
    return cfg, path


def test_geometry_and_monte_carlo(trial):
    cfg, path = trial
    experiment = nulls.Experiment(path, cfg, True)
    g = Grid(experiment.s)
    rng = np.random.default_rng(20261215)
    for x, y in rng.uniform(-5, 28, size=(50, 2)):
        used = rng.random(len(g.xy)) < .65
        observed, d = nearest(x, y, g.xy, g.step, g.width, g.height, g.ptr, g.idx, used)
        expected = np.where(used, np.inf, ((g.xy - [x, y])**2).sum(1)).argmin()
        assert observed == expected
    members = experiment.s.draw(25, 1, 123, "fpp")[0]
    for method in ["N2", "N4", "N3", "N1", "N0"]:
        result = experiment.evaluate(method, members, "base", 10)
        assert sum(result["hist"]) == result["tests"] == 53
        assert len(result["power_hits"]) == 4
        repeated = experiment.evaluate(method, members, "base", 10)
        np.testing.assert_array_equal(result["hist"], repeated["hist"])
        assert result["power_hits"] == repeated["power_hits"]
        for scenario in ("corrupt", "eligibility"):
            result = experiment.evaluate(method, members, scenario, 10)
            assert sum(result["hist"]) == 53


def test_inclusive_tail_ranks_with_ties():
    ref = np.r_[np.zeros((20, 3)), np.ones((179, 3))]
    ranks = nulls._ranks(np.array([1, 0, 3]), ref)
    assert ranks.tolist() == [200, 42, 2]


def test_pipeline_synthetic(trial, tmp_path):
    from spaceclones import spill
    cfg, path = trial
    exp = nulls.Experiment(path, cfg, True)
    rows = []
    for kind in ("fpp", "fpp25", "transplant"):
        ids = exp.s.draw(100, 4, 44, "fpp", delta=.25 if kind == "fpp25" else 0)
        for i, mask in enumerate(ids):
            rows.append(dict(dataset="D1", platform="mock", section_id="test", size=len(mask),
                             clone=i, generator=kind, indices=mask, actual_size=len(mask)))
    folder = tmp_path / "results/E3/tables"
    folder.mkdir(parents=True)
    pd.DataFrame(rows).to_parquet(folder / "masks.parquet", index=False)
    admitted = [dict(dataset="D1", status="admitted", flags="")]
    assert spill.run(tmp_path, cfg, admitted) == 1
    assert spill.figure(tmp_path).exists()
    status, note = nulls.run(tmp_path, cfg, admitted)
    assert status == "done"
    out = tmp_path / "results/E4/tables"
    power = pd.read_parquet(out / "power.parquet")
    assert len(power) and set(power.effect) == set(nulls.EFFECTS)
    assert power.power.between(0, 1).all()
    assert nulls.figure(tmp_path).exists()


def test_selection_tiers_and_priorities(trial):
    config, _ = trial
    quality = dict(N4="calibrated", N2="calibrated", N1="approximate", N3="incomplete")
    power = dict(N4=.52, N2=.5, N1=.65, N3=.7)
    assert nulls.choose(quality, power, config, False) == ("N2", "calibrated")
    power["N4"] = .53
    assert nulls.choose(quality, power, config, False) == ("N4", "calibrated")
    assert nulls.choose(quality, power, config, True) == ("N2", "calibrated")


def _ladder_masks(generators):
    return pd.DataFrame([dict(dataset="D1", platform="mock", section_id="test", size=100,
                              clone=i, generator=gen, indices=np.arange(i, i + 100), actual_size=100)
                         for gen in generators for i in range(2)])


def test_supplements_only_for_omitted_generators():
    masks = _ladder_masks(["scattered", "transplant"])
    for level, expected in [("L1", {"fpp": 100, "fpp25": 100}), ("L2", {"fpp25": 200}), ("L3", {})]:
        design = nulls._design(masks, level, False)
        assert design[design.origin == "E4"].generator.value_counts().to_dict() == expected
        assert set(nulls._design(masks, level, True).origin) == {"E3"}
    # L1 template fallback already supplied fpp. Do not retry failed E3 fpp
    # placements at L2 or missing transplant placements at any level.
    fallback = nulls._design(_ladder_masks(["scattered", "fpp"]), "L1", False)
    assert set(fallback[fallback.origin == "E4"].generator) == {"fpp25"}


def test_e4_only_masks_are_reproducible_and_excluded_from_base(trial, tmp_path, monkeypatch):
    cfg, path = trial
    cfg["e4"]["method_priority"] = ["N1"]
    monkeypatch.setitem(nulls.LEVELS, "L1", ([100], ["scattered", "transplant"], 3, 1))
    folder = tmp_path / "results/E3/tables"
    folder.mkdir(parents=True)
    (folder / "scale.json").write_text(json.dumps({"level": "L1"}))
    masks = _ladder_masks(["scattered", "transplant"])
    masks.to_parquet(folder / "masks.parquet", index=False)
    admitted = [dict(dataset="D1", status="admitted")]
    assert nulls.run(tmp_path, cfg, admitted)[0] == "done"
    out = tmp_path / "results/E4/tables"
    step2 = pd.read_parquet(out / "misspecification_masks.parquet")
    exp = nulls.Experiment(path, cfg, True)
    assert len(step2) == 6 and set(step2.origin) == {"E4"}
    for gen, sub in step2.groupby("generator"):
        expected = exp.s.draw(100, 3, nulls.key(exp.seed, "misspecification", 100, gen), gen,
                              delta=.25 if gen == "fpp25" else 0)
        np.testing.assert_array_equal(np.stack(sub.indices), expected)
    metrics = pd.read_parquet(out / "clone_metrics.parquet")
    assert (metrics.origin.eq("E3") == metrics.scenario.eq("base")).all()
    extra = metrics[metrics.origin == "E4"]
    assert len(extra) == 9 and extra.power_hits.isna().all()
    assert set(extra.scenario) == {"fpp25", "corrupt", "eligibility"}
    power = pd.read_parquet(out / "power.parquet")
    assert set(power.generator) == set(masks.generator)
    assert power.support.str.contains("conditional").all()
    rows = json.loads((out / "selection.json").read_text())["rows"]
    assert {r["scenario"]: r["expected"] for r in rows} == {
        "base": 4, "fpp25": 3, "transplant": 2, "corrupt": 3, "eligibility": 3}
    # A complete cache hit must not preprocess or evaluate any section.
    monkeypatch.setattr(nulls, "Experiment", lambda *args: pytest.fail("unexpected repeat"))
    assert nulls.run(tmp_path, cfg, admitted)[0] == "done"


def test_only_interrupted_masks_are_resumed(trial, tmp_path, monkeypatch):
    cfg, path = trial
    masks = nulls._design(_ladder_masks(["fpp"]), "L3", False)
    job, = nulls._plan(tmp_path, tmp_path / "cache", masks, ["N2"], True, "trial", False)
    exp = nulls.Experiment(path, cfg, False)
    pd.DataFrame({"clone": [0, 1], "reason": ["placement failed", "budget"]}).to_parquet(job.dest)
    assert nulls._pending(job)
    tested = []

    def evaluate(method, indices, scenario, seed):
        tested.append(int(indices[0]))
        return {"tests": 1}

    monkeypatch.setattr(exp, "evaluate", evaluate)
    with ThreadPoolExecutor(1) as pool:
        nulls._resume(job, exp, pool, np.inf)
        nulls._resume(job, exp, pool, np.inf)
    assert tested == [1]
    assert pd.read_parquet(job.dest).reason.tolist() == ["placement failed", ""]
    assert not nulls._pending(job)


def test_fingerprint_covers_masks_and_draws(trial, tmp_path):
    cfg, _ = trial
    src = tmp_path / "masks.parquet"
    masks = _ladder_masks(["fpp"])
    masks.to_parquet(src)
    original = nulls._fingerprint(src, "L1", cfg, False, True)
    assert original != nulls._fingerprint(src, "L1", dict(cfg, mc_draws=999), False, True)
    masks.at[0, "indices"] = np.arange(10, 110)
    masks.to_parquet(src)
    assert original != nulls._fingerprint(src, "L1", cfg, False, True)


def test_selection_preserves_completed_methods_when_budget_expires(trial, tmp_path):
    cfg, _ = trial
    masks = _ladder_masks(["transplant", "fpp", "fpp25"])
    records = []
    hist = np.zeros(201, int)
    hist[10], hist[200] = 1, 19
    for _, row in masks.iterrows():
        for scenario in (["base", "eligibility", "corrupt"] if row.generator == "fpp" else ["base"]):
            records.append(dict(**row, null="N2", scenario=scenario, hits=1, strict=0,
                                tests=20, hist=hist, spike_genes=10, power_hits=[1, 2, 4, 8], reason=""))
    records.extend([dict(records[0], null="N4"), dict(records[1], null="N4", reason="budget"),
                    dict(records[0], null="N3", reason="placement failed")])
    summary = nulls.summarise(tmp_path, pd.DataFrame(records), masks, cfg, False, False)
    assert summary["selected_null"] == "N2" and summary["null_quality"] == "calibrated"
    assert summary["evaluated_candidates"] == ["N2"]
    assert summary["quality"]["N4"] == "incomplete"
    assert summary["quality"]["N3"] == "unavailable"
    assert summary["quality"]["N1"] == "not_run"


def test_budget_order_and_empty_run(trial, tmp_path):
    cfg, path = trial
    folder = tmp_path / "results/E3/tables"
    folder.mkdir(parents=True)
    masks = _ladder_masks(["fpp"])
    masks.to_parquet(folder / "masks.parquet")
    masks = nulls._design(masks, "L3", False)
    path.with_name("second.h5ad").write_bytes(path.read_bytes())
    masks = pd.concat([masks, masks.assign(section_id="second")])
    methods = ["N2", "N4"]
    jobs = list(nulls._plan(tmp_path, tmp_path / "cache", masks, methods, False, "trial", False))
    nulls._prioritise(jobs, methods)
    assert [job.method for job in jobs] == ["N2"] * 6 + ["N4"] * 6
    assert [job.scenario for job in jobs[:2]] == ["base", "base"]
    assert nulls.run(tmp_path, cfg, [dict(dataset="D1", status="admitted")], seconds=0)[0] == "failed"
    summary = json.loads((tmp_path / "results/E4/tables/selection.json").read_text())
    assert summary["selected_null"] is None and summary["evaluated_candidates"] == []
