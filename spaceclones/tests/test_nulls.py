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
