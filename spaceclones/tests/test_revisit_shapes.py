import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spaceclones import revisit_shapes as rs
from spaceclones.tests import Design


def _records():
    rows = [
        ("M1", "S1", "clade_100", "c0", 100),
        ("M1", "S3", "clade_25", "c1", 108),
        ("M1", "S2", "clade_25", "c2", 108),
        ("M1", "S2", "clade_25", "c1", 108),
        ("M1", "S2", "clone_id", "z", 101),
        ("M1", "S3", "clone_id", "t", 410),
        ("M2", "S4", "clade_100", "d", 420),
        ("M2", "S5", "clade_25", "d", 422),
    ]
    return pd.DataFrame(rows, columns=rs.IDENTITY[1:] + ["n_cells"]).assign(dataset="D2")


def test_source_selection_by_record_and_mouse():
    result = rs.templates(_records().iloc[::-1]).set_index("template")
    assert result.loc["O100", "clone_id"] == "c0"
    assert result.loc["O400", "label"] == "clone_id"
    assert result.loc["A100-M1-1", "section_id"] == "S2"
    assert result.loc["A100-M1-1", "clone_id"] == "c1"
    assert result.loc["A100-M1-2", "clone_id"] == "c2"
    assert "A400-M1-1" not in result.index
    assert result.loc["A400-M2-1", "section_id"] != result.loc["A400-M2-2", "section_id"]
    assert result.loc[result.role == "alternate"].label.str.startswith("clade_").all()


def test_source_identity_and_uniqueness_are_required():
    with pytest.raises(ValueError, match="Duplicated"):
        rs.templates(pd.concat([_records(), _records()]))
    frame = _records()
    frame.loc[1, "n_cells"] = 100
    with pytest.raises(ValueError, match="unique primary"):
        rs.templates(frame)


def test_strata_include_unplaced_sizes_and_skip_nuclear():
    rows = [dict(dataset="A", section_id=f"a{i}", size=100, test="T1" if i else "T2")
            for i in range(8)]
    primary = dict(state="released", platform="x", gene_class="score", exact_strata=rows)
    gate = dict(generator="transplant", inputs=dict(platforms=[primary, dict(state="nuclear")]))
    strata = rs._strata(gate)
    assert len(strata) == 16 and strata.original_support.sum() == 8
    assert strata[strata.section_id == "a0"].test.tolist() == ["T2", "T2"]
    assert not strata[strata["size"] == 400].original_support.any()


def test_expected_placement_failure_only():
    class Failed:
        def place(self, *args):
            raise rs.PlacementError(self.error)

    section = Failed()
    section.error = "All requested templates rejected"
    assert rs._place(section, None, 100, 1, 200).shape == (0, 100)
    section.error = "Source missing"
    with pytest.raises(rs.PlacementError, match="Source missing"):
        rs._place(section, None, 100, 1, 200)


def _table():
    rows = [("a", "One", 200, .3, .04), ("a", "Two", 40, .1, .04),
            ("b", "One", 0, np.nan, .05), ("b", "Two", 20, .5, .05),
            ("c", "One", 0, np.nan, .07), ("c", "Two", 0, np.nan, .07)]
    return pd.DataFrame([dict(platform="example", size=100, role="alternate", dataset="D2",
                              section_id=sid, test="T1", requested=200, placed=n, tests=n*10,
                              reject=round(n*10*rate) if n else 0, template=shape,
                              rate=rate, scattered_rate=control)
                         for sid, shape, n, rate, control in rows])


def test_hierarchical_average_and_support_changes():
    tables = rs.summaries(_table())
    row = tables["by_size"].iloc[0]
    assert row.sections == 2 and row.templates_used == 2 and row.common_templates == 1
    assert row.target_sections == 3 and row.planned_pairs == 6 and row.supported_pairs == 3
    assert row.requested == 1200 and row.placed == 260
    assert row.rate == pytest.approx((.2+.5)/2)
    assert row.scattered_rate == pytest.approx((.04+.05)/2)
    assert row.difference == pytest.approx(.305)
    omit = tables["omissions"].set_index("omitted")
    assert bool(omit.loc["Two", "sections_changed"])
    assert not bool(omit.loc["One", "sections_changed"])
    assert omit.loc["Two", "rate"] == .3
    assert omit.loc["Two", "scattered_rate"] == .04
    assert pd.isna(tables["by_section"].set_index("section_id").loc["c", "rate"])


def test_infeasibility_is_never_zero_rejection():
    frame = _table().query("placed == 0")
    row = rs.summaries(frame)["by_size"].iloc[0]
    assert row.templates_used == 0 and row.placed == 0
    assert pd.isna(row.rate) and pd.isna(row.scattered_rate) and pd.isna(row.reaches_15)


def test_score_validation_rejects_mask_and_direction_drift():
    ix = np.array([[0, 1], [1, 2]])
    masks = pd.DataFrame(dict(indices=list(ix), seed=13, clone=[0, 1]))
    counts = pd.DataFrame(dict(genes=[2, 2], reject=[1, 0], lower=[1, 0], strict=[0, 0]))
    metrics = counts.assign(seed=13, clone=[0, 1])
    rs._check_archive(ix, counts, masks, metrics, 13)
    with pytest.raises(ValueError, match="mask differs"):
        rs._check_archive(ix[::-1], counts, masks, metrics, 13)
    with pytest.raises(ValueError, match="counts differ"):
        rs._check_archive(ix, counts, masks, metrics.assign(lower=0), 13)


@pytest.mark.parametrize("test", ["T1", "T2"])
def test_known_null_all_ties_and_extreme_counts(test):
    class Sample:
        n = 120
        ids = np.arange(n)
        xy = np.random.default_rng(42).normal(size=(n, 2))

        def draw(self, n, m, seed):
            rng = np.random.default_rng(seed)
            return np.array([rng.choice(self.n, n, replace=False) for _ in range(m)])

    x = np.arange(120)
    values = sparse.csc_matrix(np.column_stack([np.ones(120), x]))
    ix = np.array([x[:30], x[45:75], x[-30:]])
    design = Design(Sample(), 30, 5123, [test])
    result = rs._score(ix, design, values, test, 5123)
    assert result.reject.tolist() == [1, 0, 1]
    assert result.lower.tolist() == [1, 0, 0]
