"""Use only synthetic XML, graphs and feature summaries."""
import io
import zipfile

import numpy as np
import pandas as pd
import pytest

from spaceclones import revisit_fidelity as audit


def test_exhaustive_known_null():
    check = audit.exact_null()
    assert check["passed"] and check["permutations"] == 720
    assert np.isclose(check["mean"], -0.2)
    assert 0 < check["rejection"] <= check["alpha"]


def test_isolates_and_scaling():
    x = np.array([[1., 3.], [2., 2.], [3., 1.], [999., 999.]])
    edges = np.array([[0, 1], [1, 2]])
    score, n = audit.edge_moran(x, edges)
    rescaled, _ = audit.edge_moran(7*x + 5, edges[:, ::-1])
    assert n == 3
    np.testing.assert_allclose(score, rescaled)
    np.testing.assert_allclose(score, 0)
    with pytest.raises(ValueError, match="Constant"):
        audit.edge_moran(np.ones_like(x), edges)


def test_three_siblings_and_boundary():
    tree = dict(edges={"r":["a", "b"], "a":["c", "d", "e"], "b":[], "c":[], "d":[], "e":[]},
                nodes={k:dict(time=t) for k,t in zip("rabcde",[0,25,35,35,35,35])})
    names = ["d","b","e","c"]
    pairs, info = audit.tree_pairs(tree, names)
    assert {tuple(sorted(pair)) for pair in pairs} == {(0,2), (0,3), (2,3)}
    assert info["near_cut_pairs"] == 3
    tree["nodes"]["e"]["time"] = 36
    with pytest.raises(ValueError, match="contemporaneous"):
        audit.tree_pairs(tree, names)


def test_precision_is_distinct_from_strict_ranking():
    raw = pd.Series([.021, .023, .024])
    table = pd.DataFrame(dict(gene=audit.TARGETS, published=[.02]*3, spatial=raw, lineage=[.3,.1,.2]))
    assert audit._precision(np.array([.07, .39, .2, 0])) == 2
    assert audit._compare(table, "published", "spatial", 2)["concordant"] == 3
    assert audit._compare(table, "published", "spatial")["concordant"] == 0
    assert not audit._rank(table, "published", "lineage", "published")["both_pass"]
    assert audit._rank(table, "unrounded", "lineage", "spatial")["both_pass"]
    assert audit._rank(table.iloc[1:], "missing", "lineage", "spatial")["both_pass"] is None


def _literal_package(extra=""):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w") as archive:
        archive.writestr("xl/workbook.xml",
            '<top xmlns:r="key"><sheet name="S26 summary" r:id="idx"/></top>')
        archive.writestr("xl/_rels/workbook.xml.rels",
            '<r><x Id="idx" Target="worksheets/sheet4.xml"/></r>')
        archive.writestr("xl/sharedStrings.xml", "<strings><si><t>feature</t></si></strings>")
        archive.writestr("xl/worksheets/sheet4.xml", '<top><sheetData><row><c r="A1" t="s"><v>0</v>'
                         f'</c><c r="B1">{extra}<v>0.1</v></c></row></sheetData></top>')
    return stream.getvalue()


def test_literal_text_only():
    records, sheet = audit._worksheet(_literal_package())
    assert sheet == "S26 summary" and records == [{"A":"feature","B":"0.1"}]
    with pytest.raises(ValueError, match="Formula fields"):
        audit._worksheet(_literal_package("<f>1</f>"))
    with pytest.raises(ValueError, match="Non-literal"):
        audit._xml(b'<!DOCTYPE x><x/>')
