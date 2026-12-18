"""M0 checks run offline with no local caches or historical study imports."""
import hashlib
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse


HERE = Path(__file__).resolve().parents[1] / "audit"


def module(name):
    spec = importlib.util.spec_from_file_location(name, HERE / (name+".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


audit = module("sections")
rec = module("reconcile")
panels = module("panels")
prov = module("provenance")


def test_ordered_identity_and_streaming():
    ids = ["a","b","c"]
    assert audit.ids_digest(ids) == hashlib.sha256(b"a\nb\nc").hexdigest()
    assert audit.ids_digest(ids[::-1]) != audit.ids_digest(ids)
    for bad in [["a","a"],["a\nb"]]:
        with pytest.raises(ValueError):
            audit.ids_digest(bad)
    x = sparse.csr_matrix([[0,1],[1,0],[1,1]])
    genes = ["y","z"]
    ref = audit.count_hash([x],3,genes)
    assert ref == audit.count_hash([x[:1],x[1:].astype(float)],3,genes)
    assert ref != audit.count_hash([x],3,genes[::-1])
    assert ref != audit.count_hash([x[[0,2,1]]],3,genes)
    assert ref != audit.count_hash([x.T.tocsr()],3,genes,"CSC")
    for bad in (x[:2],x/2,-x):
        with pytest.raises(ValueError):
            audit.count_hash([bad],3,genes)


def test_missing_ranges_are_not_silently_zero_filled(tmp_path):
    path = tmp_path/"p.zip.4-7.bin"
    path.write_bytes(b"abcd")
    cache = audit.CachedZip([path])
    with pytest.raises(ValueError):
        cache.read(5)
    cache.seek(-4,2)
    assert cache.read()==b"abcd"
    path.write_bytes(b"abc")
    with pytest.raises(ValueError):
        audit.CachedZip([path])


def test_two_hop_reference_and_isolate():
    edge = sparse.diags(np.ones(6),1,shape=(7,7),format="csr")
    adj = sparse.block_diag([edge+edge.T, np.zeros((1,1))],format="csr")
    labels = np.array(["a","a","a","a","b","b","b","a"])
    assert panels.interior(adj,labels).tolist()==[True,True,False,False,False,False,True,False]


def test_rates_and_denominators():
    row = pd.DataFrame([dict(rej_units="[1,0]",tests_units="[1,2]",fpr05=1/3,n_tests=3)])
    assert rec.archive_counts(row).positives.tolist()==[1]
    for bad in [row.assign(n_tests=2),row.assign(rej_units="[2,0]"),row.assign(fpr05=.4)]:
        with pytest.raises(ValueError):
            rec.archive_counts(bad)
    assert rec.finite_denominator([1/58450,345/58450],60000).tolist()==[58450]
    assert len(rec.finite_denominator([.5],60000))>1
    with pytest.raises(ValueError):
        rec.integer(.5)


def test_shared_sections_and_donors():
    sections = rec.tab(HERE/"sections.tsv")
    assert len(sections)==136 and not sections.duplicated(["study","dataset","section_id"]).any()
    x = sections[(sections.study=="Codex")&sections.codex_e3]
    c = sections[(sections.study=="Claude")&sections.claude_e3]
    assert (len(x),len(c),len(set(x.section_id)&set(c.section_id)))==(33,15,8)
    pairs = rec.tab(HERE/"crosswalk.tsv")
    common = pairs[pairs.codex_e3]
    assert common.eligibility.sum()==3
    same = common[(common.native_coordinates=="True") & common.eligibility]
    assert set(same.section_id)=={"GSM7780153","GSM7780154"}
    assert same.barcodes.all() and (same.counts=="True").all()
    assert same.codex_eligible.tolist()==[62755,34805]
    assert x[x.section_id.isin(same.section_id)].donor_key.nunique()==1
    assert x[x.dataset=="D2"].donor.tolist()==["M1"]*3
    assert x[x.platform=="Slide-tags"].donor.tolist()==["SPC-11"]*3
    assert set(x[x.dataset=="S1"].donor)=={"L1","L3","L5"}
    no_id = sections[sections.donor=="unknown"]
    assert len(no_id)>0 and (no_id.donor_key=="unknown").all()


def test_source_and_headline_coverage():
    prov.check_inputs()
    checked = list(prov.codex_claims())+list(prov.claude_claims())
    assert len(checked)==602 and sum(r["used_in_paper"] for r in checked)==376
    ledger = rec.tab(HERE/"reconciliation.tsv")
    headline = rec.tab(HERE.parent/"headlines.tsv")
    source = ledger[ledger.headline_line!=""].copy()
    source["headline_line"] = source.headline_line.astype(int)
    source = source.sort_values("headline_line")
    assert source.headline_line.tolist()==list(range(2,len(headline)+2))
    np.testing.assert_allclose(source.estimate,headline.value,rtol=0,atol=6e-11)
    profiles = rec.tab(HERE/"panels.tsv")
    use = profiles[profiles.in_sum]
    assert use.groupby(["section_id","study"]).neighbour_type.nunique().tolist()==[2,4,2,4]
    for _,section in use.groupby("section_id"):
        assert len(set(section[section.study=="Claude"].gene)&set(section[section.study=="Codex"].gene))==10
    templates = rec.tab(HERE/"claude_templates.tsv")
    bank = templates[(templates.dataset=="D6") & (templates.size_class==100)]
    assert (len(bank),bank.points.min(),bank.points.max(),(bank.points==100).sum())==(13,50,148,0)
    chosen = rec.tab(HERE/"codex_templates.tsv")
    assert chosen[chosen.requested==100].sample_id.tolist()==["M3"]
