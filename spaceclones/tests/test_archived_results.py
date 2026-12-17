"""Check the real run if present. Synthetic and recovery tests always run."""
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results'
REPORTS = ROOT / 'reports'


def required(path):
    if not path.is_file():
        pytest.skip(f'Archive component absent: {path.name}')
    return path


def jsonfile(path):
    return json.loads(required(path).read_text(encoding="utf-8"))


def test_archived_gates_and_state():
    state = jsonfile(ROOT/'state.json')
    for gate in range(5):
        row = jsonfile(OUT/f'gates/G{gate}.json')
        for h,v in row['verdicts'].items():
            assert state['verdicts'][h] == v
    sim = pd.read_csv(OUT/'E0/tables/checks.tsv',sep='\t')
    assert sim['pass'].all() and (sim.max_error_pp<=sim.tolerance_pp).all()
    geom = pd.read_parquet(required(OUT/'E1/tables/clone_geometry.parquet'))
    for r in jsonfile(OUT/'gates/G1.json')['inputs']:
        keep = geom[geom.primary & (geom.n_cells>=25) & (geom.dataset==r['dataset'])]
        x = keep.same_clone_frac.dropna()
        assert len(x)==r['clones'] and np.isclose(x.median(),r['median'])


def test_archived_primary_reconstruction():
    folder = OUT/'E3/tables'
    gate = jsonfile(OUT/'gates/G2.json')
    f = pd.read_parquet(required(folder/'clone_metrics.parquet'))
    keys = ['dataset','section_id','test']
    checks = pd.read_csv(folder/'instrument_check.tsv',sep='\t')
    passed = checks.loc[checks.passed,keys].drop_duplicates()
    observed = f[keys].drop_duplicates()
    assert len(observed.merge(passed))==len(observed)
    # Derive available tests from the calibration table independently of G2.
    preferred = passed[passed.test.isin(['T1','T2'])].sort_values('test').drop_duplicates(keys[:2],keep='last')
    primary = f[(f.generator==gate['generator'])&(f['size']>=100)].merge(preferred,on=keys,validate='m:1')
    for r in gate['inputs']['platforms']:
        x = primary[(primary.platform==r['platform'])&(primary.state==r['state'])]
        for c in r['candidates']:
            group = x[x.gene_class==c['gene_class']]
            assert group.genes.sum()==c['tests']
            assert group.reject.sum()==c['rejections']
            assert np.isclose(group.reject.sum()/group.genes.sum(), c['rate'])
        assert r['rate']==max(c['rate'] for c in r['candidates'])
    plan = pd.read_csv(folder/'placement_coverage.tsv',sep='\t')
    masks = pd.read_parquet(folder/'masks.parquet',columns=['dataset','section_id','size','generator','clone'])
    assert not masks.duplicated().any()
    assert plan.placed.sum()==len(masks)
    assert (plan.placed<=plan.planned).all()


def test_archived_reference_coverage_and_ranks():
    folder = OUT/'E4/tables'
    calibration = pd.read_parquet(required(folder/'calibration.parquet'))
    selection = jsonfile(folder/'selection.json')
    for row in selection['rows']:
        if row['scenario']!='base':
            continue
        observed = calibration[(calibration['null']==row['null'])&
                               (calibration.platform==row['platform'])&(calibration.alpha==.05)]
        assert observed.clones.sum()==row['evaluable']
        if row['evaluable']:
            assert np.isclose(observed.positives.sum()/observed.tests.sum(),row['rate'])
    resolution = pd.read_csv(required(folder/'draw_sensitivity.tsv'),sep='\t')
    assert not resolution.mismatch.sum()
    paired = resolution[(resolution.scope=='platform')&(resolution.matched>0)]
    assert np.allclose(paired.rate_399-paired.rate_199,paired.difference)
    assert np.array_equal(paired.positives_399-paired.positives_199,paired.gained-paired.lost)
    rates = pd.read_csv(required(folder/'score_rates.tsv'),sep='\t')
    ranks = pd.read_parquet(folder/'score_sensitivity_masks.parquet')
    for row in rates.itertuples():
        matching = ranks[(ranks.status=='matched')&(ranks.platform==row.platform)&(ranks.null==row.method)]
        assert len(matching)==row.matched
        if row.matched:
            assert np.isclose(row.rate, (np.concatenate(matching.rank_199.to_list())<=10).mean())
            assert np.isclose(row.double_resolution,(np.concatenate(matching.rank_399.to_list())<=20).mean())


def test_archived_document_and_ledger():
    article = required(REPORTS/'MANUSCRIPT.md').read_text(encoding='utf-8')
    claims = pd.read_csv(REPORTS/'claims.tsv',sep='\t',keep_default_na=False)
    assert len(article.split('## Abstract')[1].split('## Introduction')[0].split())<=200
    assert claims.claim.is_unique
    for claim in claims.itertuples():
        assert claim.claim in article and claim.row
        for source in claim.source.split('|'):
            assert (OUT/source).is_file()
    for block in article.strip().split('\n\n'):
        if not block.startswith(('#','![')) and re.search(r'\d',block):
            assert block in set(claims.claim), block
    for path in [REPORTS/'MANUSCRIPT.md',REPORTS/'FINAL_REPORT.md',REPORTS/'HANDOVER.md']:
        for link in re.findall(r'\]\((?!https?://)([^)]+)\)', path.read_text(encoding='utf-8')):
            assert (REPORTS/link.split('#')[0]).is_file(),link
    pdf = (REPORTS/'MANUSCRIPT.pdf').read_bytes()
    assert pdf.startswith(b'%PDF') and pdf.rstrip().endswith(b'%%EOF')
