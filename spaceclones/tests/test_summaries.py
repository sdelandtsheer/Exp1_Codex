"""Tests for the independent, descriptive E3 reporting layer."""
import json
import pandas as pd
import pytest
from spaceclones.supplement import benchmark
from spaceclones.viz import mechanism_panels


def test_reports_do_not_count_repeated_classes_or_superseded_test(tmp_path):
    base = tmp_path/'results/E3/tables'
    gate = tmp_path/'results/gates/G2.json'
    base.mkdir(parents=True)
    gate.parent.mkdir(parents=True)
    gate.write_text(json.dumps({'generator':'transplant'}))
    records = []
    for i in range(3):
        for state in ['released','nuclear']:
            for test in ['T1','T2']:
                for clone in range(4):
                    for label in ['high','low','foreign','score']:
                        n = 4 if label=='foreign' else 1
                        hits = int(clone==1)
                        if state=='nuclear':
                            n = 0
                        if test=='T1':
                            n,hits = 10,10
                        records.append(dict(dataset='test',section_id=f'tissue{i}',platform='one',
                                            generator='transplant',size=100,test=test,state=state,
                                            clone=clone,hits=hits,gene_class=label,genes=10,lower=n,reject=n))
    raw = pd.DataFrame(records)
    raw.to_parquet(base/'clone_metrics.parquet',index=False)
    benchmark(tmp_path,12)
    call = pd.read_csv(base/'discoveries.tsv',sep='\t').iloc[0]
    assert call.masks == 12 and call.any_call == 3 and call.significant == 48
    sensitivity = pd.read_csv(base/'paired_sensitivity.tsv',sep='\t').set_index('contrast')
    assert sensitivity.loc['foreign minus outer thirds','difference'] == pytest.approx(.3)
    assert sensitivity.loc['released minus nuclear, score','difference'] == pytest.approx(.1)
    mechanism_panels(tmp_path,raw)
    pairs = pd.read_csv(base/'Fig4.tsv',sep='\t')
    assert len(pairs) == 6 and (pairs.masks==4).all()
    assert pairs[pairs.contrast=='Measurement'].left.mean() == pytest.approx(.175)
    assert (tmp_path/'results/E3/figures/Fig4.png').exists()
