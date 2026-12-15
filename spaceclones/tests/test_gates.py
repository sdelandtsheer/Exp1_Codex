import json
import pandas as pd
import numpy as np
from spaceclones import gates
from spaceclones.controller import initialize
from spaceclones.budget import remaining


def test_decisions():
    assert gates.decision([])==gates.NA
    assert gates.decision([.15])==gates.MAYBE
    assert gates.decision([.15,.15])==gates.YES
    assert gates.decision([.15,.1499])==gates.MAYBE
    assert gates.decision([.075,.075])==gates.NO
    assert gates.decision([.075,.075001])==gates.MAYBE


def test_gates(tmp_path):
    root = tmp_path
    base = root/'results/E3/tables'
    base.mkdir(parents=True)
    state = initialize()
    state['verdicts']={}
    state['steps']['E3']={'status':'done'}
    state['flags']['no_foreign_genes']=False
    pd.DataFrame([dict(dataset='S1',status='admitted',flags='',clones=0)]).to_csv(
        root/'results/admission.tsv',sep='\t',index=False)
    assert gates.g0(root,state)['branch']=='NO_CLONES'
    assert gates.g1(root,state,1)['branch']=='fpp'
    rows = []
    for plat in ['P','Q']:
        for section in ['A','B','C']:
            for name,r in [('score',.15),('foreign',.1),('high',.05)]:
                for status,factor in [('released',1),('nuclear',.2)]:
                    rows.append(dict(dataset='S1',section_id=plat+section,platform=plat,state=status,
                        test='T2',generator='fpp',size=100,clone=0,gene_class=name,reject=round(100*factor*r),genes=100))
    data = pd.DataFrame(rows)
    data.assign(alpha=.05).to_parquet(base/'fpr.parquet')
    data.to_parquet(base/'clone_metrics.parquet')
    assert gates.g2(root,state,1)['branch']=='full'
    assert state['verdicts']['H2']==gates.YES and state['verdicts']['H3']==gates.YES
    assert state['flags']['corrections_sufficient']
    assert gates.direction(state)=='W'
    state['flags']['null_quality']='calibrated'
    assert gates.direction(state)=='C'
    state['flags']['corrections_sufficient']=False
    assert gates.direction(state)=='A'
    state['verdicts']['H3']=gates.NA
    assert gates.direction(state)=='B'
    state['verdicts']['H2']=gates.NO
    assert gates.direction(state)=='D'
    state['outcome']='F_E3'
    assert gates.direction(state)=='T'


def test_reserve():
    state = initialize()
    cfg = dict(budget_shares=dict(E0=.1,E1=.9),budget_wall_hours=10,budget_core_hours=6000,finaliser_reserve=.1)
    assert np.isclose(remaining(cfg,state,'E0'),3240)
    state['budget']['wall_hours_used']=9
    assert remaining(cfg,state,'E1')==0
