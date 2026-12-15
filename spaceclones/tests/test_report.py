"""Check the technical-report branch in isolation without changing run state."""
from spaceclones import controller, finalise
from pathlib import Path
import shutil
import yaml
import pandas as pd


def test_recovery(tmp_path):
    root = Path(__file__).resolve().parents[1]
    for f in ('reports/ENVIRONMENT.md','requirements.txt','config.yaml','results/E0/tables/summary.tsv',
              'results/E0/tables/checks.tsv','results/E0/tables/map.tsv','results/E0/tables/reference_local.json',
              'results/EL/bibliography.tsv','results/EL/screen.json'):
        (tmp_path/f).parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(root/f,tmp_path/f)
    (tmp_path/'results/FINALISE/logs').mkdir(parents=True)
    state = controller.initialize()
    state.update(outcome='F_DATA',direction='T',verdicts={f'H{i}':'not_evaluable' for i in range(1,6)})
    state['steps']['E0']=dict(status='done')
    finalise.run(tmp_path,state,yaml.safe_load((root/'config.yaml').read_text()))
    assert not list((tmp_path/'results/FINALISE/logs').glob('*.txt'))
    pdf = tmp_path/'reports/MANUSCRIPT.pdf'
    assert pdf.read_bytes().startswith(b'%PDF')
    md = (tmp_path/'reports/MANUSCRIPT.md').read_text(encoding='utf8')
    assert len(md.split('## Abstract')[1].split('## Introduction')[0].split())<=200
    assert '37.2%' in md
    assert all(c in md for c in pd.read_csv(tmp_path/'reports/claims.tsv',sep='\t').claim)
