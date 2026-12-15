"""Run, check and summarize E0 without treating overlapping masks as replicates."""
import json
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from . import sim, sim_reference as r


def run(root, cfg, reuse=False):
    base = root/'results/E0'
    out = base/'tables'
    log = base/'logs/reference.log'
    if not reuse:
        with log.open('wb') as f:
            subprocess.run([sys.executable,str(Path(r.__file__))],stdout=f,check=True)
    raw = log.read_bytes()
    text = raw.decode('utf-16' if raw.startswith(b'\xff\xfe') else 'utf8')
    obs = json.loads(text[text.index('{'):])
    (out/'reference_local.json').write_text(json.dumps(obs,indent=2))
    exp = json.loads((root.parent/'toy_reference_expected.json').read_text())
    same = (np.__version__,scipy.__version__)==('2.5.3','1.18.1')
    assert exp['labels']==obs['labels']
    checks = []
    for a in r.ARCH:
        for key, group in exp[a].items():
            tol = 0 if same else 3 if key.startswith('naive') else 6
            checks.append(['reference',a,key,float(abs(np.array(group)-obs[a][key]).max()),tol])
    if not reuse:
        sim.run(root,cfg['seed'])
    df = pd.read_parquet(out/'tissues.parquet')
    rng = np.random.default_rng(cfg['seed'])
    weights = rng.multinomial(r.R, np.full(r.R,1/r.R),cfg['bootstrap_draws'])/r.R
    rows = []
    for key,group in df.groupby(['arch','genes','kind','rho','size','effect']):
        for name in ['naive','first','scattered','geometry','scattered_first','lower','paired_difference']:
            x = (group['first'].astype(float)-group.geometry if name=='paired_difference' else group[name]).to_numpy(float)
            if np.isnan(x).all():
                continue
            lo,hi = np.quantile(weights @ x,[.025,.975])
            rows.append((*key,name,len(x),x.mean(),lo,hi))
    summary = pd.DataFrame(rows,columns='arch genes kind rho size effect method tissues rate lo hi'.split())
    summary.to_csv(out/'summary.tsv',sep='\t',index=False)
    for a in r.ARCH:
        tab = summary.query('arch==@a and effect==0').set_index(['genes','kind','rho','size','method'])
        for key, ref in obs[a].items():
            if 'power' in key:
                method = 'geometry' if 'geometry' in key else 'first'
                rates = summary.query('arch==@a and method==@method and genes==5 and kind=="10x" and rho==0.1 and size==100').sort_values('effect').rate.values
            else:
                method = 'scattered_first' if 'scattered' in key else 'geometry' if 'geometry' in key else 'naive'
                conditions = [(.1,n) for n in r.SIZES] if 'size' in key else [(v,100) for v in r.RHOS]
                rates = np.array([[tab.loc[(g,k,v,n,method),'rate'] for v,n in conditions] for g,k in r.GENES])
            checks.append(['port',a,key,float(abs(np.round(100*rates,1)-ref).max()),1.5])
    tests = pd.DataFrame(checks,columns='step arch metric max_error_pp tolerance_pp'.split())
    tests['pass'] = tests.max_error_pp<=tests.tolerance_pp
    tests.to_csv(out/'checks.tsv',sep='\t',index=False)
    return {flag: not bool(tests[tests.step==step]['pass'].all()) for step,flag in
            [('reference','toy_env_drift'),('port','toy_port_failed')]}
