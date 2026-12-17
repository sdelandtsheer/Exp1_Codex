"""Resume a protocol run, saving decisions atomically after each step."""
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import sys
import time
import traceback

import yaml
from .budget import remaining

ROOT = Path(__file__).resolve().parents[2]
ORDER = 'SETUP E0 DATA G0 E1 G1 E2 E3 G2 EL2 E4 G3 E5 E6 G4 EL4 E7 EXTENDED SOURCE FINALISE'.split()
NA = 'not_evaluable'


def now():
    return datetime.now(timezone.utc)


def initialize():
    return dict(protocol_version='2.0',started=now().isoformat(),steps={},flags={},
                budget=dict(core_hours_used=0,wall_hours_used=0))


def save(root,state):
    t = now()
    state['updated']=t.isoformat()
    state['budget']['wall_hours_used']=(t-datetime.fromisoformat(state['started'])).total_seconds()/3600
    state['budget']['core_hours_used']=sum(s.get('core_hours',0) for s in state['steps'].values())
    path = root/'state.json'
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(state,indent=2,ensure_ascii=False),encoding='utf8')
    tmp.replace(path)


def setup(root):
    import platform
    import psutil
    import scipy
    import numpy
    import importlib.metadata as md
    import subprocess
    pins = sorted(f"{p.name}=={p.version}" for p in md.distributions() if p.name)
    gpu = 'unavailable'
    if shutil.which('nvidia-smi'):
        gpu = subprocess.run(['nvidia-smi','--query-gpu=name,memory.total','--format=csv,noheader'],
                             text=True,capture_output=True,timeout=10).stdout.strip()
    report = f"""# Computing environment

{platform.platform()} · Python {platform.python_version()} · {psutil.cpu_count()} logical processors  
RAM {psutil.virtual_memory().total} bytes · Free disk {shutil.disk_usage(root).free} bytes  
GPU {gpu} · Rscript {'present' if shutil.which('Rscript') else 'absent'}

## Resolved packages

"""
    (root/'reports/ENVIRONMENT.md').write_text(report+'\n'.join('    '+p for p in pins)+'\n',encoding='utf8')


def assemble(root):
    from .admission import ORDER as datasets, FIELDS
    paths = [root/f'results/DATA/tables/{dataset}.json' for dataset in datasets]
    rows = [json.loads(p.read_text(encoding='utf8')) for p in paths if p.exists()]
    with (root/'results/admission.tsv').open('w',encoding='utf8',newline='') as f:
        writer = csv.DictWriter(f,FIELDS,delimiter='\t',extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return rows


def step(root,name,state,cfg,seconds):
    flags = state['flags']
    v = state['verdicts']
    seed = cfg['seed']
    if name=='SETUP':
        setup(root)
    elif name=='E0':
        from . import toy
        flags.update(toy.run(root,cfg))
        if flags.get('toy_port_failed'):
            raise RuntimeError('Regression mismatch')
    elif name=='DATA':
        from . import admission
        if state.get('rebuild'):
            for entry in assemble(root):
                if entry['status'].startswith('admitted'):
                    dataset = entry['dataset']
                    replay = admission.admit(root,cfg,dataset)
                    for column in ('sections','cells','eligible'):
                        if int(replay[column])!=int(entry[column]):
                            raise ValueError(f'Admission drift in {dataset}, {column}')
        admission.run(root,cfg)
        rows = assemble(root)
        return ('done' if len(rows)==len(admission.ORDER) else 'partial'),f'{len(rows)} admission decisions'
    elif name.startswith('G'):
        from . import gates
        if name=='G0':
            assemble(root)
            output = gates.g0(root,state)
        elif name=='G1':
            output = gates.g1(root,state,seed)
        elif name=='G2':
            output = gates.g2(root,state,seed)
        elif name=='G3':
            output = gates.g3(root,state)
        else:
            output = gates.g4(root,state,remaining(cfg,state,'E7')>=cfg['budget_wall_hours']*3600*.92*.05)
        return 'done',str(output['branch'])
    elif name.startswith('EL'):
        screen = root/'results/EL/screen.json'
        if screen.exists():
            flags['preempted']=json.loads(screen.read_text(encoding='utf8'))['preempted']
            return 'done','See archived searches and screening log'
        return 'skipped','No search record'
    elif name=='EXTENDED':
        from . import draw_sensitivity
        # Additional §9 diagnostics cannot change any gate or borrow the reserve.
        return draw_sensitivity.run(root,cfg,min(seconds,remaining(cfg,state,'E4')))
    elif name=='SOURCE':
        from . import source_sensitivity
        if remaining(cfg,state,'E5')<=0:
            return 'skipped','No E5 budget remaining'
        return source_sensitivity.run(root,cfg)
    elif name=='FINALISE':
        from . import finalise
        finalise.run(root,state,cfg)
    else:
        rows = [r for r in assemble(root) if r['status'].startswith('admitted')]
        if name=='E1':
            from . import census
            count = census.run(root,cfg,rows)
            return 'done',f'{count} primary clone records'
        if name=='E2':
            from . import spill
            count = spill.run(root,cfg,rows)
            flags['no_foreign_genes']=not count
            return ('done' if count else 'skipped'),f'{count} sections with evaluable foreign signals'
        if name=='E3':
            from . import benchmark
            scale = root/'results/E3/tables/scale.json'
            if state.get('rebuild') and scale.exists():
                locked = json.loads(scale.read_text(encoding='utf8'))
                if locked['seed']!=seed or locked['level'] not in benchmark.LEVELS:
                    raise ValueError('Saved schedule is incompatible with the run')
                cfg = dict(cfg,replay_level=locked['level'])
            return benchmark.run(root,cfg,rows,seconds,not flags['no_foreign_genes'])
        if name=='E4':
            from . import nulls
            src = root/'results/E3/tables/comparator.parquet'
            if src.exists():
                shutil.copyfile(src,root/'results/E4/tables/comparator.parquet')
            return nulls.run(root,cfg,rows,reduced=v['H2']=='refuted',seconds=seconds,
                             use_foreign=not flags['no_foreign_genes'])
        if name=='E5':
            from . import reanalysis
            return reanalysis.run(root,cfg,rows,flags['selected_null'])
        if name=='E6':
            import pandas as pd
            pd.DataFrame([dict(study='D5',retention=None,reason='No independent two-line reference'),
                          dict(study='D6',retention=None,reason='Below admission threshold')]).to_csv(
                root/'results/E6/tables/retention.tsv',sep='\t',index=False)
            return 'skipped','No qualifying real positive control'
        if name=='E7':
            from . import applications
            return applications.run(root,cfg,rows,flags['selected_null'])
    return 'done',''


def enabled(name,state):
    v = state['verdicts']
    route = state.get('route')
    if name=='E1':
        return route=='FULL'
    if name in ('E2','E3'):
        return route in ('FULL','NO_CLONES')
    if name=='E4':
        return v['H2']!=NA
    if name=='E5':
        return route=='FULL' and v['H2'] in ('supported','inconclusive')
    if name=='E6':
        return state['steps']['E4']['status']!='skipped'
    if name=='E7':
        return state['steps']['G4'].get('note')=='E7'
    if name=='EXTENDED':
        return state['steps'].get('E4',{}).get('status') in ('done','partial')
    if name=='SOURCE':
        return state['steps'].get('E5',{}).get('status')=='done'
    return True

def fallback(root,state):
    files = [root/'state.json',root/'results/admission.tsv',*sorted((root/'results/gates').glob('*.json')),
             root/'reports/DEVIATIONS.md']
    (root/'reports/FINAL_REPORT.md').write_text('# Recovery report\n\n'+'\n\n'.join(
        f'## {p.name}\n\n'+p.read_text(encoding='utf8',errors='replace') for p in files if p.exists()),
        encoding='utf8')


def run(root=ROOT,until='FINALISE',refresh=False):
    for name in ORDER:
        for folder in ('tables','figures','logs'):
            (root/'results'/name/folder).mkdir(exist_ok=True,parents=True)
    (root/'reports').mkdir(exist_ok=True)
    path = root/'state.json'
    state = json.loads(path.read_text(encoding='utf8')) if path.exists() and not refresh else initialize()
    if refresh:
        state['rebuild']=True
        cfg_tag=state['started'].replace(':','-')
    else:
        cfg_tag=state.get('cache_tag','')
    state['cache_tag']=cfg_tag
    steps = state['steps']
    state.setdefault('verdicts',{f'H{i}':NA for i in range(1,6)})
    for k,value in dict(synthetic_shapes_only=False,no_foreign_genes=True,corrections_sufficient=NA,
                        null_quality=NA,selected_null=None,too_conservative=NA,preempted=False).items():
        state['flags'].setdefault(k,value)
    state.setdefault('direction',None)
    state.setdefault('outcome',None)
    try:
        cfg = yaml.safe_load((root/'config.yaml').read_text(encoding='utf8'))
        cfg['cache_tag']=cfg_tag
        for name in ORDER[:ORDER.index(until)+1]:
            if name=='FINALISE':
                break
            previous = steps.get(name,{})
            if previous.get('status') in ('done','skipped','failed','partial'):
                continue
            if previous.get('interruptions',0)>=1:
                previous.update(status='partial',note='Repeated interruption')
                save(root,state)
                continue
            acquired = name=='DATA' and len(assemble(root))==12
            rec = steps[name]=dict(attempts=0,status='running',core_hours=previous.get('core_hours',0),
                        interruptions=int(bool(previous) and not acquired),
                        started=previous.get('started',now().isoformat()),note='')
            save(root,state)
            seconds = remaining(cfg,state,name)
            if seconds<=0:
                if 'G2' not in steps:
                    state.update(outcome='F_BUDGET',direction='T')
                rec.update(status='skipped',note='Experiment budget exhausted')
            elif not enabled(name,state):
                rec.update(status='skipped',note='Gate conditions unmet')
            else:
                print(now(),name,flush=True)
                for attempt in range(1,4):
                    rec['attempts']=attempt
                    begin=time.process_time()
                    try:
                        result = step(root,name,state,cfg,seconds)
                        rec['status'],rec['note']=result or ('done','')
                        break
                    except Exception as exc:
                        rec.update(status='failed',note=str(exc))
                        (root/f'results/{name}/logs/attempt-{attempt}.txt').write_text(traceback.format_exc(),encoding='utf8')
                        traceback.print_exc()
                    finally:
                        rec['core_hours']+=(time.process_time()-begin)/3600
            rec['finished']=now().isoformat()
            if name=='DATA' and previous.get('started'):
                # Externally scheduled concurrent downloads and loaders were
                # not direct child processes. Charge an auditable upper bound.
                elapsed = (now()-datetime.fromisoformat(rec['started'])).total_seconds()
                import os
                rec['core_hours']=max(rec['core_hours'],elapsed*(os.cpu_count() or 1)/3600)
                rec['note']+=' (conservative CPU bound for concurrent admission)'
            if name=='E2' and rec['status']=='failed':
                state['flags']['no_foreign_genes']=True
            save(root,state)
            if rec['status']=='failed' and (name=='SETUP' or name.startswith('G')):
                state.update(outcome='F_INTERNAL',direction='T')
                break
    except Exception:
        (root/'results/FINALISE/logs/controller.txt').write_text(traceback.format_exc(),encoding='utf8')
        state.update(outcome='F_INTERNAL',direction='T')
    if until=='FINALISE' or state.get('outcome')=='F_INTERNAL':
        rec = steps['FINALISE']=dict(attempts=0,status='running',core_hours=0,note='')
        for attempt in range(1,4):
            rec['attempts']=attempt
            begin=time.process_time()
            save(root,state)
            try:
                step(root,'FINALISE',state,cfg,0)
                rec.update(status='done',note='Reports regenerated')
                break
            except Exception:
                (root/f'results/FINALISE/logs/attempt-{attempt}.txt').write_text(traceback.format_exc(),encoding='utf8')
                traceback.print_exc()
                rec.update(status='failed',note='Fallback report')
            finally:
                rec['core_hours']+=(time.process_time()-begin)/3600
        save(root,state)
        if rec['status']=='failed':
            fallback(root,state)
        else:
            (root/'results/run.json').write_text(json.dumps(state,indent=2),encoding='utf8')
    return state
