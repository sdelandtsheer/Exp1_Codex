"""Null-clone experiment. Keep clone-level sufficient summaries for gate bootstraps."""
from pathlib import Path
import json
import time
import hashlib
import numpy as np
import pandas as pd
from scipy import sparse, stats
from .clones import Sampler, PlacementError
from .tests import Design, membership
from .spill import foreign

TESTS = ['T1','T2','T3','T4','T5','T6']
LEVELS = {'L3': ([25,100,400,1600],['scattered','fpp','fpp25','fpp50','transplant'],200,5),
          'L2': ([25,100,400],['scattered','fpp','transplant'],200,3),
          'L1': ([100,400],['scattered','transplant'],100,2)}


def key(seed,*fields):
    """Stable substreams independent of execution order."""
    return int.from_bytes(hashlib.sha256(repr((seed,*fields)).encode()).digest()[:4],'little')


def moran(x,graph):
    total = graph.sum()
    mu = np.asarray(x.mean(0)).ravel()
    deg = np.asarray(graph.sum(0)).ravel()
    centered = np.asarray(x.multiply(graph@x).sum(0)).ravel()-2*mu*(deg@x)+total*mu**2
    ss = np.asarray(x.multiply(x).sum(0)).ravel()-x.shape[0]*mu**2
    return x.shape[0]*centered/np.maximum(ss*total,1e-20)


class Section:
    def __init__(self,path,seed,use_foreign=True):
        import anndata as ad
        self.path = path
        self.dataset = path.parent.name
        self.adata = a = ad.read_h5ad(path)
        self.id = dict(dataset=self.dataset,section_id=path.stem,platform=str(a.uns['platform']))
        self.seed = key(seed,self.dataset,path.stem)
        self.s = s = Sampler(a,a.obs.eligible.to_numpy(bool))
        matrix = a.layers.get('counts',a.X)
        self.raw = sparse.csc_matrix(matrix) if sparse.isspmatrix_csc(matrix) else sparse.csr_matrix(matrix)
        self.foreign = foreign(a,path) if use_foreign else {}
        self.foreign = {k:np.asarray(v,int) for k,v in self.foreign.items() if len(v)}
        adj = a.obsp['spatial_connectivities'][s.ids].tocoo()
        types = a.obs.cell_type.astype('string').fillna('').to_numpy(str)
        keep = types[s.ids[adj.row]]!=types[adj.col]
        self.hetero = sparse.csr_matrix((adj.data[keep],(adj.row[keep],adj.col[keep])),shape=adj.shape)
        # A section may have more than a hundred million nonzeros. Never
        # materialize the full squared or graph-smoothed matrix.
        block = self.raw if s.n==a.n_obs else self.raw[s.ids]
        block = block.tocsc()
        nnz = np.zeros(block.shape[1],int)
        v = np.zeros(block.shape[1])
        for i in range(0,block.shape[1],128):
            part = block[:,i:i+128].astype(float)
            nnz[i:i+128] = np.asarray((part>0).sum(0)).ravel()
            v[i:i+128] = np.asarray(part.power(2).sum(0)).ravel()/s.n-(np.asarray(part.sum(0)).ravel()/s.n)**2
        self.genes = np.flatnonzero((nnz>=20)&(v>1e-10))
        if not len(self.genes):
            raise PlacementError('No testable genes')
        mi = np.concatenate([moran(block[:,self.genes[i:i+128]].tocsr().astype(float),s.graph)
                             for i in range(0,len(self.genes),128)])
        fg = np.isin(self.genes,np.concatenate(list(self.foreign.values()) or [[]]))
        order = np.flatnonzero(~fg)
        order = order[np.argsort(mi[order],kind='stable')]
        labels = np.where(fg,'foreign','middle').astype('U12')
        third = len(order)//3
        if third:
            labels[order[:third]] = 'low'
            labels[order[-third:]] = 'high'
        self.classes = np.r_[labels,np.full(len(self.foreign),'score',dtype='U12')]
        self.names = list(a.var_names[self.genes])+['sum_'+str(k) for k in self.foreign]
        self.mi = mi

    def features(self,state):
        x = self.raw if state=='released' else sparse.csr_matrix(self.adata.layers[state])
        scores = [sparse.csr_matrix(x[:,v].sum(1)) for v in self.foreign.values()]
        if not scores:
            return x[:,self.genes].tocsc()
        return sparse.hstack([x[:,self.genes],*scores],format='csc')

    def instrument(self):
        seed = key(self.seed,'instrument')
        ix = self.s.draw(100,200,seed)
        design = Design(self.s,100,key(seed,'bank'),TESTS)
        _,values = design.evaluate(ix,self.features('released')[:,:len(self.genes)],self.hetero,seed)
        for t in TESTS:
            p = values.get(t)
            rate = float((p<=.05).mean()) if p is not None else np.nan
            passed = .03<=rate<=.07
            finite = p is not None and np.isfinite(p).all()
            if not finite and p is not None:
                raise ValueError(f'Non-finite {t} p-values')
            yield dict(**self.id,test=t,rate=rate,passed=passed,seed=seed,
                       diagnostic='pass' if passed else 'not estimable' if p is None else 'outside band; check ties and null discreteness',
                       mc_floor={'T2':2/200,'T3':1/12001,'T4':1/200}.get(t,0),
                       genes=len(self.genes),clones=len(ix),tests=p.size if p is not None else 0,
                       ties_at_one=float((p==1).mean()) if p is not None else np.nan)

    def place(self,templates,n,generator,m,seed):
        s = self.s
        if generator!='transplant':
            return s.draw(n,m,seed,generator,delta={'fpp25':.25,'fpp50':.5}.get(generator,0))
        rng = np.random.default_rng(seed)
        from .placement import Grid
        grid = Grid(s)
        candidates = templates[templates.n_cells>=n]
        if candidates.empty:
            raise PlacementError('No template large enough for requested size')
        candidates = candidates[candidates.n_cells==candidates.n_cells.min()]
        rows = []
        for _ in range(m):
            for attempt in range(3):
                xy = np.stack(candidates.xy.iloc[rng.integers(len(candidates))])
                xy = xy[rng.choice(len(xy),n,replace=False)]
                try:
                    rows.append(grid.draw(xy,1,int(rng.integers(2**32)))[0])
                    break
                except PlacementError:
                    continue
            else:
                continue
        if not rows:
            raise PlacementError('All requested templates rejected')
        return np.stack(rows)

    def conditions(self,level,templates,allowed,issues,pilot=False):
        sizes,gens,m,_ = LEVELS[level]
        if templates.empty:
            gens = list(dict.fromkeys('fpp' if g=='transplant' else g for g in gens))
        tests = [t for t in allowed if level!='L1' or t in ['T1','T2','T5']]
        if not tests:
            return
        for n in sizes:
            masks,groups = [],[]
            for gen in gens:
                seed = key(self.seed,'pilot' if pilot else 'grid',n,gen)
                try:
                    ix = self.place(templates,n,gen,m,seed)
                except PlacementError as e:
                    issues.append(dict(**self.id,size=n,generator=gen,reason=str(e),pilot=pilot))
                    continue
                if len(ix)<m:
                    issues.append(dict(**self.id,size=n,generator=gen,reason=f'Placed {len(ix)} of {m}',pilot=pilot))
                groups.append(gen)
                masks.append(ix)
            if not masks:
                continue
            ix = np.vstack(masks)
            seed = key(self.seed,'reference',n,pilot)
            design = Design(self.s,n,seed,tests)
            member = membership(ix,self.s.n)
            degrees = np.asarray(self.adata.obsp['spatial_connectivities'][self.s.ids].sum(1)).ravel()
            joins = (member@self.s.graph).multiply(member)
            same = (joins@(1/np.maximum(1,degrees)))/np.maximum(1,member@(degrees>0))
            for state in ['released']+(['nuclear'] if 'nuclear' in self.adata.layers else []):
                d,p = design.evaluate(ix,self.features(state),self.hetero,key(seed,'bulk'))
                for j,gen in enumerate(groups):
                    start = sum(map(len,masks[:j]))
                    sl = slice(start,start+len(masks[j]))
                    info = dict(**self.id,size=n,generator=gen,state=state,seed=seed)
                    yield info,ix[sl],same[sl],d[sl],{t:v[sl] for t,v in p.items()}


def summaries(section,info,ix,same,d,values):
    g = len(section.genes)
    for t,p in values.items():
        if t=='score':
            continue
        hits = (stats.false_discovery_control(p[:,:g],axis=1)<=.05).sum(1)
        if t=='T3':
            calls = ((values['score'][:,:g]>=2)&(p[:,:g]*g<.01)).sum(1)
        else:
            calls = np.full(len(ix),np.nan)
        for cls in np.unique(section.classes):
            select = section.classes==cls
            sub = p[:,select]
            significant = sub<=.05
            neg = (d[:,select]<0)&significant
            yield pd.DataFrame(dict(**info,test=t,gene_class=cls,clone=np.arange(len(ix)),
                         same=same,hits=hits,original_t3_calls=calls,genes=sub.shape[1],
                         lower=neg.sum(1),reject=significant.sum(1),strict=(sub<=.01).sum(1)))


def interval(x,seed,stat=np.mean):
    x = np.asarray(x,float)
    rng = np.random.default_rng(seed)
    q = np.concatenate([stat(rng.choice(x,(100,len(x))),axis=1) for _ in range(20)])
    return np.quantile(q,[.025,.975])


def grouped_rates(tab,seed):
    keys = ['platform','test','gene_class','size','generator','state']
    for group,frame in tab.groupby(keys,observed=True):
        units = frame.groupby(['dataset','section_id'])[['reject','strict','genes','lower']].sum()
        pool = units if len(units)>=3 else frame
        rng = np.random.default_rng(seed)
        w = rng.multinomial(len(pool),np.full(len(pool),1/len(pool)),2000)
        for col,alpha in [('reject',.05),('strict',.01)]:
            lo,hi = np.quantile((w@pool[col].values)/(w@pool.genes.values),[.025,.975])
            yield dict(**dict(zip(keys,group)),alpha=alpha,sections=len(units),clones=len(frame),
                       positives=frame[col].sum(),tests=frame.genes.sum(),rate=frame[col].sum()/frame.genes.sum(),
                       lo=lo,hi=hi,unit='section' if len(units)>=3 else 'clone')


def outputs(tab,base,seed):
    fpr = pd.DataFrame(grouped_rates(tab,seed))
    fpr.to_parquet(base/'fpr.parquet',index=False)
    keys = ['dataset','platform','section_id','test','size','generator','state']
    hits = []
    direction = []
    for group,frame in tab.groupby(keys,observed=True):
        data = dict(zip(keys,group))
        x = frame.drop_duplicates('clone').hits.to_numpy()
        for q in [.5,.9]:
            lo,hi = interval(x,seed,lambda a,axis: np.quantile(a,q,axis=axis))
            hits.append(dict(**data,quantile=q,count=np.quantile(x,q),lo=lo,hi=hi))
        fg = frame[frame.gene_class=='foreign']
        if len(fg):
            w = np.random.default_rng(seed).multinomial(len(fg),np.full(len(fg),1/len(fg)),2000)
            den = w@fg.reject.values
            lo,hi = np.quantile((w@fg.lower.values)[den>0]/den[den>0],[.025,.975]) if np.any(den) else (np.nan,np.nan)
            direction.append(dict(**data,negative=fg.lower.sum(),positive_calls=fg.reject.sum(),
                           rate=fg.lower.sum()/fg.reject.sum() if fg.reject.sum() else np.nan,lo=lo,hi=hi))
    pd.DataFrame(hits).to_parquet(base/'fdr_hits.parquet',index=False)
    pd.DataFrame(direction).to_csv(base/'direction.tsv',sep='\t',index=False)

def _run_section(section,level,templates,allowed,issues,folder,pilot=False,t7=False,deadline=np.inf):
    summaries_all,masks,qq = [],[],[]
    lr,comparator = [],[]
    failures = 0
    for info,ix,same,d,values in section.conditions(level,templates,allowed,issues,pilot):
        if time.monotonic()>=deadline:
            issues.append(dict(**info,reason='budget',pilot=pilot))
            break
        if t7 and failures<3:
            from .interactions import interactions
            for j,indices in enumerate(ix[:1] if pilot else ix):
                if time.monotonic()>=deadline:
                    issues.append(dict(**info,reason='budget',pilot=pilot))
                    break
                lrseed = key(info['seed'],'T7',info['generator'],j)
                now = time.monotonic()
                try:
                    hits = interactions(section,indices,lrseed,info['state'])
                    elapsed = time.monotonic()-now
                    for row in hits:
                        lr.append(dict(**info,clone=j,lr_seed=lrseed,seconds=elapsed,**row))
                except Exception as exc:
                    failures += 1
                    issues.append(dict(**info,reason='T7 '+str(exc),pilot=pilot))
                    if failures>=3:
                        break
        summaries_all.extend(summaries(section,info,ix,same,d,values))
        if info['state']=='released' and 'T6' in values:
            order = np.random.default_rng(key(section.seed,'comparator')).permutation(len(section.genes))[:20]
            for idx in order:
                p = values['T6'][:,idx]
                comparator.append(dict(**info,gene=section.names[idx],method='T6',masks=len(p),
                                       rate=float((p<=.05).mean()),strict=float((p<=.01).mean())))
        if info['state']=='released':
            for j,indices in enumerate(ix):
                masks.append(dict(**info,clone=j,indices=indices,actual_size=len(indices)))
        for t,p in values.items():
            if t!='score':
                probs = np.linspace(.001,.999,101)
                qq.append(pd.DataFrame(dict(**info,test=t,expected=probs,observed=np.quantile(p,probs))))
    if not summaries_all:
        return False
    folder.mkdir(exist_ok=True,parents=True)
    if lr:
        pd.DataFrame(lr).to_parquet(folder/'interactions.parquet',index=False)
    if comparator:
        pd.DataFrame(comparator).to_parquet(folder/'comparator.parquet',index=False)
    pd.concat(summaries_all,ignore_index=True).to_parquet(folder/'clone_metrics.parquet',index=False)
    pd.concat(qq,ignore_index=True).to_parquet(folder/'qq.parquet',index=False)
    pd.DataFrame(masks).to_parquet(folder/'masks.parquet',index=False)
    pd.DataFrame(dict(gene=section.names,gene_class=section.classes,
                  moran=np.r_[section.mi,np.full(len(section.foreign),np.nan)])).to_csv(
                  folder/'classes.tsv',sep='\t',index=False)
    return True


def run(root,config,rows,seconds,use_foreign):
    import anndata as ad
    import traceback
    start = time.monotonic()
    out = root/'results/E3/tables'
    seed = config['seed']
    tp = root/'results/E1/tables/shape_templates.parquet'
    templates = pd.read_parquet(tp) if tp.exists() else pd.DataFrame()
    paths = {}
    signatures,states = {},{}
    code = [Path(__file__),Path(__file__).with_name('tests.py'),Path(__file__).with_name('clones.py'),
            Path(__file__).with_name('placement.py'),Path(__file__).with_name('spill.py'),root/'config.yaml']
    stamp = hashlib.sha256(b''.join(p.read_bytes() for p in code if p.exists())).hexdigest()
    issues,checks = [],[]
    working = root/'data/processed/benchmark'/config.get('cache_tag','')
    for row in rows:
        if not row['status'].startswith('admitted'):
            continue
        for path in sorted((root/'data/processed'/row['dataset']).glob('*.h5ad')):
            a = ad.read_h5ad(path,backed='r')
            platform = str(a.uns['platform'])
            eligible = int(a.obs.eligible.sum())
            states[path]=1+int('nuclear' in a.layers)
            signatures[path]=str(key(stamp,path.stat().st_size,path.stat().st_mtime_ns,use_foreign))
            a.file.close()
            if eligible<1000:
                issues.append(dict(dataset=row['dataset'],section_id=path.stem,reason=f'Eligible cells {eligible} below 1000'))
                continue
            paths.setdefault((row['dataset'],platform),[]).append(path)
    def selected(level):
        seen = set()
        for (ds,plat),files in paths.items():
            if level=='L1' and plat in seen:
                continue
            yield from files[:LEVELS[level][-1]]
            seen.add(plat)
    def log(path,exc):
        issues.append(dict(dataset=path.parent.name,section_id=path.stem,reason=str(exc)))
        with (out.parent/'logs/errors.txt').open('a') as f:
            traceback.print_exc(file=f)
    def save():
        pd.DataFrame(issues,columns=['dataset','section_id','size','generator','reason','pilot']).to_csv(
            out/'omissions.tsv',sep='\t',index=False)
        pd.DataFrame(checks).to_csv(out/'instrument_check.tsv',sep='\t',index=False)
    allowed = {}
    for path in selected('L3'):
        if time.monotonic()-start>=seconds:
            break
        folder = working/path.parent.name/path.stem/signatures[path]
        folder.mkdir(parents=True,exist_ok=True)
        cache = folder/'instrument.json'
        try:
            if not cache.exists():
                print('Checking',path.stem,flush=True)
                section = Section(path,seed,use_foreign)
                testrows = list(section.instrument())
                del section
                cache.write_text(json.dumps(testrows))
            batch = json.loads(cache.read_text())
            checks.extend(batch)
            allowed[path] = [r['test'] for r in batch if r['passed']]
        except Exception as e:
            log(path,e)
        save()
    good = [path for path,v in allowed.items() if set(v)&{'T1','T2'}]
    if not good:
        save()
        return 'failed','instrument'
    # Cost the measured end-to-end pass, allowing for panel and population size.
    pilot = Section(good[0],seed,use_foreign)
    t = time.monotonic()
    _run_section(pilot,'L3',templates,allowed[good[0]],issues,working/'pilot',True,True,start+seconds)
    elapsed = time.monotonic()-t
    lrpath = working/'pilot/interactions.parquet'
    latency = 0.
    if lrpath.exists():
        latencies = pd.read_parquet(lrpath).drop_duplicates(['generator','size','state']).seconds
        latency = float(latencies.mean())
    sizes = {r['section_id']:r['genes'] for r in checks}
    projections = {}
    for level,factor in [('L3',1),('L2',.45),('L1',.08)]:
        units = sum(states[p] for p in selected(level)) if level=='L3' else len(set(p for _,p in paths)) if level=='L2' else 0
        ns,gs,m,_ = LEVELS[level]
        projected_lr = units*len(ns)*len(gs)*m*latency
        projections[level] = elapsed*factor*sum(states[p]*max(1,sizes.get(p.stem,0)/len(pilot.genes)) for p in selected(level))+projected_lr
    del pilot
    budget = seconds-(time.monotonic()-start)
    affordable = next((k for k,v in projections.items() if v<=budget),'L1')
    level = config.get('replay_level',affordable)
    (out/'scale.json').write_text(json.dumps(dict(level=level,seed=seed,pilot=good[0].stem,
              replay='replay_level' in config,estimated_level=affordable,
              pilot_seconds=elapsed,lr_seconds=latency,projected_seconds=projections,remaining_seconds=budget),indent=2))
    complete,folders = True,[]
    seen = set()
    for path in selected(level):
        if time.monotonic()-start>=seconds:
            complete=False
            break
        if not allowed.get(path):
            continue
        folder = working/path.parent.name/path.stem/signatures[path]/level
        try:
            if not (folder/'classes.tsv').exists():
                print('Benchmark',level,path.stem,flush=True)
                section = Section(path,seed,use_foreign)
                platform = section.id['platform']
                t7 = level=='L3' or (level=='L2' and platform not in seen)
                ok = _run_section(section,level,templates,allowed[path],issues,folder,t7=t7,deadline=start+seconds)
                seen.add(platform)
                del section
                if not ok:
                    continue
            seen.add(next(k[1] for k,files in paths.items() if path in files))
            folders.append(folder)
        except Exception as e:
            log(path,e)
            complete=False
        save()
    if not folders:
        return 'failed','No executable conditions'
    for name in ['clone_metrics','masks','qq']:
        dest = out/(name+'.parquet')
        combined = pd.concat([pd.read_parquet(f/dest.name) for f in folders],ignore_index=True)
        combined.to_parquet(dest,index=False)
        if name=='clone_metrics':
            outputs(combined,out,seed)
        del combined
    comp = [pd.read_parquet(f/'comparator.parquet') for f in folders if (f/'comparator.parquet').exists()]
    if comp:
        pd.concat(comp,ignore_index=True).to_parquet(out/'comparator.parquet',index=False)
    lr = [pd.read_parquet(f/'interactions.parquet') for f in folders if (f/'interactions.parquet').exists()]
    if lr:
        pd.concat(lr,ignore_index=True).to_parquet(out/'interactions.parquet',index=False)
    save()
    return ('done' if complete else 'partial'),f'{level}, {len(folders)} sections. See omissions and instrument diagnostics.'

