"""Protocol 11.2. Preserve inputs and decisions separately."""
import json
import numpy as np
import pandas as pd

NA = 'not_evaluable'
YES, NO, MAYBE = 'supported','refuted','inconclusive'


def record(root,name,question,sources,thresholds,inputs,verdicts,branch,**other):
    payload = dict(question=question,sources=sources,thresholds=thresholds,inputs=inputs,
                   verdicts=verdicts,branch=branch,**other)
    path = root/'results/gates'/f'{name}.json'
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps(payload,indent=2,default=lambda v:v.item(),allow_nan=False))
    return payload


def g0(root,state):
    rows = pd.read_csv(root/'results/admission.tsv',sep='\t',keep_default_na=False)
    ok = rows[rows.status.str.startswith('admitted')]
    labels = ok[ok.dataset.str.startswith('D') & ~ok['flags'].str.contains('no_clone_labels')
                & (pd.to_numeric(ok.clones,errors='coerce')>0)]
    state['route'] = 'FULL' if len(labels) else 'NO_CLONES' if len(ok) else 'TOY'
    state['flags']['synthetic_shapes_only'] = labels.empty
    if ok.empty:
        state['outcome']='F_DATA'
    return record(root,'G0','Which data can be used?',['admission.tsv'],
                  'At least one admitted substrate for real tissue and one labelled dataset for FULL.',
                  dict(substrates=ok.dataset.tolist(),labelled=labels.dataset.tolist()),{},state['route'])


def g1(root,state,seed):
    path = root/'results/E1/tables/clone_geometry.parquet'
    stats = []
    rng = np.random.default_rng(seed)
    if path.exists():
        df = pd.read_parquet(path)
        for ds,block in df[df.primary & (df.n_cells>=25)].dropna(subset=['same_clone_frac']).groupby('dataset'):
            arrays = [f.same_clone_frac.to_numpy() for _,f in block.groupby('section_id')]
            values = block.same_clone_frac.to_numpy()
            if len(arrays)>=3:
                reps = [np.median(np.concatenate([arrays[i] for i in draw]))
                        for draw in rng.integers(len(arrays),size=(2000,len(arrays)))]
            else:
                reps = [np.median(rng.choice(values,len(values))) for _ in range(2000)]
            lo,hi = np.quantile(reps,[.025,.975])
            stats.append(dict(dataset=ds,clones=len(values),sections=len(arrays),
                median=np.median(values),lo=lo,hi=hi,borderline=bool(lo<=.2<=hi or lo<=.5<=hi),
                imaging=ds in ('D1','D2')))
    imaging = [s for s in stats if s['imaging']]
    h1 = YES if sum(s['median']>=.5 for s in stats)>=2 else (
        NO if imaging and all(s['median']<.2 for s in imaging) else MAYBE if stats else NA)
    template = path.with_name('shape_templates.parquet')
    has = template.exists() and len(pd.read_parquet(template,columns=['n_cells']))>0
    state['flags']['synthetic_shapes_only'] = not has
    state['verdicts']['H1']=h1
    return record(root,'G1','Do observed clones form compact patches?',['E1/tables/clone_geometry.parquet'],
          'At least 25 members. Median ≥0.5 in two datasets, or <0.2 in all imaging datasets.',
          stats,{'H1':h1},'transplant' if has else 'fpp',borderline=any(s['borderline'] for s in stats))


def decision(rates):
    if not rates:
        return NA
    if sum(v>=.15 for v in rates)>=2:
        return YES
    return NO if len(rates)>=2 and max(rates)<=.075 else MAYBE


def pooled(frame,seed):
    units = frame.groupby(['dataset','section_id'])[['reject','genes']].sum()
    size = len(units)
    if size<3:
        units = frame.groupby(['dataset','section_id','size','clone'])[['reject','genes']].sum()
    rng = np.random.default_rng(seed)
    counts = units.to_numpy()
    scores = []
    for _ in range(20):
        draws = counts[rng.integers(len(counts),size=(100,len(counts)))].sum(1)
        scores.extend(draws[:,0]/draws[:,1])
    lo,hi = np.quantile(scores,[.025,.975])
    return dict(rate=frame.reject.sum()/frame.genes.sum(),lo=lo,hi=hi,
                sections=size,tests=frame.genes.sum(),rejections=frame.reject.sum(),
                unit='section' if size>=3 else 'clone',borderline=bool(lo<=.075<=hi or lo<=.15<=hi))

def contrasts(frame,seed):
    """Match within section before pooling contrasts."""
    rows = []
    def compare(name,a,b,on=('dataset','section_id','size','clone')):
        def rate(df):
            d = df.groupby(list(on))[['reject','genes']].sum()
            return d.reject/d.genes
        both = (rate(a)-rate(b)).dropna()
        if both.empty:
            return
        sections = both.groupby(level=[0,1]).mean()
        x = (sections if len(sections)>=3 else both).to_numpy()
        rng = np.random.default_rng(seed)
        reps = np.concatenate([rng.choice(x,(100,len(x))).mean(1) for _ in range(20)])
        lo,hi = np.quantile(reps,[.025,.975])
        rows.append(dict(contrast=name,n_sections=len(sections),difference=x.mean(),
                         lo=lo,hi=hi,predicted=lo>0,borderline=bool(lo<=0<=hi)))
    raw = frame[frame.state=='released']
    compare('foreign minus intrinsic',raw[raw.gene_class=='foreign'],raw[raw.gene_class.isin(['high','middle','low'])])
    for name in sorted(set(frame.state)-{'released'}):
        compare('released minus '+name,raw,frame[frame.state==name])
    if 'tumour' in raw:
        d4 = raw[raw.dataset=='D4']
        compare('Slide-seq minus Slide-tags',d4[d4.platform=='bead array'],d4[d4.platform=='Slide-tags'],
                ['dataset','tumour'])
    return rows


def g2(root,state,seed):
    base = root/'results/E3/tables'
    evidence,mechanism = [],[]
    corr = NA
    primary = 'fpp' if state['flags']['synthetic_shapes_only'] else 'transplant'
    if (base/'fpr.parquet').exists() and state['steps']['E3']['status'] in ['done','partial']:
        grid = pd.read_parquet(base/'fpr.parquet')
        tab = pd.read_parquet(base/'clone_metrics.parquet')
        tab = tab[(tab.generator==primary)&(tab['size']>=100)&tab.test.isin(['T1','T2'])].copy()
        tab = tab[tab.test==tab.groupby(['dataset','section_id']).test.transform('max')]
        mechanism = contrasts(tab,seed)
        for (platform,status),group in tab.groupby(['platform','state']):
            classes = ['high'] if state['flags']['no_foreign_genes'] else ['foreign','score']
            choices = []
            for name in classes:
                df = group[group.gene_class==name]
                if not df.empty:
                    rows = grid[(grid.generator==primary)&(grid['size']>=100)&(grid.platform==platform)&
                                (grid.state==status)&(grid.gene_class==name)&(grid.alpha==.05)&grid.test.isin(df.test)]
                    if rows.empty:
                        raise ValueError('Missing FPR source rows')
                    assignments = df[['dataset','section_id','test','size']].drop_duplicates()
                    choices.append(dict(gene_class=name,methods=sorted(set(df.test)),
                                        exact_strata=assignments.to_dict('records'),
                                        fpr_rows=rows.index.to_list(),**pooled(df,seed)))
            if choices:
                evidence.append(dict(platform=platform,state=status,**max(choices,key=lambda x:x['rate']),
                                     candidates=choices))
    pd.DataFrame(mechanism,columns='contrast n_sections difference lo hi predicted borderline'.split()).to_csv(
        base/'h3_contrasts.tsv',sep='\t',index=False)
    raw = [r for r in evidence if r['state']=='released']
    if any(r['state']!='released' for r in evidence) and any(r['rate']>=.15 for r in raw):
        corr = all(any(t['platform']==r['platform'] and t['state']!='released' and t['rate']<=.075
                       for t in evidence) for r in raw if r['rate']>=.15)
    h2 = decision([r['rate'] for r in raw])
    n = sum(r['predicted'] for r in mechanism)
    h3 = NA if len(mechanism)<2 else YES if n>=2 else NO if not n else MAYBE
    state['flags']['corrections_sufficient']=corr
    state['verdicts'].update(H2=h2,H3=h3)
    if h2==NA and not state.get('outcome'):
        state['outcome']='F_E3'
    return record(root,'G2','Do naive tests reject too often, and why?',
        ['E3/tables/fpr.parquet','E3/tables/clone_metrics.parquet','E3/tables/h3_contrasts.tsv'],
        'Released, primary shape, size ≥100. T2 then T1. ≥15% in two platforms or ≤7.5% throughout at least two. Two directional contrasts with intervals excluding zero.',
        dict(platforms=evidence,mechanism=mechanism),dict(H2=h2,H3=h3),
        'skip' if h2==NA else 'reduced' if h2==NO else 'full',generator=primary,
        corrections_sufficient=corr,borderline=any(r['borderline'] for r in raw))

def g3(root,state):
    path = root/'results/E4/tables/selection.json'
    result = json.loads(path.read_text()) if path.exists() else {}
    quality = result.get('null_quality',result.get('quality','none' if state['steps']['E4']['status']=='failed' else NA))
    choice = result.get('selected_null',result.get('selected'))
    h4 = {'calibrated':YES,'approximate':MAYBE,'none':NO}.get(quality,NA)
    state['flags'].update(null_quality=quality,selected_null=choice)
    state['verdicts']['H4']=h4
    return record(root,'G3','Does relocation calibrate under misspecification?',['E4/tables/selection.json'],
        '3–7% throughout for calibration, 2–10% for approximation. Rank on 20% power at size 100.',
        result,dict(H4=h4),choice or ('N4 exploratory' if h4!=NA else 'skip'),
        borderline=result.get('borderline',False))


def direction(state):
    v,f = state['verdicts'],state['flags']
    if str(state.get('outcome')).startswith('F_'):
        return 'T'
    if v['H2']==NO:
        return 'D'
    if f.get('null_quality') in ('none',NA,None):
        return 'W'
    if f.get('corrections_sufficient') is True:
        return 'C'
    return 'A' if v['H3']==YES else 'B'


def g4(root,state,remaining):
    base = root/'results'
    call = base/'E5/tables/calls.parquet'
    fidelity = base/'E5/tables/fidelity.tsv'
    ctl = base/'E6/tables/retention.tsv'
    power = base/'E4/tables/power.parquet'
    changes = []
    chosen = state['flags'].get('selected_null')
    if chosen and call.exists() and fidelity.exists():
        df = pd.read_parquet(call)
        for study in pd.read_csv(fidelity,sep='\t').query('fidelity=="ok"').study.unique():
            eligible = df[(df.study==study)&df.original_call&df.primary]
            if len(eligible)>=5 and eligible.selected_call.notna().all():
                x = (~eligible.selected_call.astype(bool)).to_numpy()
                rng = np.random.default_rng(20261215)
                lo,hi = np.quantile(rng.choice(x,(2000,len(x))).mean(1),[.025,.975])
                changes.append(dict(study=study,calls=len(x),fraction=x.mean(),lo=lo,hi=hi,
                                    borderline=bool(lo<=.1<=hi or lo<=.25<=hi)))
    mx = max((x['fraction'] for x in changes),default=None)
    h5 = NA if mx is None else YES if mx>=.25 else NO if mx<.1 else MAYBE
    retention = pd.read_csv(ctl,sep='\t').retention.dropna().tolist() if ctl.exists() else []
    rates = {}
    if chosen and power.exists():
        frame = pd.read_parquet(power)
        observed = frame[(frame.effect==.2)&frame.null.isin([chosen,'N0'])]
        keys = ['platform','generator','size','scenario']
        shared = observed[observed.groupby(keys).null.transform('nunique')==2]
        totals = shared.groupby('null')[['hits','tests']].sum()
        rates = (totals.hits/totals.tests).dropna().to_dict()
    low = bool(retention and max(retention)<.5)
    evaluated = chosen in rates and 'N0' in rates
    conservative = low or (rates[chosen]<.5*rates['N0'] if evaluated else False if retention else NA)
    state['verdicts']['H5']=h5
    state['flags']['too_conservative']=bool(conservative) if conservative!=NA else NA
    state['direction']=direction(state)
    state['outcome']=state.get('outcome') or 'COMPLETE_'+state['direction']
    labels = json.loads((base/'gates/G0.json').read_text())['inputs']['labelled']
    apply = (state['direction'] in ('A','B') and state['flags']['null_quality']=='calibrated'
        and state['flags']['too_conservative'] is False
        and len(set(labels)&{'D3','D4','D5'})>=2 and remaining)
    return record(root,'G4','Do calls change, and does the null retain real effects?',
        ['E5/tables/calls.parquet','E5/tables/fidelity.tsv','E6/tables/retention.tsv','E4/tables/power.parquet'],
        '≥5 original calls and successful fidelity. ≥25% lost in any study or <10% throughout. Power or retention below half flags conservatism.',
        dict(changes=changes,power=rates,retention=retention),dict(H5=h5),
        'E7' if apply else 'skip',borderline=any(s['borderline'] for s in changes))

