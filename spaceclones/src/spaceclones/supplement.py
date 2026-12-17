"""Descriptive supplements. No selection, testing, or feedback into gates."""
import numpy as np
import pandas as pd


def geometry(root,seed):
    base = root/'results/E1/tables'
    p = base/'clone_geometry.parquet'
    if not p.exists():
        return
    frame = pd.read_parquet(p)
    frame = frame[(frame.n_cells>=25)&~frame.duplicate].copy()
    rows = []
    rng = np.random.default_rng(seed)
    for (dataset,graph,confidence),df in frame.groupby(['dataset','graph','confidence']):
        for name,group in [('pooled',df),('seeded tumour',df[df.label=='clone_id']),
                           ('tree clade',df[df.label!='clone_id'])]:
            if group.empty:
                continue
            blocks = [b.same_clone_frac.dropna().to_numpy() for _,b in group.groupby('section_id')]
            if len(blocks)<3:
                blocks = [np.array([v]) for v in group.same_clone_frac.dropna()]
            draws = rng.integers(len(blocks),size=(2000,len(blocks)))
            medians = [np.median(np.concatenate([blocks[j] for j in sample])) for sample in draws]
            lo,hi = np.quantile(medians,[.025,.975])
            rows.append(dict(dataset=dataset,graph=graph,confidence=confidence,group=name,
                observations=len(group),sections=group.section_id.nunique(),samples=group.sample_id.nunique(),
                median_size=group.n_cells.median(),median=group.same_clone_frac.median(),lo=lo,hi=hi,
                section_balanced=group.groupby('section_id').same_clone_frac.median().median(),seed=seed))
    summary = pd.DataFrame(rows)
    summary.to_csv(base/'geometry_strata.tsv',sep='\t',index=False)
    panel = frame[(frame.confidence=='all')&(frame.graph=='released')]
    if panel.empty:
        return
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter, NullFormatter
    fig=Figure(figsize=(8,4.8),layout='constrained')
    ax=fig.subplots()
    for label,marker,color in [('clone_id','D','#a64a1a'),('clades','o','#1a657b')]:
        data=panel[(panel.label=='clone_id')==(label=='clone_id')]
        title='Seeded tumour' if label=='clone_id' else 'Tree clade'
        ax.scatter(data.n_cells,data.same_clone_frac,s=36,edgecolor='white',linewidth=.4,
                   color=color,marker=marker,label=f'{title} · {len(data)} records',alpha=.82)
    ax.set_xscale('log')
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set(xlabel='Members in this section (log scale)',ylabel='Same-label neighbour fraction',ylim=(-.02,.66))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(loc='upper left',frameon=False)
    ax.set_title(f'Neighbour sharing by lineage definition   /   {panel.section_id.nunique()} sections',loc='left',weight='bold')
    ax.spines[['right','top']].set_visible(False)
    fig.savefig(base.parent/'figures/geometry_by_size.png',dpi=210)
    panel.to_csv(base/'geometry_by_size.tsv',sep='\t',index=False)


def paired(root,seed):
    base = root/'results/E2/tables'
    p = base/'spillover.tsv'
    if not p.exists():
        return
    frame = pd.read_csv(p,sep='\t')
    rng = np.random.default_rng(seed)
    rows = []
    for ds,block in frame.groupby('dataset'):
        for feature in ['foreign_share','effective_rho','slope']:
            pairs = block.pivot(index='section_id',columns='segmentation',values=feature).dropna()
            if 'nuclear' not in pairs or pairs.empty:
                continue
            delta = pairs.nuclear-pairs.released
            lo,hi = np.quantile(rng.choice(delta.to_numpy(),size=(2000,len(delta))).mean(1),[.025,.975])
            rows.append(dict(dataset=ds,feature=feature,sections=len(delta),seed=seed,
                     mean_released=pairs.released.mean(),mean_nuclear=pairs.nuclear.mean(),
                     mean_difference=delta.mean(),lo=lo,hi=hi,lower=int((delta<0).sum())))
    pd.DataFrame(rows).to_csv(base/'nuclear_pairs.tsv',sep='\t',index=False)

def benchmark(root, seed):
    """Secondary estimands. These never feed the gates or model choice."""
    import json
    from .gates import pooled
    base = root/'results/E3/tables'
    if not (base/'clone_metrics.parquet').exists():
        return
    gate = json.loads((root/'results/gates/G2.json').read_text())
    if (base/'masks.parquet').exists() and (base/'scale.json').exists():
        from .benchmark import LEVELS
        scale = json.loads((base/'scale.json').read_text())['level']
        sizes,gens,target,cap = LEVELS[scale]
        if gate['generator']=='fpp':
            gens = list(dict.fromkeys('fpp' if g=='transplant' else g for g in gens))
        sec = ['platform','dataset','section_id']
        screen = pd.read_csv(base/'instrument_check.tsv',sep='\t')
        plan = screen[sec].drop_duplicates().groupby(['dataset','platform'],sort=False).head(cap)
        if scale=='L1':
            first = plan.groupby('platform',sort=False).dataset.transform('first')
            plan = plan[plan.dataset==first]
        grid = pd.MultiIndex.from_product([gens,sizes],names=['generator','size']).to_frame(index=False)
        plan = plan.merge(grid,how='cross').assign(planned=target)
        dims = sec+['generator','size']
        achieved = pd.read_parquet(base/'masks.parquet',columns=dims)
        plan = plan.merge(achieved.groupby(dims).size().rename('placed'),on=dims,how='left')
        plan['placed'] = plan.placed.fillna(0).astype(int)
        plan['fraction'] = plan.placed/plan.planned
        plan.to_csv(base/'placement_coverage.tsv',sep='\t',index=False)
        p = plan.assign(represented=plan.placed>0,scheduled=1).groupby(['platform','generator','size'])
        coverage = p[['planned','placed','scheduled','represented']].sum().reset_index()
        coverage['fraction'] = coverage.placed/coverage.planned
        coverage.to_csv(base/'placement_by_platform.tsv',sep='\t',index=False)
    frame = pd.read_parquet(base/'clone_metrics.parquet')
    frame = frame[frame.test.isin(['T1','T2']) & (frame['size']>=100)]
    if frame.empty:
        return
    frame = frame[frame.test==frame.groupby(['dataset','section_id']).test.transform('max')]
    keys = ['dataset','section_id','size','clone']
    # Preserve tested platforms even when there were no eligible foreign markers.
    raw = frame[frame.state=='released']
    records = []
    for (platform,gen,label),part in raw.groupby(['platform','generator','gene_class']):
        records.append(dict(platform=platform,generator=gen,gene_class=label,clones=len(part),
                            **pooled(part,seed)))
    pd.DataFrame(records).to_csv(base/'by_geometry.tsv',sep='\t',index=False)
    # Compare identical endpoints on the same section and requested size.
    # Independent random labels across generators cannot be paired by clone ID.
    matched = []
    for r in gate.get('inputs',{}).get('platforms',[]):
        if r['state']!='released':
            continue
        x = raw[(raw.platform==r['platform'])&(raw.gene_class==r['gene_class'])]
        by = x.groupby(['dataset','section_id','size','generator'])[['reject','genes']].sum()
        common = (by.reject/by.genes).unstack().reindex(columns=['scattered',gate['generator'],'fpp'])
        common.columns = ['scattered','primary','growth']
        for col in ['scattered','growth']:
            support = common[['primary',col]].dropna()
            if support.empty:
                continue
            av = support.groupby(level=[0,1]).mean()
            delta = (av['primary']-av[col]).to_numpy()
            lo,hi = (np.nan,np.nan)
            if len(av)>=3:
                draws = np.random.default_rng(seed).choice(delta,(2000,len(av))).mean(1)
                lo,hi = np.quantile(draws,[.025,.975])
            matched.append(dict(platform=r['platform'],gene_class=r['gene_class'],alternative=col,
                            sections=len(av),matched_sizes=len(support),primary=av['primary'].mean(),
                            other=av[col].mean(),difference=delta.mean(),lo=lo,hi=hi))
    if matched:
        pd.DataFrame(matched).to_csv(base/'matched_geometries.tsv',sep='\t',index=False)
    subset = frame[frame.generator==gate['generator']]
    if subset.empty:
        return
    raw = subset[subset.state=='released']
    calls = []
    for platform,part in raw.groupby('platform'):
        masks = part.drop_duplicates(keys)
        fg = part[part.gene_class=='foreign']
        denom = fg.reject.sum()
        calls.append(dict(platform=platform,sections=len(masks[['dataset','section_id']].drop_duplicates()),
                          masks=len(masks),median=masks.hits.median(),p90=masks.hits.quantile(.9),
                          any_call=int((masks.hits>0).sum()),any_fraction=(masks.hits>0).mean(),
                          lower=int(fg.lower.sum()),significant=int(denom),
                          share_lower=fg.lower.sum()/denom if denom else np.nan))
    pd.DataFrame(calls).to_csv(base/'discoveries.tsv',sep='\t',index=False)
    rows = []
    def paired_contrast(a,b,label):
        def rate(tab):
            x = tab.groupby(keys)[['reject','genes']].sum()
            return x.reject/x.genes
        both = pd.concat([rate(a).rename('first'),rate(b).rename('second')],axis=1).dropna()
        if both.empty:
            return
        av = both.groupby(level=[0,1]).mean()
        test = av if len(av)>=3 else both
        delta = (test['first']-test.second).to_numpy()
        rng = np.random.default_rng(seed)
        dist = np.concatenate([rng.choice(delta,(100,len(delta))).mean(1) for _ in range(20)])
        lo,hi = np.quantile(dist,[.025,.975])
        rows.append(dict(contrast=label,sections=len(av),masks=len(both),unit='section' if len(av)>=3 else 'clone',
                    first=test['first'].mean(),second=test.second.mean(),difference=delta.mean(),lo=lo,hi=hi))
    for group,which in [('outer thirds',['high','low']),('upper third',['high']),('lower third',['low'])]:
        paired_contrast(raw[raw.gene_class=='foreign'], raw[raw.gene_class.isin(which)],'foreign minus '+group)
    for state in sorted(set(subset.state)-{'released'}):
        for label in ['foreign','score','high','low']:
            z = subset[subset.gene_class==label]
            paired_contrast(z[z.state=='released'], z[z.state==state], 'released minus '+state+', '+label)
    if rows:
        pd.DataFrame(rows).to_csv(base/'paired_sensitivity.tsv',sep='\t',index=False)
    lrpath = base/'interactions.parquet'
    if lrpath.exists():
        lr = pd.read_parquet(lrpath)
        out = []
        for (p,g,s,n,t,status),grp in lr.groupby(['platform','generator','state','size','target','status'],dropna=False):
            valid = grp[grp.tested>0]
            row = dict(platform=p,generator=g,state=s,size=n,target=t,status=status,
                       sections=len(grp[['dataset','section_id']].drop_duplicates()),
                       attempts=len(grp),evaluable=len(valid))
            if len(valid):
                section = valid.groupby(['dataset','section_id']).calls.mean()
                unit = section if len(section)>=3 else valid.calls
                rng = np.random.default_rng(seed)
                v = np.concatenate([rng.choice(unit.to_numpy(),(100,len(unit))).mean(1) for _ in range(20)])
                lo,hi = np.quantile(v,[.025,.975])
                row.update(mean=unit.mean(),lo=lo,hi=hi,unit='section' if len(section)>=3 else 'clone')
            out.append(row)
        pd.DataFrame(out).to_csv(base/'interaction_summary.tsv',sep='\t',index=False)
