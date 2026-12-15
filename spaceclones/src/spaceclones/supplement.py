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
