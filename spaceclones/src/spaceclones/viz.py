"""Print and screen panels generated from archived tables."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter, ScalarFormatter
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

INK,ORANGE,BLUE,GRAY = '#172d40','#c75114','#006697','#6a7981'
plt.rcParams.update({'text.color':INK,'font.family':'DejaVu Sans','axes.labelcolor':INK,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#98a8b2',
    'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlepad':10,
    'xtick.color':INK,'ytick.color':INK,'font.size':10,'pdf.fonttype':42})
HEAT = LinearSegmentedColormap.from_list('clones',['#fffcf2','#f8ca77','#ea833e','#bc4020','#741733'])


def save(fig,root,i):
    out = root/f'results/E{0 if i==1 else 3}/figures'
    out.mkdir(exist_ok=True,parents=True)
    fig.savefig(out/f'Fig{i}.png',dpi=220,bbox_inches='tight',facecolor='white')
    fig.savefig(out/f'Fig{i}.pdf',bbox_inches='tight',facecolor='white')
    plt.close(fig)


def heat(ax,data,vmax=.65):
    matrix = data.to_numpy(float)
    ax.imshow(matrix,vmin=0,vmax=vmax,cmap=HEAT,aspect='auto')
    ax.set_xticks(range(len(data.columns)),data.columns)
    ax.set_yticks(range(len(data)),data.index)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    for (i,j),v in np.ndenumerate(matrix):
        ax.text(j,i,f'{100*v:.1f}' if np.isfinite(v) else '–',ha='center',va='center',
                color='white' if v>vmax*.55 else INK,fontsize=9)


def toy(root):
    base = root/'results/E0/tables'
    data = pd.read_csv(base/'summary.tsv',sep='\t')
    cells = pd.read_csv(base/'map.tsv',sep='\t')
    # Translate the periodic display to keep the highlighted clone contiguous.
    for axis in ['x','y']:
        origin = np.angle(np.exp(2j*np.pi*cells.loc[cells.compact,axis]/60).mean())
        cells[axis]=(cells[axis]+30-round(origin*60/(2*np.pi)))%60
    cells = cells.sort_values(['y','x'])
    fig = plt.figure(figsize=(12,9))
    grid = fig.add_gridspec(2,12,left=.09,right=.98,top=.88,bottom=.1,hspace=.56,wspace=1.6)
    fig.text(.055,.957,'Clustering turns local spillover into apparent differential expression',weight='bold',size=17)
    fig.text(.055,.922,'Lattice simulation   /   No lineage effect   /   Dashed lines mark the nominal 5% rate',size=11,color=GRAY)
    def mapxy(ax):
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.set_aspect('equal')
        ax.set(xlim=(-.5,59.5),ylim=(59.5,-.5))
    a,b,d = fig.add_subplot(grid[0,:3]),fig.add_subplot(grid[0,3:6]),fig.add_subplot(grid[0,7:])
    stroma = cells.stroma.to_numpy().reshape(60,60)
    for ax in [a,b]:
        ax.imshow(stroma,cmap=ListedColormap(['#f5f3ed','#94a6aa']),interpolation='none')
        mapxy(ax)
    a.set_title('A   Two labels',fontsize=11)
    for name,color,mark in [('compact',ORANGE,'s'),('scattered',BLUE,'x')]:
        v = cells[cells[name]]
        a.scatter(v.x,v.y,marker=mark,color=color,s=9,label=name,linewidth=.9)
    a.legend(loc='upper center',bbox_to_anchor=(.5,-.01),ncol=2,fontsize=8,frameon=False,handlelength=1)
    a.text(.5,-.2,'1 tissue · 100 cells per label',transform=a.transAxes,ha='center',fontsize=9)
    b.set_title('B   Foreign counts',fontsize=11)
    y = np.ma.masked_where(stroma,cells.counts.to_numpy().reshape(60,60))
    im = b.imshow(y,cmap='magma_r',interpolation='none')
    b.contour(cells.compact.to_numpy().reshape(60,60),levels=[.5],colors='#00b5c4',linewidths=1.15)
    cax = b.inset_axes([.12,-.092,.76,.045])
    fig.colorbar(im,cax=cax,orientation='horizontal')
    cax.tick_params(labelsize=8)
    b.text(.5,-.24,'1 tissue · 5 markers · 10% spill',transform=b.transAxes,ha='center',fontsize=9)
    d.set_title('D   Larger compact clones',fontsize=11)
    subset = data.query('genes==5 and kind=="10x" and rho==.1 and effect==0')
    for arch,marker,label in [('regional','o','regional'),('blobs','^','islands')]:
        for method,color,ls in [('naive',ORANGE,'-'),('geometry',BLUE,':')]:
            t = subset[(subset.arch==arch)&(subset.method==method)].sort_values('size')
            d.errorbar(t['size'],t.rate,yerr=[t.rate-t.lo,t.hi-t.rate],marker=marker,ms=6,lw=2,
                       color=color,linestyle=ls,capsize=3,label=f'{method} · {label}')
    d.set_xscale('log')
    d.minorticks_off()
    d.set_xticks([25,100,400],['25','100','400'])
    d.yaxis.set_major_formatter(PercentFormatter(1))
    d.axhline(.05,color=GRAY,ls='--',lw=1)
    d.set(ylim=(0,.7),xlim=(19,530),ylabel='False-positive rate',xlabel='Cells per clone')
    d.legend(fontsize=8,frameon=False,loc='upper left')
    d.text(.5,-.24,'300 tissues per design · 95% tissue bootstrap',transform=d.transAxes,ha='center',fontsize=9)
    labels = [f'{n} × {g}' for g in ['10-fold','marker'] for n in [1,5,20]]
    for i,arch in enumerate(['blobs','regional']):
        ax = fig.add_subplot(grid[1,1+6*i:6+6*i])
        z = data[(data.arch==arch)&(data.method=='naive')&(data['size']==100)]
        pivot = z.pivot(index=['kind','genes'],columns='rho',values='rate').sort_index()
        pivot.index = labels
        pivot.columns = ['0%','5%','10%','20%']
        heat(ax,pivot)
        ax.set_title(('C   Stromal islands' if not i else '       Regional density')+'   /   Rejections (%)',fontsize=11)
        ax.set_xlabel('Spill probability   ·   300 tissues × 200 clones',labelpad=9)
    save(fig,root,1)

def benchmark(root):
    base = root/'results/E3/tables'
    if not (base/'fpr.parquet').exists():
        return
    gate = __import__('json').loads((root/'results/gates/G2.json').read_text())
    gen = gate['generator']
    tab = pd.read_parquet(base/'clone_metrics.parquet')
    all_states = tab[(tab.generator==gen)&(tab['size']>=100)]
    tab = all_states[all_states.state=='released']
    if not len(tab):
        return
    qq = pd.read_parquet(base/'qq.parquet')
    qq = qq[(qq.generator==gen)&(qq['size']>=100)&(qq.state=='released')]
    keys = ['platform','test','gene_class']
    rates = tab.groupby(keys)[['reject','genes']].sum().reset_index()
    rates['rate']=rates.reject/rates.genes
    rates.to_csv(base/'Fig3a.tsv',sep='\t',index=False)
    strata = len(tab[['platform','test']].drop_duplicates())
    fig,axes = plt.subplots(2,2,figsize=(13,max(9,5+strata*.27)),
                            height_ratios=[max(4,strata*.27),4],layout='constrained')
    a,b,c,d = axes.ravel()
    plat = sorted(tab.platform.unique())
    tests = sorted(tab.test.unique())
    pivot = rates.pivot(index=['platform','test'],columns='gene_class',values='rate')
    pivot.index = [p+' · '+t for p,t in pivot.index]
    heat(a,pivot,.5)
    stages = tab.drop_duplicates(['dataset','section_id','test','generator','size','clone'])
    summary = stages.groupby(['platform','test']).hits.quantile([.5,.9]).unstack()
    summary.to_csv(base/'Fig3b.tsv',sep='\t')
    for j,(k,r) in enumerate(summary.iterrows()):
        b.plot(r.values,[j,j],color=ORANGE)
        for q,m in zip([.5,.9],['o','|']):
            b.plot(r[q],j,m,color=ORANGE,ms=7)
    b.set_yticks(range(len(summary)),[p+' · '+t for p,t in summary.index])
    b.set_ylim(len(summary)-.5,-.5)
    b.tick_params(axis='y',labelsize=9)
    a.tick_params(axis='y',labelsize=9)
    if summary.max().max()>=100:
        b.set_xscale('asinh',linear_width=1)
        ticks = [x for x in [0,1,10,100,1000,5000,10000] if x<=summary.max().max()]
        b.set_xticks(ticks,[f'{x:,}' for x in ticks])
        b.minorticks_off()
        b.set_xlim(-.35,summary.max().max()*1.65)
    b.set_xlabel('BH discoveries per clone   ·   dot median, bar 90th percentile')
    c.plot([0,1],[0,1],ls='--',c=GRAY)
    keep = qq[qq.test.isin(['T1','T2'])].groupby(['platform','test','expected'])['observed'].mean().reset_index()
    keep.to_csv(base/'Fig3c.tsv',sep='\t',index=False)
    for (p,t),g in keep.groupby(['platform','test']):
        c.plot(g.expected,g.observed,color=ORANGE if t=='T2' else GRAY,label=p+' '+t,
               marker='o^sDvP*X'[plat.index(p)%8],markevery=14,ms=4)
    c.set(xlabel='Uniform quantile',ylabel='Mean empirical quantile')
    c.legend(frameon=False,fontsize=7)
    slot = d.get_subplotspec()
    d.remove()
    ax_size,ax_compact = [fig.add_subplot(x) for x in slot.subgridspec(1,2)]
    subset = tab[tab.test.isin(['T1','T2'])]
    subset = subset[subset.test==subset.groupby(['dataset','section_id']).test.transform('max')].copy()
    size = subset.groupby(['platform','size']).agg({'reject':'sum','genes':'sum','same':'mean'}).reset_index()
    size['rate']=size.reject/size.genes
    size.to_csv(base/'Fig3d.tsv',sep='\t',index=False)
    # Summarise along the observed distribution without rounding small fractions to zero.
    subset['bin'] = pd.cut(subset['same'],[-.001,0,.01,.025,.05,.1,.2,.4,.6,.8,1.001])
    geom = subset.groupby(['platform','bin'],observed=True).agg(
        reject=('reject','sum'),genes=('genes','sum'),same=('same','mean'),
        sections=('section_id','nunique')).reset_index()
    geom['rate'] = geom.reject/geom.genes
    geom.to_csv(base/'Fig3e.tsv',sep='\t',index=False)
    for ax,points,col,label in [(ax_size,size,'size','Cells per clone'),
                                 (ax_compact,geom,'same','Within-clone fraction')]:
        ax.axhline(.05,ls='--',color=GRAY,lw=1)
        for p,g in points.groupby('platform'):
            i=plat.index(p)
            ax.plot(g[col],g.rate,marker='o^sDvP*X'[i%8],color=ORANGE,ls=['-',':','--','-.'][i%4],label=p,ms=5)
        ax.set_xlabel(label)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_ylim(bottom=0)
    if not size.empty:
        ax_size.set_xscale('log')
        ax_size.set_xticks(sorted(size['size'].unique()),[str(i) for i in sorted(size['size'].unique())])
        ax_size.minorticks_off()
    ax_size.legend(frameon=False,fontsize=7)
    n = len(tab[['dataset','section_id']].drop_duplicates())
    for axis,label in zip([a,b,c,ax_size,ax_compact],['A   Rejections (%) at nominal 5%','B   False discoveries',
                                       'C   Null quantiles','D   Size','E   Contact']):
        axis.set_title(f'{label}  /  {n} sections',size=10)
    shape = 'transferred shapes' if gen=='transplant' else 'growth model'
    fig.suptitle(f'Released counts   ·   {shape}   ·   sizes ≥ 100',size=15,weight='bold')
    save(fig,root,3)
    mechanism_panels(root,all_states)
    primary_panel(root,gate)


def primary_panel(root,gate):
    """Show both protected endpoints including the lower of the two rates."""
    records = []
    for row in gate['inputs'].get('platforms',[]):
        if row['state']!='released':
            continue
        for c in row['candidates']:
            records.append(dict(platform=row['platform'],endpoint=c['gene_class'],
                **{k:c[k] for k in ('sections','unit','rate','lo','hi','tests','rejections')},
                selected=c['gene_class']==row['gene_class']))
    if not records:
        return
    table = pd.DataFrame(records)
    base = root/'results/E3'
    table.to_csv(base/'tables/primary_endpoints.tsv',sep='\t',index=False)
    names = {'score':'Summed markers','foreign':'Individual markers','high':'Intrinsic · upper third'}
    order = [c for c in names if c in set(table.endpoint)]
    platforms = list(dict.fromkeys(table.platform))
    fig,axes = plt.subplots(1,len(order),squeeze=False,figsize=(3.9*len(order)+2.2,1.9+.78*len(platforms)),
                           sharey=True)
    for i,(ax,kind) in enumerate(zip(axes.ravel(),order)):
        data = table[table.endpoint==kind].set_index('platform')
        ax.set_title(f'{chr(65+i)}   {names[kind]}',size=11,pad=14)
        ax.axvline(.05,ls='--',lw=1,c=GRAY)
        ax.axvline(.15,ls=':',lw=1.3,c=INK)
        for j,p in enumerate(platforms):
            if p not in data.index:
                continue
            r = data.loc[p]
            ax.errorbar(r.rate,j,xerr=[[r.rate-r.lo],[r.hi-r.rate]],capsize=3,
                        marker='o' if r.unit=='section' else 'D',mfc=ORANGE if r.selected else 'white',
                        color=ORANGE,lw=2,ms=7)
            ax.text(.985,j-.17,f'{r.rate:.1%}',ha='right',va='center',color=INK,size=11,weight='bold',
                    transform=ax.get_yaxis_transform())
            ax.text(.985,j+.14,f'{int(r.tests):,} tests',ha='right',va='center',color=GRAY,size=9,
                    transform=ax.get_yaxis_transform())
        ax.set_ylim(len(platforms)-.45,-.55)
        xmax = max(.3,float(table.hi.max())*1.52)
        ax.set_xlim(-.015,xmax)
        ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.set_xticks(np.arange(0,xmax,.2 if xmax>.5 else .1))
        ax.spines[['left']].set_visible(False)
        ax.set_yticks(range(len(platforms)),[f"{p}\n{int(table.loc[table.platform==p,'sections'].max())} sections"
                                             for p in platforms])
        ax.tick_params(axis='y',length=0,pad=11)
        ax.set_xlabel('Rejection rate',labelpad=7)
    fig.subplots_adjust(left=.215 if len(order)>1 else .32,right=.98,top=.81,bottom=.245,wspace=.10)
    fig.text(.56,.035,'Dashed  5% nominal      ·      Dotted  15% threshold      ·      Bars  95% intervals',
             color=GRAY,ha='center',fontsize=9)
    fig.savefig(base/'figures/primary_endpoints.png',dpi=220,bbox_inches='tight')
    fig.savefig(base/'figures/primary_endpoints.pdf',bbox_inches='tight')
    plt.close(fig)


def mechanism_panels(root, frame):
    """Use exactly the mask contrasts and weighting used at G2."""
    frame = frame[frame.test.isin(['T1','T2'])].copy()
    frame = frame[frame.test==frame.groupby(['dataset','section_id']).test.transform('max')]
    keys = ['dataset','section_id','platform','size','clone']
    raw = frame[frame.state=='released']
    def frequency(tab):
        s = tab.groupby(keys,observed=True)[['reject','genes']].sum()
        return s.reject/s.genes
    pairs = []
    def add(a,b,label,left,right):
        x = pd.concat([frequency(a).rename('left'),frequency(b).rename('right')],axis=1).dropna()
        if x.empty:
            return
        y = x.groupby(level=[0,1,2]).mean()
        y['masks'] = x.groupby(level=[0,1,2]).size()
        pairs.append(y.reset_index().assign(contrast=label,first=left,second=right))
    for state in sorted(set(frame.state)-{'released'}):
        add(raw,frame[frame.state==state],'Measurement','Released',
            'Nucleus only' if state=='nuclear' else state)
    add(raw[raw.gene_class.isin(['high','middle','low'])],raw[raw.gene_class=='foreign'],
        'Gene class','Intrinsic','Foreign')
    if not pairs:
        return
    all_pairs = pd.concat(pairs,ignore_index=True)
    all_pairs.to_csv(root/'results/E3/tables/Fig4.tsv',sep='\t',index=False)
    fig,axes = plt.subplots(1,len(pairs),figsize=(5*len(pairs)+.8,4.7),sharey=True,squeeze=False)
    platforms = sorted(all_pairs.platform.unique())
    marks = 'o^sDvP*X'
    for i,(ax,part) in enumerate(zip(axes.ravel(),pairs)):
        for r in part.itertuples():
            j = platforms.index(r.platform)
            ax.plot([0,1],[r.left,r.right],marker=marks[j%len(marks)],c=ORANGE,
                    ms=5,mec='white',mew=.35,lw=1,alpha=.72)
        ax.axhline(.05,ls='--',c=GRAY,lw=1)
        ax.set(xticks=[0,1],xticklabels=[part['first'].iat[0],part.second.iat[0]],xlim=(-.28,1.28))
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_title(f'{chr(65+i)}   {part.contrast.iat[0]}   /   {len(part)} paired sections',fontsize=11)
        ax.tick_params(axis='x',length=0,pad=9)
    axes[0,0].set_ylabel('Mean rejection rate per null clone')
    axes[0,0].set_ylim(bottom=0,top=max(.085,all_pairs[['left','right']].max().max()*1.08))
    handles = [Line2D([],[],color=ORANGE,marker=marks[j%len(marks)],label=p)
               for j,p in enumerate(platforms)]
    fig.legend(handles=handles,loc='lower center',frameon=False,fontsize=9,ncol=min(len(handles),3))
    fig.subplots_adjust(left=.1 if len(pairs)>1 else .17,right=.975,bottom=.22,top=.88,wspace=.12)
    save(fig,root,4)


def reanalysis(root):
    base = root/'results/E5/tables'
    if not (base/'calls.parquet').exists():
        return
    all_calls = pd.read_parquet(base/'calls.parquet')
    calls = all_calls[all_calls.primary & all_calls.original_call].copy().sort_values(
        ['study','original_q','gene'],ignore_index=True)
    if calls.empty:
        return
    calls.to_csv(base/'Fig6.tsv',sep='\t',index=False)
    ncols = max(1,int(np.ceil(len(calls)/38)))
    panels = np.array_split(np.arange(len(calls)),ncols)
    fig,axes = plt.subplots(1,ncols,figsize=(5*ncols+1,2.1+.235*max(len(v) for v in panels)),
                             squeeze=False,sharex=True,layout='constrained')
    for ax,ids in zip(axes.ravel(),panels):
        part = calls.iloc[ids]
        original,local = -np.log10(part.original_q),-np.log10(part.selected_q)
        y = np.arange(len(part))
        ax.hlines(y,original,local,color='#c4ccd0',lw=1.5)
        ax.plot(original,y,'o',color=ORANGE,ms=5,label='unrestricted')
        ax.plot(local,y,'D',color=BLUE,ms=4,label='local')
        ax.axvline(-np.log10(.05),ls='--',color=GRAY,lw=.9)
        ax.set_yticks(y,part.gene,fontsize=8)
        ax.set_xlabel('−log₁₀ adjusted p')
        ax.invert_yaxis()
        ax.set_title(f'{len(ids)} calls · paired tests',fontsize=10)
        ax.legend(loc='lower center',bbox_to_anchor=(.5,1.09),frameon=False,ncol=2,fontsize=8)
    fig.suptitle('Lineage autocorrelation   /   '+('Exploratory analysis' if calls.exploratory.any() else 'Local sensitivity'),size=14)
    folder = root/'results/E5/figures'
    folder.mkdir(exist_ok=True,parents=True)
    fig.savefig(folder/'Fig6.png',dpi=220,bbox_inches='tight')
    fig.savefig(folder/'Fig6.pdf',bbox_inches='tight')
    plt.close(fig)


def score_panel(root,seed):
    """Summed markers are descriptive and were not part of method selection."""
    from .gates import pooled
    base = root/'results/E4'
    path = base/'tables/score_sensitivity_masks.parquet'
    if not path.exists():
        return
    masks = pd.read_parquet(path)
    rows = []
    for (platform,method),part in masks.groupby(['platform','null'],observed=True):
        keep = part[part.status=='matched'].copy()
        row = dict(platform=platform,method=method,attempts=len(part),matched=len(keep))
        if len(keep):
            estimates = pooled(keep.rename(columns={'hits_199':'reject','tests':'genes'}),seed)
            row.update(**estimates)
            row['double_resolution'] = keep.hits_399.sum()/keep.tests.sum()
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary.to_csv(base/'tables/score_rates.tsv',sep='\t',index=False)
    if 'rate' not in summary:
        return
    panels = sorted(summary.platform.unique())
    fig,axes = plt.subplots(1,len(panels),figsize=(3.9*len(panels)+1.4,4.4),squeeze=False,sharey=True)
    names = ['Scramble','Regrow','Relocate','Shift','Local pairs']
    sites = np.arange(len(names))
    for ax,platform in zip(axes.ravel(),panels):
        part = summary[summary.platform==platform]
        ax.axvspan(.03,.07,color='#daedf4')
        ax.axvline(.05,ls='--',color=GRAY,lw=1)
        for r in part.itertuples():
            j = int(r.method[1:])
            if r.matched:
                color = BLUE if j else ORANGE
                ax.errorbar(r.rate,j,xerr=[[r.rate-r.lo],[r.hi-r.rate]],capsize=3,marker='o' if r.unit=='section' else 'D',
                            color=color,ms=6,lw=1.6)
                text = f'{r.rate:.1%}'
            else:
                text='Unavailable'
            ax.text(.99,j-.17,text,ha='right',va='center',size=10,weight='bold',transform=ax.get_yaxis_transform())
            ax.text(.99,j+.16,f'{int(r.matched):,} / {int(r.attempts):,}',ha='right',va='center',size=9,
                    color=GRAY,transform=ax.get_yaxis_transform())
        ax.set_yticks(sites,[f'N{j}   {n}' for j,n in enumerate(names)])
        ax.set_ylim(len(names)-.44,-.56)
        ax.tick_params(axis='y',length=0,pad=8)
        ax.set_xlim(-.02,max(.75,summary.hi.max()*1.5))
        ax.set_xticks(np.arange(0,.61,.2))
        ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.set_title(platform,size=11,pad=12)
        ax.set_xlabel('Rejection rate',labelpad=7)
        ax.spines[['left']].set_visible(False)
    fig.subplots_adjust(left=.14,right=.98,top=.88,bottom=.245,wspace=.16)
    fig.text(.56,.035,'Matched / attempted labels   ·   Bars show 95% intervals   ·   Shading marks the 3–7% band',
             color=GRAY,ha='center',size=10)
    fig.savefig(base/'figures/score_rates.png',dpi=220,bbox_inches='tight')
    fig.savefig(base/'figures/score_rates.pdf',bbox_inches='tight')
    plt.close(fig)

