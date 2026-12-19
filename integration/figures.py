"""Rebuild all six publication figures and their source tables from locked results."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

I=Path(__file__).resolve().parent
R=I/'results'
F=I/'figures'
D=F/'source'
T=I/'regions/tables'
BLUE='#116b83'
RED='#bb4b27'
INK='#1e3442'
GRAY='#73858e'
GOLD='#b07416'
GRID='#d8e2e4'
PURPLE='#734d89'
METHODS=['N0','N0z','Regrow','Oracle','Rigid','Reflect','Field']
COLORS=[RED,GOLD,'#8595aa','#34495e',BLUE,'#238568',PURPLE]
plt.rcParams.update({'font.size':8.2,'axes.titlesize':9.2,'axes.titleweight':'bold',
 'axes.titlelocation':'left','axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':GRAY,'xtick.color':INK,'ytick.color':INK,'axes.labelcolor':INK,
 'text.color':INK,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none',
 'svg.hashsalt':'spaceclones','xtick.labelsize':7.6,'ytick.labelsize':7.6,
 'lines.linewidth':1.4,'axes.linewidth':.6,'axes.titlepad':8,'axes.labelpad':5})


def read(name,root=R):
    return pd.read_csv(root/(name+'.tsv'),sep='\t')


def source(df,name):
    df.to_csv(D/(name+'.csv'),index=False,lineterminator='\n')
    return df


def export(fig,n):
    for fmt in ['png','pdf','svg']:
        meta={'CreationDate':None,'Creator':None} if fmt=='pdf' else {'Date':None} if fmt=='svg' else {}
        fig.savefig(F/f'Fig{n}.{fmt}',dpi=320,metadata=meta,facecolor='white')
    plt.close(fig)


def tidy(ax,x=False):
    ax.grid(axis='x' if x else 'y',lw=.55,color=GRID)
    ax.set_axisbelow(True)
    ax.tick_params(length=2.3,pad=3)


def fig1():
    t=source(read('map'),'1')
    fig,axes=plt.subplots(2,2,figsize=(6.65,5.25))
    fig.subplots_adjust(left=.03,right=.97,top=.9,bottom=.07,wspace=.07,hspace=.24)
    for k,ax,title in zip('ABCD',axes.flat,['Scattered','Compact field','Transferred outline','Joint relocation']):
        ax.set_title(k+'   '+title,loc='left',pad=2)
        ax.set_aspect('equal')
        ax.axis('off')
        ax.scatter(t.x,t.y,s=2.0,c=np.clip(t.panel/t.cells,0,1),cmap='Greys',vmin=-.2,vmax=1.6,
                   marker='s',linewidth=0)
        for j,color in zip(['1','2'],[RED,BLUE]):
            v=t[k+j]>0
            ax.scatter(t.x[v],t.y[v],s=7+2.5*t.loc[v,k+j],c=color,lw=.23,edgecolor='white')
        ax.plot([2,2+1000/60],[-4,-4],color=INK,lw=1.6)
        ax.text(21,-4,'1 mm',ha='left',va='center',fontsize=7)
    fig.legend(handles=[Line2D([],[],marker='o',ls='',color=c,label=l) for c,l in
                        [(RED,'Focal group'),(BLUE,'Second group'),(GRAY,'Eligible tissue')]],
               ncol=3,loc='upper center',bbox_to_anchor=(.5,1.005))
    fig.text(.5,.015,'Darker tissue bins contain more immune-marker molecules per eligible cell.',ha='center',size=7.6)
    export(fig,1)


def paired(ax,t,labels):
    yy=np.arange(len(t))[::-1]
    ax.axvline(5,lw=.9,ls='--',color=GRAY)
    ax.hlines(yy,100*t.scatter,100*t.compact,color='#9aadb3',lw=1.1)
    ax.scatter(100*t.scatter,yy,s=21,c=BLUE,zorder=3,label='Scattered')
    ax.scatter(100*t.compact,yy,s=22,c=RED,marker='D',zorder=3,label='Compact')
    ax.set(yticks=yy,yticklabels=labels,xlabel='Rejection (%)',xlim=(-2,76),xticks=[0,20,40,60])
    tidy(ax,True)


def fig2():
    d=source(read('paired_sections'),'2ab')
    x=d[d.split=='test'].sort_values('delta')
    z=d[d.split=='context'].sort_values(['assay','donor'])
    fig=plt.figure(figsize=(6.65,5.2))
    a=fig.add_axes([.09,.4,.36,.48])
    b=fig.add_axes([.655,.4,.32,.48])
    paired(a,x,x.donor)
    paired(b,z,[{'GSM7780153':'S2 sec. 1','GSM7780154':'S2 sec. 2'}.get(r.section.split('/')[-1],
         r.assay+' '+r.donor if r.assay=='Xenium' else r.section.split('/')[-1] if r.assay=='Beads'
         else 'S3000' if r.assay=='Bins' else r.assay)
          for r in z.itertuples()])
    a.set_title('A   Held-out breast sections')
    b.set_title('B   Other sections')
    fig.legend(*a.get_legend_handles_labels(),loc='upper center',ncol=2,bbox_to_anchor=(.5,1.007))
    h=read('reconciliation',I/'audit')
    h=source(h[h.metric.isin(['score_rejection','foreign_rejection'])],'2c')
    c=fig.add_axes([.09,.095,.875,.155])
    for j,k in enumerate(['score_rejection','foreign_rejection']):
        q=h[h.metric==k]
        c.bar(np.arange(6)+.34*j,q.estimate*100,.33,color=[INK,'#82b3bb'][j],label=['Marker sum','Single genes'][j])
        if j==0:
            labs=[('A  ' if r.study=='Codex' else 'B  ')+{'bead array':'Beads','MERFISH/MERSCOPE':'MERFISH'}.get(r.stratum,r.stratum) for r in q.itertuples()]
    c.set_title('C   Earlier studies',pad=4)
    c.set(xticks=np.arange(6)+.17,xticklabels=labs,yticks=[0,25,50],ylabel='Rejection (%)')
    c.legend(loc='lower right',bbox_to_anchor=(1,.99),ncol=2,fontsize=7.5)
    c.axhline(5,lw=.8,ls='--',color=GRAY)
    tidy(c)
    export(fig,2)

def fig3():
    dd=read('geometry')
    feat=['panel','CD4','CD8A','MS4A1','depth','epithelial','normalized','log','shuffled']
    ids=['Marker sum','CD4','CD8A','MS4A1','Library size','EPCAM','Fraction','Log scale','Shuffled']
    x=source(dd.query("metric=='rate' and test=='T2' and split=='test' and generator!='delta'"),'3a')
    fig=plt.figure(figsize=(6.65,4.7))
    a=fig.add_axes([.16,.19,.33,.655])
    a.set_title('A   Feature and scale',pad=10)
    for k,color,offset in [('compact',RED,.12),('scatter',BLUE,-.12)]:
        u=x[x.generator==k].set_index('feature').loc[feat]
        a.errorbar(100*u['mean'],np.arange(len(u))[::-1]+offset,xerr=100*np.stack([u['mean']-u.lo,u.hi-u['mean']]),
            fmt='o',ms=4,color=color,lw=1.1,label='Compact' if offset>0 else 'Scattered')
    a.axvline(5,ls='--',color=GRAY,lw=.8)
    a.set(yticks=np.arange(len(ids))[::-1],yticklabels=ids,xlabel='Mean rejection (%)',xlim=(-2,80))
    tidy(a,True)
    fig.legend(*a.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.495,1),ncol=2)
    b=fig.add_axes([.65,.59,.31,.255])
    q=read('m1')
    s=source(q[(q.section.str.startswith('S2/'))&(q['size']==100)&(q.generator=='compact')&
             (q.feature=='panel')&(q.test=='T2')],'3b')
    for j,k in enumerate(['GSM7780153','GSM7780154']):
        v=s[s.section.str.endswith(k)].set_index('rule').loc[['base','epithelial','expanded']]
        b.bar(np.arange(3)+j*.34,100*v.rate,width=.32,color=[BLUE,RED][j])
    b.set(xticks=[.17,1.17,2.17],xticklabels=['Malignant','EPCAM/KRT8','All'],ylim=(0,85),ylabel='Rejection (%)')
    b.set_title('B   Eligibility in one biopsy')
    tidy(b)
    c=fig.add_axes([.65,.19,.31,.225])
    w=source(q[(q.section.str.startswith('S2/'))&(q['size']==100)&(q.rule=='base')&
             (q.generator=='compact')&q.feature.isin(['panel','nuclear'])],'3c')
    for j,k in enumerate(['GSM7780153','GSM7780154']):
        v=w[w.section.str.endswith(k)].set_index('feature').loc[['panel','nuclear']]
        c.bar(np.arange(2)+j*.34,v.rate*100,width=.32,color=[BLUE,RED][j],label=f'Section {j+1}')
    c.set(xticks=[.17,1.17],xticklabels=['Assigned','Nuclear'],ylabel='Rejection (%)')
    c.set_title('C   Counting compartment')
    tidy(c)
    c.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.22),fontsize=7.6)
    export(fig,3)


def fig6():
    fig,ax=plt.subplots(2,2,figsize=(6.65,4.82))
    fig.subplots_adjust(left=.1,bottom=.115,right=.965,top=.92,wspace=.39,hspace=.61)
    z=source(read('annotated_splits',T),'6ab')
    q=source(read('split_summary',T).query("family=='all' and assignments=='all'"),'6c')
    u=source(read('r3_budget',T).query("platform=='Xenium' and unit=='clone'"),'6d')
    for j,test in enumerate(['section_rank','region_welch','pseudobulk_blocked']):
        col=[RED,BLUE,INK][j]
        label=['Spot ranks','Region means','Blocked totals'][j]
        for c,kind in enumerate(['rate','disc']):
            a=ax[0,c]
            x=np.sort(z[kind+'_'+test].dropna())*(100 if not c else 1)
            a.step(x,np.arange(1,len(x)+1)/len(x),color=col,label=label,where='post')
            tidy(a)
    ax[0,0].axvline(5,color=GRAY,lw=.8,ls='--')
    ax[0,0].set(xlabel='Significant genes (%)',ylabel='Fraction of splits')
    ax[0,0].set_title('A   Nominal tests')
    ax[0,1].set_xscale('symlog',linthresh=1)
    ax[0,1].set(xticks=[0,1,10,100,1000],xticklabels=['0','1','10','100','1000'],xlabel='Discoveries per split')
    ax[0,1].set_title('B   Multiplicity adjustment')
    ax[0,1].legend(loc='center left',fontsize=7.2,handlelength=1.3)
    c=ax[1,0]
    for j,method in enumerate(['section_rank','region_welch']):
        v=q[q.method==method].set_index('layout').loc[['annotated','shuffle','kp_support','tissue']]
        c.bar(np.arange(4)+j*.33,100*v.rate,width=.32,color=[RED,BLUE][j])
    c.set(xticks=np.arange(4)+.16,xticklabels=['KP','Shuffle','Patch¹','Patch²'],ylabel='Rejection (%)')
    c.axhline(5,lw=.8,color=GRAY,ls='--')
    c.set_title('C   Region definitions')
    tidy(c)
    d=ax[1,1]
    sel=u[u.budget==2000].sort_values('effect')
    for j,k in enumerate(['many_rate','few_rate']):
        d.plot(100*sel.effect,100*sel[k],marker='o',ms=4,color=[BLUE,GOLD][j],label=['20 × 100','5 × 400'][j])
    d.set(xlabel='Added expression (%)',ylabel='Significant tests (%)',xticks=[0,20,40],ylim=(0,50))
    d.legend(loc='upper left',fontsize=7.2)
    d.set_title('D   Cells per group')
    tidy(d)
    export(fig,6)


def fig4():
    q=source(read('coverage').query("split=='test' and rule=='base' and generator=='compact' and method in @METHODS"),'4')
    ids=['B'+str(i) for i in [1,2,3,4,5,6,7,8,9,10,11,12,13]]
    a=q.pivot(index='donor',columns='method',values='rate').loc[ids,METHODS]
    u=q.pivot(index='donor',columns='method',values='coverage').loc[ids,'Field']
    fig=plt.figure(figsize=(6.65,4.65))
    ax=fig.add_axes([.075,.125,.655,.758])
    b=fig.add_axes([.773,.125,.19,.758])
    ax.set_title('A   Significant groups at nominal 5%')
    b.set_title('B   Field coverage')
    for i,donor in enumerate(ids):
        for j,method in enumerate(METHODS):
            v=a.loc[donor,method]
            low=u[donor]<.9 and method=='Field'
            color=('#f0f3f5' if pd.isna(v) else '#e4eff7' if v<.03 else '#c3e6dc' if v<=.07
                   else '#f7d8b8' if v<=.15 else '#ad492c')
            ax.add_patch(plt.Rectangle((j-.5,i-.5),1,1,facecolor=color,edgecolor='white',lw=1))
            ax.text(j,i,'—' if pd.isna(v) else f'{100*v:.1f}'+('*' if low else ''),
                    ha='center',va='center',size=7.3,color='white' if v>.15 else INK)
        b.barh(i,u[donor]*100,height=.72,color=PURPLE if u[donor]>=.9 else GRAY)
        b.text(102,i,f'{u[donor]*100:g}',ha='left',va='center',size=7)
    ax.set(xlim=(-.5,6.5),ylim=(12.5,-.5),xticks=np.arange(7),xticklabels=METHODS,
           yticks=np.arange(13),yticklabels=ids)
    for spine in ax.spines.values(): spine.set_visible(False)
    ax.tick_params(length=0)
    b.axvline(90,ls=':',color=INK,lw=.9)
    b.set(ylim=(12.5,-.5),xlim=(0,130),xticks=[0,50,100],yticks=[],xlabel='Usable (%)')
    b.spines['left'].set_visible(False)
    fig.text(.075,.025,'Blue <3%     Green 3–7%     Orange >7%     Dark >15%     * Fit below 90%     — No complete test',size=7.4)
    export(fig,4)


def fig5():
    u=source(read('performance').query("feature=='panel' and arm=='method' and scope=='available' and method in @METHODS"),'5ab')
    v=source(read('roc').query("method in @METHODS"),'5c')
    fig,ax=plt.subplots(1,3,figsize=(6.65,3.8))
    fig.subplots_adjust(left=.11,right=.96,bottom=.315,top=.83,wspace=.43)
    for j,(m,c) in enumerate(zip(METHODS,COLORS)):
        a=u[u.method==m]
        k=len(METHODS)-1-j
        for h,metric in enumerate(['nominal','transferred']):
            sel=a[(a.metric==metric)&a.effect.isin([0,20])].sort_values('effect')
            x=sel['mean'].to_numpy()*100
            ax[h].plot(x,[k,k],color=c)
            ax[h].scatter(x[0],k,facecolors='white',edgecolors=c,s=27,lw=1,zorder=3)
            ax[h].scatter(x[1],k,color=c,s=20,marker='D',zorder=4)
        w=v[v.method==m].groupby('alpha').detection.mean()
        ax[2].plot(w.index*100,100*w.values,color=c,label=m,lw=1.3,ls=['-','--',':','-.','-','--','-'][j])
    for j in [0,1]:
        ax[j].set(yticks=np.arange(7),yticklabels=METHODS[::-1] if j==0 else [],ylim=(-.6,6.6),
                  xlabel='Rejection (%)',xlim=(0,[52,16][j]),xticks=[[0,25,50],[0,5,10,15]][j])
        ax[j].axvline(5,color=GRAY,ls=':',lw=.8)
        tidy(ax[j],True)
    ax[2].plot([0,20],[0,20],ls=':',lw=.85,color=GRAY)
    ax[2].set(xlabel='Matched error (%)',ylabel='Detection (%)',xlim=(0,20),xticks=[0,10,20])
    tidy(ax[2])
    for a,l in zip(ax,['A   Nominal','B   Transferred','C   Shared groups']):
        a.set_title(l,fontsize=8.7)
    fig.legend(*ax[2].get_legend_handles_labels(),ncol=4,loc='lower center',bbox_to_anchor=(.5,.025),fontsize=7.5)
    fig.text(.5,.957,'Circles show baseline rejection. Diamonds show detection after adding transcripts.',ha='center',size=7.6)
    export(fig,5)


if __name__=='__main__':
    D.mkdir(parents=True,exist_ok=True)
    for fn in [fig1,fig2,fig3,fig4,fig5,fig6]:
        fn()
