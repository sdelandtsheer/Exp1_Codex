"""Review sensitivity. Separate the two fit requirements and repeat training cutoffs."""
from bank import LOCK, LOCAL, RES, Tissue, read, setup, move, rank, rng
from analysis import call, quantile_rule, save, estimate
import numpy as np
import pandas as pd


def fit():
    p=pd.read_parquet(RES/'scores.parquet').query("rule=='base' and generator=='compact'")
    rows=[]
    for key,donor,_,split in LOCK['sections']:
        if split!='test':
            continue
        t=Tissue(key,read(key))
        setup(t)
        z=p[p.section==key].pivot(index='rep',columns='method',values='panel_0').reindex(columns=['Reflect','Field'])
        y=t.y[:,0]
        for j,a in enumerate(np.load(LOCAL/key/'base_100_compact.npy')[:60,:100]):
            anchor=rng(t.key,t.rule,100,'compact','anchors',j).integers(t.n,size=6000)
            q,info,status=move(t.grid,t.span,t.xy[a]-t.xy[a].mean(0),anchor,np.zeros(6000),2,100,199)
            focal=rank(y[a].sum(),y[q].sum(1)) if len(q)==199 else np.nan
            assert np.isnan(z.Field[j]) or np.isfinite(focal)
            rows.append(dict(donor=donor,rep=j,unfiltered=z.Reflect[j],focal=focal,
                             field=z.Field[j],count=len(q),attempts=len(status)))
    out=pd.DataFrame(rows)
    save(out,'fit')
    results=[]
    for which,x in [('available',out),('common',out.dropna())]:
        for method in ['unfiltered','focal','field']:
            a=x.dropna(subset=[method])
            rates=a[method].le(.05).groupby(a.donor).mean()
            results.append(dict(support=which,method=method,planned=len(out),tested=len(a),
                coverage=len(a)/len(out),**estimate(rates)))
    save(results,'fit_summary')
    train=p.loc[p.split=='train','donor'].unique()
    reports=[]
    for method in ['N0','Rigid','Reflect','Field']:
        q=p[p.method==method]
        for left in train:
            x=q[(q.split=='train')&(q.donor!=left)]
            test=q[q.split=='test']
            h=quantile_rule(x.panel_0,1/x.groupby('donor').rep.transform('size'))
            reports.append(dict(method=method,omitted=left,train=x.donor.nunique(),targets=len(x),
                threshold=h[0],fraction=h[1],patients=test.donor.nunique(),
                baseline=call(test.panel_0,h).groupby(test.donor).mean().mean(),
                detection=call(test.panel_20,h).groupby(test.donor).mean().mean()))
    save(reports,'omit_training')
    save(pd.DataFrame(reports).groupby('method').agg(low=('baseline','min'),high=('baseline','max'),
        min_power=('detection','min'),max_power=('detection','max')).reset_index(),'training_range')


if __name__=='__main__':
    fit()
