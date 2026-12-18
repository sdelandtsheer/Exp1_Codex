"""Panel data for Fig 1. Only coarse grouped display locations leave the cache."""
import numpy as np
import pandas as pd
from bank import Tissue,read,setup,LOCAL,RES,rng,move


def main():
    key="S2/GSM7780153"
    t=Tissue(key,read(key))
    setup(t)
    def get(g):
        q=np.load(LOCAL/key/f'base_100_{g}.npy')
        return q[q[:,0]>=0][0]
    observed=get('compact')
    a=t.xy[observed]
    anchors=rng(key,'base',100,'compact','anchors',0).integers(t.n,size=6000)
    q,_,_=move(t.grid,t.span,a-a[:100].mean(0),anchors,np.zeros(len(anchors)),2,100,1)
    assert len(q)==1
    data=pd.DataFrame(np.floor(t.xy*t.pitch/60).astype(int),columns=['x','y'])
    data['cells']=1
    data['panel']=t.y[:,0].astype(int)
    for name,ids in [('A',get('scatter')),('B',observed),('C',get('KP0')),('D',q[0])]:
        for suffix,g in [('1',ids[:100]),('2',ids[100:])]:
            data[name+suffix]=0
            data.loc[g,name+suffix]=1
    data.groupby(['x','y']).sum().reset_index().to_csv(RES/'map.tsv',index=False,sep='\t',lineterminator='\n')


if __name__=="__main__":
    main()
