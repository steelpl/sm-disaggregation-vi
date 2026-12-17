"""Calendar uncertainty and spatial resolution check within common 9 km areas."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from fine import METHODS
from sites import OUT


def inspect(base):
    days = pd.read_csv(base/'fine_spatial_private.csv.gz',parse_dates=['date'])
    pairs = pd.read_csv(base/'fine_matches_private.csv.gz',parse_dates=['date'])
    rng=np.random.default_rng(20261217)
    weights={}
    for yr in [2022,2024]:
        n=366 if yr==2024 else 365
        s=rng.integers(n,size=(5000,13))
        ix=((s[:,:,None]+np.arange(30))%n).reshape(5000,-1)[:,:n]
        w=np.zeros((5001,n))
        w[0,:]=1.
        np.add.at(w,(np.arange(1,5001)[:,None],ix),1.)
        weights[yr]=w
    rows=[]
    for label,flags in [('all',[1,2]),('SMAP',[1]),('PGMN',[2])]:
        f=days[days.flag.isin(flags)]
        values=[]
        for parent,g in f.groupby('parent'):
            matrix=g.pivot(index='date',columns='method',values='mse')[list(METHODS)]
            w=weights[matrix.index.year[0]][:,matrix.index.day_of_year.to_numpy()-1]
            assert (w.sum(1)>0).all() and not matrix.isna().any().any()
            values.append(w@matrix.values/w.sum(1)[:,None])
        assert len(values)==3
        mse=np.mean(values,axis=0)
        for j,key in enumerate(METHODS):
            skill=1-mse[:,j]/mse[:,0]
            lo,hi=np.percentile(skill[1:],[2.5,97.5])
            rows.append(dict(subset=label,method=key,days=len(f)//len(METHODS),
                             rmse=np.sqrt(mse[0,j]),skill=skill[0],lo=lo,hi=hi))
    score=pd.DataFrame(rows)
    score.to_csv(OUT/'ismn_summary.csv',index=False,float_format='%.9g')
    print(score[score.subset=='all'].round(6).to_string(index=False))
    # One vote per distinct supported 1 km pixel, then demean inside 9 km tiles.
    cols=['observed',*METHODS]
    p=pairs.groupby(['network','parent','date','i','j'],as_index=False)[cols].mean()
    p['group9']=(p.i//9)*4+p.j//9
    by=['parent','date','group9']
    p=p[p.groupby(by)['observed'].transform('size')>=2].copy()
    p[cols]-=p.groupby(by)[cols].transform('mean')
    for key in METHODS:
        p[key]=(p[key]-p.observed)**2
    micro=p.groupby(by)[list(METHODS)].mean().reset_index()
    out=[]
    for name,f in micro.groupby('parent'):
        m=f.groupby('date')[list(METHODS)].mean().mean()
        for key in METHODS:
            out.append(dict(parent=name,method=key,days=f.date.nunique(),groups=f.group9.nunique(),
                   group_days=len(f),rmse=np.sqrt(m[key]),skill=1-m[key]/m.coarse))
    u=pd.DataFrame(out)
    assert len(u)>0
    u.to_csv(OUT/'within_9km.csv',index=False,float_format='%.9g')
    print(u.pivot(index='parent',columns='method',values='skill').round(5).to_string())


if __name__=='__main__':
    inspect(Path(sys.argv[1]))
