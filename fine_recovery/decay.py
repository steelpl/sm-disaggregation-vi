"""Select precipitation memory in other regions and past years. No station labels."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.signal import lfilter
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
sys.path.insert(0,str(HERE.parent/'spatial_transfer'))
from models import (data, coordinates, centered, REGIONS, SITES, DATES, fit, rain_features)

TAUS=(1,2,4,8,16)
HORIZON=30
FOLDS=[('NA',2022)]+[(r,2023) for r in REGIONS]


def storage(p,tau):
    """Finite 30 day exponentially decayed index, inclusive of the input row."""
    decay=np.exp(-1./tau)
    a=lfilter([1.],[1.,-decay],np.asarray(p,dtype=float),axis=0)
    a[HORIZON:]=a[HORIZON:]-decay**HORIZON*a[:-HORIZON]
    assert a.min()>-1.e-7
    return np.log1p(a.clip(min=0))


def donors(table,reg):
    xyz=coordinates(table)
    held=table.region.values==reg
    dist=cKDTree(xyz[held]).query(xyz)[0]
    km=2*6371*np.arcsin(np.minimum(1,dist/2))
    bg=np.arange(len(table))>=len(SITES)
    keep=bg & ~held & (km>=500)
    w=np.zeros(len(table))
    for r in REGIONS:
        if r!=reg:
            ii=keep & (table.region.values==r)
            assert ii.any()
            w[ii]=1/ii.sum()
    assert not (keep & held).any() and not keep[:len(SITES)].any()
    return w/w.sum(),km[keep].min()


def calibrate(base):
    # One moment per donor, equal weight by donor region as in the previous experiment.
    d=data(base.parent/'spatial_transfer')
    d['sm'][:,DATES.year>=2023]=np.nan
    d['sm'][:len(SITES)]=np.nan
    n=len(d['table'])
    dates=DATES[(DATES.year<2023)]
    N=len(dates)
    channels=(*TAUS,'lags')
    m=np.zeros((n,len(channels),4,4,4))
    for i in range(len(SITES),n):
        y=centered(d['sm'][i,:N])
        use=d['valid'][i,:N].copy()
        use[:HORIZON]=False
        p=d['rain'][i,:N-1].astype(float)
        contrasts=[np.vstack([np.zeros((1,9)),centered(storage(p,tau))])[:,:,None] for tau in TAUS]
        contrasts.append(rain_features(p))
        a=use&(dates.year==2020)
        b=use&(dates.year==2021)
        assert a.sum()>=30 and b.sum()>=60
        for j,x in enumerate(contrasts):
            z=np.concatenate([y[:,:,None],x],axis=2)
            mean=z[a].mean(0)
            for k,sel in enumerate((a,b,a|b,use)):
                v=z[sel]-(mean if k<2 else z[sel].mean(0))
                v=v.reshape(-1,z.shape[2])
                m[i,j,k,:v.shape[1],:v.shape[1]]=v.T@v/len(v)
    rows=[]
    for reg,year in FOLDS:
        w,km=donors(d['table'],reg)
        gram=np.tensordot(w,m,axes=1)
        fold=[]
        for j,key in enumerate(channels):
            tr,ev=gram[j,:2]
            refit=gram[j,2 if year==2022 else 3]
            def coef(a):
                return fit(a[1:,1:],a[1:,0])
            beta=coef(tr)
            err=np.r_[1,-beta]
            row=dict(holdout=reg,donor_blocks=(w>0).sum(),nearest_km=km,
                     last_refit_year=year-1,candidate=str(key),beta_2020=beta[0],
                     skill_2021=1-err@ev@err/ev[0,0],coefficient=coef(refit)[0],selected=False)
            if key=='lags':
                for k,lag in enumerate(('p1','p23','p47')):
                    row['lag_'+lag]=coef(refit)[k]
                row['beta_2020']=row['coefficient']=np.nan
            fold.append(row)
        # Select only among predeclared decay candidates. Lags are an external control.
        chosen=max(fold[:-1],key=lambda r:r['skill_2021'])
        chosen['selected']=True
        assert chosen['coefficient']>0
        rows.extend(fold)
        print(reg,'best decay',chosen,'lag control',fold[-1]['skill_2021'],flush=True)
    pd.DataFrame(rows).to_csv(OUT/'decay_selection.csv',index=False,float_format='%.12g')


def chosen(reg,year):
    df=pd.read_csv(OUT/'decay_selection.csv',keep_default_na=False)
    rows=df[(df.holdout==reg)&(df.last_refit_year==year-1)&df.selected]
    assert len(rows)==1
    return int(rows.iloc[0].candidate),float(rows.iloc[0].coefficient)


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    calibrate(Path(sys.argv[1]))
