"""Build strictly lagged HLS features, daily WBM and PGMN parent inputs."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat

OUT=Path(__file__).resolve().parent/'results'
SITES={'Texas':('TxSON','r101c218',2021,20221107),
       'Spain_N':('REMEDHUS','r069c468',2024,20241231),
       'Spain_S':('REMEDHUS','r070c468',2024,20241231)}
TILES=(np.arange(1296)//36//9)*4+(np.arange(1296)%36)//9


def folder(base,site):
    net,rc,_,_=SITES[site]
    return base.parent/'pilot_1km'/net/rc


def features(v,days,half=30.):
    # Collapse multiple scenes on one date to one clear daily value per pixel.
    obs=v['sampled'].astype(float).reshape(1296,-1).T
    acq=v['dates'][v['acq'].astype(int)-1]
    df=pd.DataFrame(obs,index=acq).groupby(level=0).mean()
    df.index=pd.to_datetime(df.index.astype(str))
    hist=df[df.index.year==days[0].year-1]
    prior=hist.mean().to_numpy(copy=True)
    prior[~np.isfinite(prior)]=np.nanmean(prior)
    dates=(df.index-days[0]).days.values
    t=(days-days[0]).days.values
    lag=t[:,None]-dates
    wt=np.where(lag>0,np.exp2(-lag/half),0.)
    valid=np.isfinite(df.values)
    denom=wt@valid.astype(float)
    smooth=np.divide(wt@np.nan_to_num(df.values),denom,
                     out=np.broadcast_to(prior,denom.shape).copy(),where=denom>0)
    last=df.ffill().reindex(days-pd.Timedelta(days=1),method='ffill').values
    last=np.where(np.isfinite(last),last,prior)
    x=np.stack([np.broadcast_to(prior,last.shape),smooth-prior,last-smooth],axis=-1)
    x-=x.mean(axis=1,keepdims=True)
    return x/.10,int((denom==0).sum())


def inputs(base,site):
    net,rc,start,end=SITES[site]
    p=folder(base,site)
    c=loadmat(p/'coarse.mat',simplify_cells=True)
    vi=loadmat(p/'vi.mat',simplify_cells=True)
    np.testing.assert_array_equal(vi['dates'],c['ymd'])
    days=pd.date_range(str(start)+'-01-01',str(end))
    code=days.strftime('%Y%m%d').astype(int).values
    sel=pd.Index(c['ymd']).get_indexer(code)
    assert sel.min()>=0 and np.isin(c['flag'][sel],[1,2]).all()
    m=c['sm'][sel].astype(float)
    phase=int((c['seconds'][sel]>=43200).mean()>.5)
    assert (c['seconds'][sel]>=43200).all() if phase else (c['seconds'][sel]<43200).all()
    r=base.parent/'brf36'
    w=np.load(r/'physics_private.npz')
    g=np.load(r/'sm_private.npz')
    j=np.flatnonzero(g['cells']==c['row']*1000+c['col']).item()
    np.testing.assert_array_equal(g['cells'],w['cells'])
    a=(days-pd.Timestamp('2020-01-01')).days.values
    np.testing.assert_allclose(g['sm'][a,j],m,rtol=0,atol=1.e-12)
    np.testing.assert_array_equal(g['flag'][a,j],c['flag'][sel])
    water=w['wbm'][a+phase,j].astype(float)
    early=w['wbm'][a,j].astype(float)
    phi=float(c['phi'])
    assert min(water.min(),early.min(),m.min())>0 and m.max()<=phi
    x,fallback=features(vi,days)
    assert np.isfinite(x).all()
    np.testing.assert_allclose(x.mean(1),0,atol=1.e-12)
    print(site,len(days),'WBM phase',phase,'fallback pixel-days',fallback,'porosity',phi)
    np.savez_compressed(base/(site+'_drivers.npz'),x=x,m=m,w=water,early=early,phi=phi,
                        date=code,flag=c['flag'][sel])


def training(base):
    # Only the earlier Texas labels enter the fit. Replicates share one pixel vote.
    with np.load(base.parent/'texas_drydown'/'series_private.npz') as d:
        tr=d['stamp']<20220101
        assert tr.sum()==365
        y=pd.DataFrame(d['y'][tr].T,index=d['pixel']).groupby(level=0).mean().T
        assert np.isfinite(d['y'][tr]).sum()==12539
    keep=y.notna().any(axis=0)
    y=y.loc[:,keep]
    print('Training pixels',len(y.columns),'unique pixel-days',y.notna().sum().sum())
    np.savez_compressed(base/'training_private.npz',pixels=y.columns.to_numpy(int),y=y.values)


if __name__=='__main__':
    base=Path(sys.argv[1])
    base.mkdir(parents=True,exist_ok=True)
    OUT.mkdir(exist_ok=True)
    for site in SITES:inputs(base,site)
    training(base)
