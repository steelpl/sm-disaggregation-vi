"""Build a private analysis cache from TxSON and the existing pilot inputs."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from rain import DATES, RC, OUT


def build(base,ismn):
    pil=base.parent/'pilot_1km'/'TxSON'/RC
    arc=base.parent/'fine_recovery'
    coarse=loadmat(pil/'coarse.mat',simplify_cells=True)
    ix=pd.to_datetime(coarse['ymd'].astype(str),format='%Y%m%d').get_indexer(DATES)
    assert (ix>=0).all() and np.isin(coarse['flag'][ix],[1,2]).all()
    flag=coarse['flag'][ix]
    sec=coarse['seconds'][ix]
    assert np.isin(sec,[43200,48600]).all()
    vi=loadmat(pil/'vi.mat',simplify_cells=True)
    np.testing.assert_array_equal(vi['dates'],coarse['ymd'])
    land=np.load(arc/(RC+'_land.npz'))
    inv=pd.read_csv(pil.parent/'inventory_private.csv')
    assert (inv.row==101).all() and (inv.col==218).all() and inv.station.is_unique
    inv=inv.sort_values('station').reset_index(drop=True)
    files={f.name:f for f in (ismn/'TxSON').glob('*/*_sm_*_0.050000_*.stm')}
    assert all(f in files for f in inv.file)
    origin=pd.Timestamp('2020-01-01')
    times=pd.date_range(origin, DATES[-1]+pd.Timedelta(hours=23),freq='h')
    hourly=np.full((len(times),len(inv)),np.nan)
    for idx,site in enumerate(inv.itertuples()):
        f=files[site.file]
        a=pd.read_csv(f,sep=r'\s+',header=None,usecols=[0,1,6,10,11,12,13],dtype={6:str})
        assert (a[6]==str(site.station)).all() and (a[10]==.05).all() and (a[11]==.05).all()
        a=a[(a[13]=='G')&a[12].between(0,1)]
        ts=pd.to_datetime(a[0]+' '+a[1],format='%Y/%m/%d %H:%M')
        assert ts.is_unique
        h=times.get_indexer(ts)
        hourly[h[h>=0],idx]=a[12].values[h>=0]
    x=hourly.reshape(-1,24,len(inv))
    z=x[-len(DATES):]
    daily=np.where((sec==43200)[:,None],z[:,12],(z[:,13]+z[:,14])/2)
    prev=pd.read_csv(pil/'ismn_private.csv',parse_dates=['date'])
    test=pd.DataFrame(daily,index=DATES,columns=inv.station).loc['2022':]
    assert test.notna().sum().sum()==len(prev)==9599
    np.testing.assert_allclose(test.values[test.index.get_indexer(prev.date),test.columns.get_indexer(prev.station)],
                               prev.observed.values,atol=1.e-10)
    i,j=inv.i.to_numpy(int),inv.j.to_numpy(int)
    assert (i>=0).all() and (i<36).all() and (j>=0).all() and (j<36).all()
    days=times.get_indexer(DATES+pd.Timedelta(hours=12))
    raw=vi['sampled'][i,j,:].T.astype(float)
    date_obs=vi['acq'].astype(int)-1
    # Mean of all valid 2020 scenes. Previous full year only, no event outcomes.
    ndvi0=np.nanmean(raw[date_obs<ix[0]],axis=0)
    greenness=np.full_like(daily,np.nan)
    age=greenness.copy()
    for u,dt in enumerate(ix):
        for site in range(len(inv)):
            use=np.flatnonzero((date_obs<dt)&np.isfinite(raw[:,site]))
            if len(use):
                last=use[np.argmax(date_obs[use])]
                greenness[u,site]=raw[last,site]
                age[u,site]=dt-date_obs[last]
    static={k:land[k][i,j] for k in ('clay','sand','bdod','elevation','relief')}
    # Use a pre-2021 lower limit only, with zero as the no-history fallback.
    history=x[:366,12]
    floor=np.array([np.nanmin(y) if np.isfinite(y).sum()>=60 else 0 for y in history.T])
    typical=np.array([np.nanmedian(y) if np.isfinite(y).sum()>=180 else np.nan for y in history.T])
    print('archive',len(inv),len(np.unique(i*36+j)),np.isfinite(daily).sum(),flush=True)
    for yr in (2021,2022):
        take=DATES.year==yr
        print(yr,np.isfinite(daily[take]).any(0).sum(),np.isfinite(daily[take]).sum(),
              np.bincount(flag[take]),np.nanpercentile(age[take],[50,95,100]))
    print('NDVI 2020 missing',np.isnan(ndvi0).sum(),'hours in 2020 by station',
          np.isfinite(history).sum(0).min(),'2020 medians',np.isfinite(typical).sum())
    np.savez_compressed(base/'series_private.npz',stamp=DATES.strftime('%Y%m%d').astype(int).values,
         y=daily,v3=hourly[days[0]::3],site=inv.station.to_numpy(str),pixel=i*36+j,tile=(i//9)*4+j//9,
         ndvi=greenness,age=age,ndvi0=ndvi0,floor=floor,typical=typical,
         sm=coarse['sm'][ix],flag=flag,sec=sec,**static)


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    build(Path(sys.argv[1]),Path(sys.argv[2]))
