"""Private hourly series. Preserve sensor identity across the storm endpoints."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import os
import pandas as pd
import numpy as np
from six_hour import save

HOURS = pd.date_range('2021-01-01','2024-10-04',freq='h')


def read(path):
    raw = Path(os.environ['ISMN_ROOT'])/path
    a = pd.read_csv(raw,sep=r'\s+',header=None,usecols=[0,1,10,11,12,13],encoding_errors='replace')
    assert a[11].between(.049,.051).all() and (a[10]<=.051).all()
    a = a[a[0].between('2021/01/01','2024/10/03')&(a[13]=='G')]
    t = pd.to_datetime(a[0]+' '+a[1],format='%Y/%m/%d %H:%M')
    assert t.is_unique
    ix = HOURS.get_indexer(t)
    assert (ix>=0).all()
    x = np.full(len(HOURS),np.nan)
    v = pd.to_numeric(a[12],errors='coerce')
    x[ix] = v.where(v.between(0,1))
    return x


def main(b):
    old = b.parent/'m2_transfer'
    meta = pd.read_csv(old/'inventory_private.csv',dtype={'station':str})
    with ThreadPoolExecutor(6) as pool:
        x = np.stack(list(pool.map(read,meta.path)))
    stats = []
    for c,g in meta.groupby('cell'):
        with np.load(old/f'obs_{c}_private.npz') as obs:
            h = obs['sec']/3600
            step = np.arange(len(h))*24
            matched = []
            for station in obs['station']:
                subset = x[g[g.station==station].index]
                z = (subset[:,step+np.floor(h).astype(int)]*(1-h%1)+
                     subset[:,step+np.ceil(h).astype(int)]*(h%1))
                n = np.isfinite(z).sum(0)
                matched.append(np.nansum(z,0)/np.where(n>0,n,np.nan))
            np.testing.assert_allclose(np.stack(matched).T,obs['y'],rtol=0,atol=1.e-12,equal_nan=True)
            np.savez_compressed(b/f'hours_{c}_private.npz',x=x[g.index],sensor=g.index.to_numpy())
            stats.append(dict(network=g.network.iloc[0],cell=c,stations=g.station.nunique(),
                              files=len(g),pixels=g.pixel.nunique(),replayed=np.isfinite(matched).sum()))
    save('stations',stats)
    print('Matched',len(meta),'files and',len(stats),'parents')


if __name__=='__main__':
    main(Path(sys.argv[1]))
