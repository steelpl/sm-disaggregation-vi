"""Rebuild local morning series for the complete set of geometrically eligible parents."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import sys, os
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(1,str(HERE.parent/'independent_recovery'))
from inventory import INVERSE, DX, location
YEARS = np.arange(2015,2026)
SCALES = (1,3,9)
KEY = ['network','cell']


def pixel(p,k):
    return (p//36//k)*(36//k)+(p%36)//k


def calendar(c):
    lon,lat = INVERSE.transform((c%1000-482.5)*DX,(203.5-c//1000)*DX)
    hour = int(np.rint(6-lon/15))
    years = []
    for y in YEARS:
        if lat>=0:
            t = pd.date_range(f'{y}-06-01',f'{y}-09-30')
        else:
            t = pd.date_range(f'{y}-12-01',f'{y+1}-03-31')
            t = t[(t.month!=2)|(t.day!=29)]
        years.append((t+pd.Timedelta(hours=hour)).to_numpy())
    return np.stack(years)


def mean(values,axis=0):
    x = np.asarray(values)
    n = np.isfinite(x).sum(axis)
    return np.nansum(x,axis=axis)/np.where(n>0,n,np.nan)


def inventory(b):
    catalog = pd.read_csv(b.parent/'physical_order'/'catalog_private.csv',dtype={'station':str})
    d = catalog[catalog.bottom.between(.049,.051)&(catalog.top>=0)&(catalog.top<=.051)].copy()
    assert not d.path.duplicated().any()
    assert d.groupby(['network','station'])[['lat','lon']].nunique().max().max()==1
    assert all(location(t.lon,t.lat)==(t.cell,t.pixel,t.tile) for t in d.itertuples())
    d = d.sort_values(['network','cell','pixel','lat','lon','station','path']).reset_index(drop=True)
    d['point'] = d.groupby(['network','lat','lon'],sort=True).ngroup()
    pts = d.drop_duplicates('point')
    pairs = []
    for (net,c),g in pts.groupby(KEY):
        for k in SCALES:
            n = g.groupby(pixel(g.pixel,k)).size()
            for i,j in combinations(n[n>=2].index,2):
                pairs.append(dict(network=net,cell=c,km=k,i=i,j=j,ni=n[i],nj=n[j]))
    g = pd.DataFrame(pairs)
    codes = {c:f'R{i+1:02d}' for i,c in enumerate(sorted(g.cell.unique()))}
    g['site'] = g.cell.map(codes)
    g.to_csv(b/'geometry_private.csv',index=False)
    print('Catalogue files',len(d),'points',d.point.nunique(),'geometric pairs',len(g),flush=True)
    d = d.merge(g[KEY].drop_duplicates(),how='inner',on=KEY,validate='many_to_one')
    d.to_csv(b/'files_private.csv',index=False)
    return d


def read(b,r):
    path = b/'raw'/f'{r.Index:04d}.npz'
    if path.is_file():
        with np.load(path) as f:
            assert str(f['path'])==r.path
            return f['v']
    x = pd.read_csv(Path(os.environ['ISMN_ROOT'])/r.path,sep=r'\s+',header=None,
                    usecols=[0,1,12,13],dtype=str,encoding_errors='replace')
    z = pd.to_numeric(x[12],errors='coerce')
    ok = (x[13]=='G')&z.between(0,1)
    dt = pd.to_datetime(x.loc[ok,0]+' '+x.loc[ok,1],format='%Y/%m/%d %H:%M')
    s = pd.Series(z[ok].to_numpy(float),index=dt).groupby(level=0).mean()
    times = calendar(r.cell)
    v = s.reindex(times.ravel()).to_numpy().reshape(times.shape)
    np.savez_compressed(path,path=r.path,v=v)
    return v


def main(b):
    OUT.mkdir(exist_ok=True)
    (b/'raw').mkdir(parents=True,exist_ok=True)
    (b/'parents').mkdir(exist_ok=True)
    d = inventory(b)
    data = {}
    print('Selected files',len(d),'points',d.point.nunique(),flush=True)
    with ThreadPoolExecutor(7) as pool:
        for i,x in enumerate(pool.map(lambda r:read(b,r),d.itertuples())):
            data[i] = x
            if (i+1)%100==0:
                print(i+1,'of',len(d),flush=True)
    for (net,c),g in d.groupby(KEY):
        pts,px,vals = [],[],[]
        for idx,group in g.groupby('point'):
            st = [mean([data[i] for i in v.index]) for _,v in group.groupby('station')]
            pts.append(idx)
            px.append(group.pixel.iloc[0])
            vals.append(mean(st))
        np.savez_compressed(b/'parents'/f'{net}_{c}.npz',points=pts,px=px,v=vals)
    print('Parents',d.cell.nunique(),'files',len(d),'points',d.point.nunique(),flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
