"""HLS 30 m centres to 1 km support and 36 km means, split at year boundaries."""
from concurrent.futures import ThreadPoolExecutor
import csv
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from sites import NEW, OLD, OUT
from vegetation import layout, sample
from inputs import N


def locate(base,row,band):
    return base/'optical'/'hls'/row[band].split('/')[-1]


def interpolate(idx, x, days):
    # Select stable pixel support from the first year only. Acquisition times
    # before a new year never depend on images acquired later than that year.
    assert np.all(np.diff(idx)>0) and idx[0]>=0
    d = np.full((len(days),x.shape[1]), np.nan, 'f4')
    n = np.zeros((len(days.year.unique()),x.shape[1]),'i2')
    for k,year in enumerate(days.year.unique()):
        mask = days.year==year
        when = np.where(mask)[0]
        valid = np.isfinite(x) & (idx[:,None]<=when[-1])
        n[k] = (valid & (idx[:,None]>=when[0])).sum(0)
        for j in np.where(n[0]>=4)[0]:
            ok = valid[:,j]
            d[when,j] = np.interp(when,idx[ok],x[ok,j])
    return d,n


def summarize(base, name, days, field, counts):
    land = counts[0]>=4
    assert np.isfinite(field[:,land]).all()
    assert np.isnan(field[:,~land]).all()
    series = np.empty((len(days),9))
    rows = []
    for p,(i,j) in enumerate(np.ndindex(3,3)):
        a,b = slice(i*N,(i+1)*N),slice(j*N,(j+1)*N)
        mask = land[a,b]
        assert mask.mean()>.70,(name,i,j,mask.mean())
        series[:,p] = field[:,a,b][:,mask].mean(1,dtype=float)
        for k,yr in enumerate(days.year.unique()):
            obs = counts[k,a,b][mask]
            rows.append(dict(site=name, year=yr, child=p+1,
                    valid_fraction=mask.mean(), median_count=np.median(obs), none=(obs==0).sum()))
    assert (series>0).all() and (series<=1).all()
    pd.DataFrame(rows).to_csv(base/'optical'/(name+'_support.csv'),index=False)
    np.savez_compressed(base/'optical'/(name+'.npz'), ndvi=series,ymd=days.strftime('%Y%m%d').astype(int).values)
    print(name,'complete. Minimum support',min(r['valid_fraction'] for r in rows),flush=True)


def build(base,name):
    site = 'SA' if name=='SA21' else name
    start, end = (2021,2021) if name=='SA21' else (2023,2024)
    days = pd.date_range(f'{start}-01-01',f'{end}-12-31')
    with (base/'optical'/(name+'.csv')).open() as f:
        records = list(csv.DictReader(f))
    D = 3*N
    field = np.full((len(days),D,D),np.nan,'f4')
    counts = np.zeros((end-start+1,D,D),'i2')
    for tile, own, route in layout(base,name,records,cells={name:NEW[site][:2]},
                                  tile_lists={name:NEW[site][3]},resolve=locate):
        print('aggregate',name,tile,own.sum(),flush=True)
        selected = sorted((r for r in records if r['tile']==tile),key=lambda r:r['date'])
        with ThreadPoolExecutor(4) as pool:
            samples = np.stack(list(pool.map(lambda r:sample(base,r,route,resolve=locate),selected)))
        idx = days.get_indexer(pd.to_datetime([r['date'] for r in selected]))
        field[:,own],counts[:,own] = interpolate(idx,samples,days)
    summarize(base,name,days,field,counts)


def donors(base,name):
    # Recover actual 2022 acquisitions only, so no 2023 image contributes to training.
    days = pd.date_range('2022-01-01','2022-12-31')
    with np.load(base.parent/'pilot_108to36'/name/'hls_1km.npz') as h:
        x = h['vi'][:365].reshape(365,-1)
        age = h['age'][:365].reshape(365,-1)
        vals = np.where(age==0,x,np.nan)
    field,n = interpolate(np.arange(365),vals,days)
    summarize(base,name,days,field.reshape(365,108,108),n.reshape(1,108,108))


def process(base,wait):
    root = base/'optical'
    for b in OLD:
        if not (root/(b+'.npz')).exists():
            donors(base,b)
    todo = [b for b in [*NEW,'SA21'] if not (root/(b+'.npz')).exists()]
    start = time.monotonic()
    while todo:
        ready = next((s for s in todo if (root/(s+'.ready')).exists()),None)
        if not ready:
            if not wait or time.monotonic()-start>2700:
                raise FileNotFoundError(str(todo))
            time.sleep(8)
            continue
        build(base,ready)
        todo.remove(ready)
    pd.concat([pd.read_csv(root/(k+'_support.csv')) for k in [*OLD,*NEW,'SA21']]).to_csv(
        OUT/'optical_support.csv',index=False,float_format='%.6g')
    print('ALL OPTICAL READY',flush=True)


if __name__=='__main__':
    process(Path(sys.argv[1]),'--wait' in sys.argv)
