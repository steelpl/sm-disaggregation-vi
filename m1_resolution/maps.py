"""Aggregate complete 1 km M1 state fields first, then sample the resulting maps."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
TEXAS = 101218
SIZES = (1,3,9,36)
STEPS = ((36,9),(9,3),(3,1))
DAYS = pd.date_range('2021-01-01','2024-09-30')


def save(key,rows):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/f'{key}.csv',index=False,float_format='%.12g')


def block(p,k):
    return (p//36//k)*(36//k)+(p%36//k)


def fields(x):
    assert x.ndim==2 and x.shape[1]==1296 and np.isfinite(x).all()
    return {k:x.reshape(-1,36//k,k,36//k,k).mean((2,4)).reshape(len(x),-1) for k in SIZES}


def archive(b,cell,x,dates,mask,goal):
    v = fields(x)
    assert np.array_equal(v[1],x)
    err = max(abs(h.mean(1)[mask]-goal[mask]).max() for h in v.values())
    assert err<1.e-12
    summer = dates.month.isin([6,7,8,9])
    use = summer&dates.year.isin([2022] if cell==TEXAS else [2023,2024])
    assert use.sum()==(122 if cell==TEXAS else 244)
    data = {f'km{k}':np.where(mask[use,None],h[use],np.nan) for k,h in v.items()}
    np.savez_compressed(b/f'maps_{cell}_private.npz',date=dates[use].strftime('%Y%m%d').to_numpy(int),
                        valid=mask[use],**data)
    return v,dict(cell=cell,valid_days=mask[use].sum(),total_days=use.sum(),max_mean_error=err)


def frame(v,w,px,year,kind):
    t,j = np.where(np.isfinite(v))
    z = pd.DataFrame(dict(day=t,station=j,pixel=px[j],observed=v[t,j],year=year,metric=kind))
    for k in SIZES:
        z[f'x{k}'] = w[k][t,j]
    return z


def external(args):
    b,c,network = args
    old = b.parent/'m2_transfer'
    with np.load(old/f'states_{c}_private.npz') as f:
        m1,valid = f['m1'],f['keep']
    with np.load(old/f'obs_{c}_private.npz') as f:
        y,pixel,parent = f['y'],f['pixel'],f['parent']
        np.testing.assert_array_equal(f['date'],DAYS.strftime('%Y%m%d').astype(int))
        np.testing.assert_array_equal(f['tile'],block(pixel,9))
    maps,log = archive(b,c,m1,DAYS,valid,parent)
    y[~valid] = np.nan
    pred = {k:v[:,block(pixel,k)] for k,v in maps.items()}
    records = []
    for yr in (2023,2024):
        def summer(year):
            return np.where((DAYS.year==year)&DAYS.month.isin([6,7,8,9]))[0]
        ix = summer(yr)
        past = summer(yr-1)
        ref = past[valid[past]]
        assert len(ix)==122 and len(ref)
        records.append(frame(y[ix],{k:v[ix] for k,v in pred.items()},pixel,yr,'level'))
        records.append(frame(y[ix]-y[ix-1],{k:v[ix]-v[ix-1] for k,v in pred.items()},pixel,yr,'change'))
        count = np.isfinite(y[ref]).sum(0)
        baseline = parent[ref].mean()+np.nansum(y[ref]-parent[ref,None],axis=0)/np.maximum(count,1)
        baseline[count<60] = np.nan
        anomalies = {k:v[ix]-v[ref].mean(0) for k,v in pred.items()}
        records.append(frame(y[ix]-baseline,anomalies,pixel,yr,'anomaly'))
    df = pd.concat(records,ignore_index=True).assign(cell=c,network=network)
    return df,log


def texas(b):
    old = b.parent/'texas_m1'
    with np.load(old/'fields11_private.npz') as f:
        days = pd.DatetimeIndex(pd.to_datetime(f['date']))
        maps,log = archive(b,TEXAS,f['m1'],days,np.ones(len(days),bool),f['parent'])
    t = pd.read_csv(old/'match_11_level_private.csv.gz',parse_dates=['date'])
    t = t[t.date.between('2022-06-01','2022-09-30')].copy()
    ix = days.get_indexer(t.date)
    assert min(ix)>=0
    z = pd.DataFrame(dict(day=(t.date-pd.Timestamp('2022-06-01')).dt.days,
                          station=pd.factorize(t.station)[0],pixel=t.px,observed=t.observed,
                          year=2022,metric='level',cell=TEXAS,network='TxSON'))
    for k,v in maps.items():
        z[f'x{k}'] = v[ix,block(t.px.to_numpy(),k)]
    np.testing.assert_allclose(t.m1,z.x1,atol=1.e-12,rtol=0)
    return z,log


def main(b):
    b.mkdir(exist_ok=True,parents=True)
    tab = pd.read_csv(b.parent/'m2_transfer'/'inventory_private.csv')
    jobs = [(b,c,g.network.iloc[0]) for c,g in tab.groupby('cell')]
    assert len(jobs)==23 and not tab.cell.eq(TEXAS).any()
    rows,maps = [],[]
    with ThreadPoolExecutor(4) as pool:
        for x,log in pool.map(external,jobs):
            rows.append(x)
            maps.append(log)
            print(log['cell'],log['valid_days'],flush=True)
    x,log = texas(b)
    rows.append(x)
    maps.append(log)
    all_sites = pd.concat(rows,ignore_index=True)
    assert not all_sites.duplicated(['cell','station','year','day','metric']).any()
    assert all_sites.notna().all().all()
    all_sites.to_csv(b/'matched_private.csv.gz',index=False)
    save('coverage',maps)
    print('Maps, targets and matched station series ready',len(all_sites))


if __name__=='__main__':
    main(Path(sys.argv[1]))
