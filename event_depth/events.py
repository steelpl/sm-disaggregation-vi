"""Select storms independently of response, then match high-frequency ISMN endpoints."""
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from six_hour import TIMES, YEARS, save
from hourly import HOURS
from archive import DATES

PROPS = ['clay','sand','bdod','retention','deficit','gain','Z2']


def storms(p,ends):
    # i to j inclusive refers to six-hour bins, not to observations.
    wet = np.flatnonzero(p>=.5)
    if not len(wet):
        return
    for seq in np.split(wet,np.where(np.diff(wet)>4)[0]+1):
        i,j = int(seq[0]),int(seq[-1])
        if i<4 or j+4>=len(p) or j-i>=8:
            continue
        a,d = ends[i]-pd.Timedelta(hours=6),ends[j]
        if a.month<6 or d.month>9:
            continue
        before,after = p[i-4:i].sum(),p[j+1:j+5].sum()
        total = p[i:j+1].sum()
        if before<=1 and after<=1 and 3<=total<=50:
            yield i,j


def endpoints(x,a,d):
    vals = x[:,a:d+1]
    ok = np.isfinite(vals[:,[0,-1]]).all(1)&(np.isfinite(vals).mean(1)>=.75)
    if ok.any():
        return vals[ok,0].mean(),vals[ok,-1].mean()
    return np.nan,np.nan


def parent(b,c,meta):
    old = b.parent/'m2_transfer'
    with np.load(b/f'hours_{c}_private.npz') as f:
        h = f['x']
        np.testing.assert_array_equal(f['sensor'],meta.index)
    with np.load(b/f'soil_{c}_private.npz') as f:
        soil = dict(f)
    with np.load(old/f'obs_{c}_private.npz') as f:
        y,names,stamps = f['y'],list(f['station']),f['date']
        np.testing.assert_array_equal(stamps,DATES.strftime('%Y%m%d').astype(int))
    with np.load(old/f'states_{c}_private.npz') as f:
        sim = {k:f[k] for k in ['m1','m9','z1','z9','keep']}
    with np.load(old/f'rain_{c}_private.npz') as f:
        totals = f['rain'].astype(float)
    net = meta.network.iloc[0]
    z0 = float(soil['Z0'])
    px = meta.pixel.unique()
    hrs = meta.reset_index(drop=True)
    locations = {}
    for site,g in hrs.groupby('station'):
        loc = int(g.pixel.iloc[0])
        locations.setdefault(loc,[]).append((names.index(site),h[g.index]))
    records,counts,checks = [],[],[]
    for year,ends in TIMES.items():
        with np.load(b/f'rain_{c}_{year}_private.npz') as f:
            r = f['rain'].astype(float).reshape(len(ends),1296)
            periods = f['periods']
        tile = r.reshape(-1,4,9,4,9).mean((2,4)).reshape(-1,16)
        idx = np.where((ends.hour==11)&(ends.month>=6)&(ends.month<=9))[0]
        partial = r[idx]+r[idx-1]+r[idx-2]+r[idx-3]
        daily = totals[DATES.get_indexer(ends[idx].normalize())]
        delta = abs(partial-daily)
        checks.append(dict(cell=c,year=year,missing=int(np.isnan(delta).sum()),
                           max_abs_mm=np.nanmax(delta),mae_mm=np.nanmean(delta),
                           above_1mm=int((delta>1).sum()),compared=np.isfinite(delta).sum()))
        for p in px:
            t = int(p//324*4+p%36//9)
            for mode,rain in [('pixel',r[:,p]),('tile',tile[:,t])]:
                if mode=='tile' and meta[meta.tile==t].pixel.nunique()<2:
                    continue
                for i,j in storms(rain,ends):
                    a = ends[i]-pd.Timedelta(hours=6)
                    d = ends[j]
                    ia,ib = HOURS.get_indexer([a,d])
                    n = (j-i+1)*6
                    assert ia>=0 and ib-ia==n
                    local = r[i:j+1,p].sum()
                    area = tile[i:j+1,t].sum()
                    if not (3<=local<=50 and r[i-4:i,p].sum()<=1 and r[j+1:j+5,p].sum()<=1):
                        continue
                    core = n<=24 and 5<=local<=30 and (mode=='pixel' or 5<=area<=30)
                    # Rain clock for archived states. The morning measurements
                    # are at the original SMAP times, a few hours after 11 UTC.
                    ua = (a-pd.Timedelta(hours=11)).floor('D')
                    ub = (d-pd.Timedelta(hours=11)).ceil('D')
                    first,last = DATES.get_indexer([ua,ub])
                    avail = first>=0 and last>first and sim['keep'][first:last+1].all()
                    extra = totals[first+1:last+1,p].sum()-local if avail else np.nan
                    valid = avail and abs(extra)<=1
                    for site,x in locations[p]:
                        v,w = endpoints(x,ia,ib)
                        if mode=='pixel' and core:
                            counts.append((year,site,np.isfinite(v)))
                        if not np.isfinite(v):
                            continue
                        lag0,lag1 = endpoints(x,ia,ib+3)
                        inc = w-v
                        row = dict(network=net,cell=c,year=year,station=site,pixel=int(p),tile=t,
                                   start=a,end=d,mode=mode,core=core,duration=n,P=local,P9=area,
                                   original=bool((periods[i-4:j+5]==1).all()),
                                   initial=v,final=w,delta=inc,q=inc/local,lag=lag1-lag0,
                                   z_app=local/inc if inc>0 else np.nan,Z0=z0,
                                   phi=float(soil['phi']),complete=bool(soil['complete']),
                                   **{k:soil[k][p] for k in PROPS})
                        if core and valid:
                            row.update(first=first,last=last,extra_mm=extra,
                                       native=y[last,site]-y[first,site])
                            for key in ['m1','z1','m9','z9']:
                                row[key] = sim[key][last,p]-sim[key][first,p]
                        records.append(row)
    return records,counts,checks


def main(b):
    meta = pd.read_csv(b.parent/'m2_transfer'/'inventory_private.csv',dtype={'station':str})
    rows,checks,screen = [],[],[]
    jobs = [(b,c,g) for c,g in meta.groupby('cell')]
    with ProcessPoolExecutor(5) as pool:
        futures = [(c,g,pool.submit(parent,b,c,g)) for folder,c,g in jobs]
    for c,g,job in futures:
        records,counts,rain = job.result()
        checks.extend(rain)
        rows.extend(records)
        for y in YEARS:
            chosen = [(s,v) for yr,s,v in counts if yr==y]
            screen.append(dict(cell=c,network=g.network.iloc[0],year=y,
                               opportunities=len(chosen),matched=sum(v for s,v in chosen),
                               stations=len({s for s,v in chosen if v})))
        print(c,len(records),flush=True)
    data = pd.DataFrame(rows)
    selected = data[(data['mode']=='pixel')&data.core]
    assert len(selected)==sum(z['matched'] for z in screen)
    assert not data.duplicated(['mode','cell','station','start']).any()
    for _,x in data.groupby(['cell','station','mode']):
        h = x.sort_values('start')
        assert ((h.start-h.end.shift()).dropna()>=pd.Timedelta('24h')).all()
    data.to_csv(b/'events_private.csv.gz',index=False)
    save('daily_check',checks)
    save('screen',screen)
    print(len(selected),'valid station events and',selected.cell.nunique(),'parents')


if __name__=='__main__':
    main(Path(sys.argv[1]))
