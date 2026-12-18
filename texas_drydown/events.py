"""Paired storm windows and constrained exponential drydowns, Texas."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from rain import RC, DATES, OUT

PRED = ['sand','clay','bdod','elevation','relief','ndvi0','ndvi','age','rain','prior']
SCALES = ['primary','early_cutoff','delayed','fixed4','hist_floor','daily','warm','strict','uniform']
NAN = np.nan


def fit(values, t=None, floor=0.):
    """The first value is fixed. Profile out the lower asymptote for each k."""
    v = np.asarray(values,float)
    if t is None:
        t = np.arange(len(v),dtype=float)
    ok = np.isfinite(v)
    u = np.asarray(t)[ok]
    y = v[ok]
    if not ok[0] or len(y)<5 or np.ptp(y)<1.e-6 or y[-1]>=y[0]:
        return (NAN,)*4
    lo,hi = min(float(floor),float(min(y))),float(min(y))
    def loss(k,details=False):
        b = -np.expm1(-k*u)
        f = np.clip(y[0]+b@(y-y[0])/(b@b),lo,hi)
        sse = np.sum((y-y[0]-(f-y[0])*b)**2)
        return (sse,f) if details else sse
    opt = minimize_scalar(loss,method='bounded',bounds=(.0001,4.),options={'xatol':1.e-7})
    assert opt.success
    k = float(opt.x)
    sse,f = loss(k,True)
    r2 = 1-sse/np.sum((y-y.mean())**2)
    return k,f,r2,float(abs(f-lo)<1.e-6 or abs(f-hi)<1.e-6)


def passed(x,limit=.70):
    return (1/90<x[0]<3.999) and (x[2]>limit)


def read(base,early=False):
    a = dict(np.load(base/'series_private.npz'))
    if early:
        f = np.load(base.parent/'fine_recovery'/'mrms.npz')
        t = pd.to_datetime(f['end'].astype(str),format='%Y%m%d').get_indexer(DATES)
        assert (t>=0).all()
        rain = f['rain'][t]
    else:
        f = np.load(base/'mrms11.npz')
        np.testing.assert_array_equal(a['stamp'],f['date'])
        rain = f['rain']
    np.testing.assert_array_equal(a['stamp'],DATES.strftime('%Y%m%d').astype(int))
    return a,rain.reshape(len(DATES),-1).astype(float)


def windows(rain,delay=0,cap=7):
    """Anchor selection and duration depend on rain only. Never bridge gaps."""
    x = rain.mean(1)
    for i in np.flatnonzero(x>5):
        start = i+delay
        j = i+1
        while j<len(x) and j<=start+cap and DATES[j].year==DATES[i].year and x[j]<=2:
            j+=1
        if j-1-start>=4:
            yield int(i),int(start),int(j-1)


def event_rows(a,rain,delay=0,cap=7,history=False):
    rows=[]
    for idx,t,end in windows(rain,delay,cap):
        span=end-t
        for s,pix in enumerate(a['pixel']):
            r=rain[idx:end+1,pix]
            if not (r[0]>5 and np.max(r[1:])<=2):
                continue
            v=a['v3'][8*t:8*end+1,s]
            assert len(v)==8*span+1
            if not np.isfinite(v[:33:8]).all():
                continue
            coverage=np.isfinite(v).mean()
            minval=a['floor'][s] if history else 0.
            if coverage>=.8 and np.isfinite(v[-1]):
                h=fit(v,np.arange(len(v))/8.,minval)
            else:
                h=(NAN,)*4
            d=fit(v[::8],floor=minval) if np.isfinite(v[::8]).all() else (NAN,)*4
            prior=np.log1p(np.sum(rain[max(0,idx-7):idx,pix]))
            row=dict(event=idx,year=DATES[idx].year,month=DATES[idx].month,span=span,
                sid=s,pixel=pix,tile=a['tile'][s],theta0=v[0],loss4=v[0]-v[32],
                rain=np.log1p(r[0]),prior=prior,ndvi=a['ndvi'][idx,s],age=a['age'][idx,s],
                coverage=coverage,k_fit=h[0],floor=h[1],r2=h[2],boundary=h[3],
                k=h[0] if passed(h) else NAN,k_day=d[0] if passed(d) else NAN,
                **{k:a[k][s] for k in PRED[:6]})
            rows.append(row)
    return pd.DataFrame(rows)


def make(base):
    a,rain=read(base)
    _,early=read(base,True)
    print('Missing rain days',DATES[~np.isfinite(rain).all(1)])
    tables=[]
    for label,x,params in [('primary',rain,{}),('early_cutoff',early,{}),('delayed',rain,dict(delay=1)),
                           ('fixed4',rain,dict(cap=4)),('hist_floor',rain,dict(history=True))]:
        g=event_rows(a,x,**params)
        assert np.isfinite(g[PRED].values).all()
        assert not g.duplicated(['sid','event']).any()
        print(label,len(g),g.k.count(),g.k_day.count(),flush=True)
        tables.append(g.assign(case=label))
        if label=='primary':
            print(g.groupby('event').agg(year=('year','first'),span=('span','first'),n=('sid','size'),
               pix=('pixel','nunique'),fits=('k','count'),daily=('k_day','count')).to_string())
            keep=g.rain.groupby(g.event).transform(lambda z:z.std()<=.35)
            for key,z in [('daily',g.assign(k=g.k_day)),('warm',g[g.month.between(3,10)]),
                          ('strict',g.assign(k=g.k.where(g.r2>.85))),('uniform',g[keep])]:
                tables.append(z.assign(case=key))
    all_data=pd.concat(tables,ignore_index=True)
    all_data['logk']=np.log(all_data.k)
    all_data.to_csv(base/'events_private.csv.gz',index=False)
    print('Completed',len(all_data),'rows across all variants')


if __name__=='__main__':
    make(Path(sys.argv[1]))
