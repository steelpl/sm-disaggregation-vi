"""Independent comparison of uncorrected rain pulses and archived daily trajectories."""
from pathlib import Path
from itertools import combinations
import sys
import numpy as np
import pandas as pd
from annual import ID,annual,samples
from six_hour import save
from statistics_ed import compare,draws,limits

PAIRS = [('m2_1','m1_1'),('m2_9','m1_9'),('m2_1','m2_9')]
REGION = ['cell','year','tile','start','end']


def pulse(data):
    v = data.copy()
    for k,name in [(1,'P'),(9,'P9')]:
        v[f'm1_{k}'] = v[name]/v.Z0
        v[f'm2_{k}'] = v[name]/v.Z2
    return v


def periods(df):
    yield 'all',df
    yield '2021_22',df[df.year<2023]
    yield '2023_24',df[df.year>=2023]


def point_tests(v,kind,obs,methods):
    # Equal events within station-year, then years, stations and parents.
    for period,g in periods(v.dropna(subset=[obs])):
        if g.empty:
            continue
        methods_list = sorted(set(a for pair in methods for a in pair))
        errors = g[methods_list].sub(g[obs],axis=0)
        assert np.isfinite(errors).all().all()
        loss = errors.pow(2).groupby([g[k] for k in ID+['year']]).mean()
        loss = loss.groupby(level=[0,1]).mean().reset_index()
        for m,r in methods:
            yield dict(test=kind,period=period,events=len(g),stations=len(loss),**compare(loss,m,r))


def points(v):
    u = v[v.core].copy()
    scores = []
    for name,(x,_) in samples(v).items():
        if name in ['two','four','positive','rise005']:
            continue
        scores.extend(point_tests(x,name,'lag' if name=='lag3' else 'delta',PAIRS))
    scores.extend(point_tests(u[u.original],'original','delta',PAIRS))
    # Use historical responses only when they precede the evaluated year.
    history = annual(u)[ID+['year','q']].rename(columns={'q':'prior'})
    history.year += 1
    g = u.merge(history,on=ID+['year'],validate='many_to_one')
    g['previous'] = g.P*g.prior
    scores.extend(point_tests(g,'history','delta',[('previous','m1_1'),('previous','m2_1'),PAIRS[0]]))
    # These include the original loss curve, clipping and the daily parent constraint.
    full = u.dropna(subset=['native']).drop_duplicates(ID+['first','last'])
    scores.extend(point_tests(full,'daily','native',[('z1','m1'),('z9','m9'),('z1','z9')]))
    save('prediction',scores)


def spatial(v,base):
    groups = REGION+['pixel']
    methods = ['m1_1','m2_1','m1_9','m2_9']
    cols = ['delta','q','Z2','P']+methods
    a = v.groupby(groups,as_index=False)[cols].mean()
    a = a[a.groupby(REGION).pixel.transform('size')>=2].copy()
    err = a[methods].sub(a.delta,axis=0)
    err['uniform'] = -a.delta
    local = err.groupby([a[k] for k in REGION]).var(ddof=0).reset_index()
    np.testing.assert_allclose(local.uniform,local.m1_9,rtol=0,atol=1.e-12)
    records = []
    for label,x in periods(local):
        if not len(x):
            continue
        for m,r in PAIRS+[('m2_1','uniform'),('m1_1','m1_9')]:
            records.append(dict(period=label,tile_events=len(x),**compare(x,m,r)))
    save('spatial',records)
    local.to_csv(base/'spatial_private.csv',index=False)
    # Check whether a shallower M2 response depth identifies the larger rise.
    rows = []
    for keys,g in a.groupby(REGION):
        for i,j in combinations(g.itertuples(),2):
            rows.append(dict(cell=i.cell,year=i.year,tile=i.tile,start=i.start,
                             similar=max(i.P,j.P)/min(i.P,j.P)<=1.2,
                             q=i.q-j.q,rise=i.delta-j.delta,
                             expected=1/i.Z2-1/j.Z2))
    p = pd.DataFrame(rows)
    tests = []
    for name,t in [('gain',p),('similar_rain',p[p.similar])]:
        measure = 'q' if name=='gain' else 'rise'
        for label,g in periods(t):
            ok = (g.expected.abs()>1.e-12)&(g[measure].abs()>1.e-12)
            k = g[ok].copy()
            if k.empty:
                continue
            k['agreement'] = (k.expected*k[measure]>0).astype(float)
            by = k.groupby(['cell','tile','start']).agreement.mean().groupby(level=0).mean()
            w = draws(len(by))
            v = (w@by.to_numpy())/len(by)
            lo,hi = limits(v,len(by))
            tests.append(dict(test=name,period=label,parents=len(by),eligible=len(g),
                              ties=len(g)-len(k),pairs=len(k),correct=int(k.agreement.sum()),
                              agreement=v[0],lo=lo,hi=hi))
    save('order',tests)


def daily_spatial(v):
    """Repeat the spatial contrast with the archived, constrained daily WBM."""
    dates = ['cell','year','tile','first','last']
    methods = ['m1','z1','m9','z9']
    d = v.dropna(subset=['native']).copy()
    assert not d.duplicated(dates+['station']).any()
    g = d.groupby(dates+['pixel'],as_index=False)[methods+['native']].mean()
    g = g[g.groupby(dates).pixel.transform('size')>=2]
    err = g[methods].sub(g.native,axis=0)
    assert np.isfinite(err).all().all()
    err['uniform'] = -g.native
    local = err.groupby([g[k] for k in dates]).var(ddof=0).reset_index()
    np.testing.assert_allclose(local.m9,local.uniform,rtol=0,atol=1.e-10)
    records = []
    for label,x in periods(local):
        if x.empty:
            continue
        for m,r in [('z1','m1'),('z9','m9'),('z1','z9'),('z1','uniform'),('m1','m9')]:
            records.append(dict(period=label,tile_events=len(x),**compare(x,m,r)))
    save('daily_spatial',records)


if __name__=='__main__':
    base = Path(sys.argv[1])
    raw = pulse(pd.read_csv(base/'events_private.csv.gz'))
    points(raw[raw['mode']=='pixel'])
    spatial(raw[(raw['mode']=='tile')&raw.core],base)
    daily_spatial(raw[(raw['mode']=='tile')&raw.core])
    print('Compared common events and archived WBM trajectories')
