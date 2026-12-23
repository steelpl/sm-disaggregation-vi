"""Aggregate common spatial losses with equal parent weights and paired blocks."""
from pathlib import Path
import sys
from functools import lru_cache
import numpy as np
import pandas as pd
from archive import save
from model import MODELS

PAIRS = [('z9','m9'),('z1','m1'),('z9','uniform'),('z1','uniform'),('z1','z9')]


@lru_cache(None)
def weights(year,length):
    rng = np.random.default_rng(20261223+year)
    n = 122
    start = rng.integers(n,size=(5000,(n+length-1)//length))
    ix = ((start[:,:,None]+np.arange(length))%n).reshape(5000,-1)[:,:n]
    w = np.zeros((5001,n))
    w[0] = 1
    np.add.at(w,(np.arange(1,5001)[:,None],ix),1.)
    return w


def aggregate(z):
    # Equal tiles in each parent-summer, then equal summers, then equal parents.
    return z.groupby(['cell','year'])[MODELS].mean().groupby(level=0).mean().mean()


def reps(table, daily, length):
    ans = {}
    for i,year in table.year.items():
        g = daily[i]
        w = weights(year,length)[:,g.day.to_numpy()]
        den = w.sum(1,keepdims=True)
        ans[i] = w@g[MODELS].to_numpy()/np.where(den>0,den,np.nan)
        np.testing.assert_allclose(ans[i][0],table.loc[i,MODELS].to_numpy(float),atol=1.e-13,rtol=0)
    return ans


def pool(g, bootstrap):
    parents = []
    for _,rows in g.groupby('cell'):
        z = [np.mean([bootstrap[i] for i in q.index],axis=0) for _,q in rows.groupby('year')]
        parents.append(np.mean(z,axis=0))
    values = np.mean(parents,axis=0)
    np.testing.assert_allclose(values[0],aggregate(g),atol=1.e-13,rtol=0)
    return dict(zip(MODELS,values.T))


def metrics(m, ref, scores):
    a,b = scores[m],scores[ref]
    keep = np.isfinite(a)&np.isfinite(b)&(b>1.e-16)
    assert keep[0]
    v = 1-a[keep]/b[keep]
    low,high = np.quantile(v[1:],[.025,.975])
    return dict(method=m,reference=ref,rmse=np.sqrt(a[0]),reference_rmse=np.sqrt(b[0]),
                skill=v[0],lo=low,hi=high,draws=len(v)-1)


def counts(g):
    return dict(parents=g.cell.nunique(),networks=g.network.nunique(),summers=g.year.nunique(),
                unit_summers=len(g),unit_days=g.days.sum(),pixel_days=g.pixel_days.sum(),
                station_days=g.station_days.sum())


def main(b):
    a = pd.read_csv(b/'units_private.csv')
    d = pd.read_csv(b/'daily_private.csv.gz')
    daily = dict(tuple(d.groupby('id')))
    boot = reps(a,daily,30)
    summary,site,omit,years,other,decomp,network = [],[],[],[],[],[],[]
    july = {}
    for i,g in daily.items():
        july[i] = g[g.day.between(30,91)][MODELS].mean()
    for (metric,scale),raw in a.groupby(['metric','scale']):
        key = dict(metric=metric,scale=scale)
        for c,g in raw.groupby('cell'):
            scores = pool(g,boot)
            r = dict(**key,network=g.network.iloc[0],cell=c,map_set=g.map_set.iloc[0],**counts(g))
            for m,ref in PAIRS[:2]:
                site.append(dict(**r,**metrics(m,ref,scores),vs_uniform=1-scores[m][0]/scores['uniform'][0]))
        for subset in ('complete','expanded','supplement'):
            g = raw if subset=='expanded' else raw[raw.map_set==subset]
            if g.empty:
                continue
            lab = dict(**key,sample=subset)
            scores = pool(g,boot)
            for m,ref in PAIRS:
                by = g.groupby(['cell','year'])[[m,ref]].mean().groupby(level=0).mean()
                summary.append(dict(**lab,**counts(g),improved=int((by[m]<by[ref]-1.e-14).sum()),
                                    **metrics(m,ref,scores)))
            if subset=='supplement':
                continue
            for m,ref in PAIRS[:2]:
                if metric=='level':
                    total = scores[ref][0]
                    def comp(k,part):
                        return g.groupby(['cell','year'])[k+part].mean().groupby(level=0).mean().mean()
                    parts = [(comp(ref,p)-comp(m,p))/total for p in ('_mean','_vary')]
                    assert abs(sum(parts)-(1-scores[m][0]/total))<1.e-10
                    decomp.append(dict(**lab,method=m,reference=ref,time_mean=parts[0],
                                       varying=parts[1],skill=sum(parts)))
                for yr,x in g.groupby('year'):
                    v = aggregate(x)
                    years.append(dict(**lab,year=yr,method=m,reference=ref,**counts(x),
                                      skill=1-v[m]/v[ref],vs_uniform=1-v[m]/v.uniform))
                if g.cell.nunique()>=2:
                    for cell in sorted(g.cell.unique()):
                        v = aggregate(g[g.cell!=cell])
                        omit.append(dict(**lab,removed=cell,method=m,reference=ref,
                                         skill=1-v[m]/v[ref],vs_uniform=1-v[m]/v.uniform))
                for net,x in g.groupby('network'):
                    v = aggregate(x)
                    network.append(dict(**lab,network=net,method=m,reference=ref,**counts(x),
                                        skill=1-v[m]/v[ref],vs_uniform=1-v[m]/v.uniform))
                mid = g.copy()
                mid[MODELS] = np.stack([july[i] for i in g.index])
                mid = mid.dropna(subset=MODELS)
                if len(mid):
                    v = aggregate(mid)
                    other.append(dict(**lab,method=m,reference=ref,**{k:u for k,u in counts(mid).items()
                                       if k in ('parents','unit_summers')},
                                      skill=1-v[m]/v[ref],vs_uniform=1-v[m]/v.uniform))
    blocks = []
    for length in (7,60):
        bs = reps(a,daily,length)
        for (metric,scale),raw in a.groupby(['metric','scale']):
            for subset in ('complete','expanded'):
                g = raw if subset=='expanded' else raw[raw.map_set==subset]
                if g.empty:
                    continue
                scores = pool(g,bs)
                for m,ref in PAIRS[:2]:
                    blocks.append(dict(metric=metric,scale=scale,sample=subset,block=length,
                                       **metrics(m,ref,scores)))
    for name,rows in [('summary',summary),('parents',site),('by_year',years),('by_network',network),
                      ('blocks',blocks),('omit',omit),('jul_aug',other),('decomposition',decomp)]:
        save(name,rows)
    print(len(summary),'paired comparisons with conditional intervals')


if __name__=='__main__':
    main(Path(sys.argv[1]))
