"""Station persistence and soil associations on eligible pixel summaries."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from events import PROPS
from six_hour import save
from statistics_ed import corr

ID = ['cell','station']
STATIC = ['pixel','network','Z0','complete']+PROPS


def samples(t):
    u = t[t.core].copy()
    lag = u.dropna(subset=['lag']).copy()
    lag['q'] = lag.lag/lag.P
    return {'primary':(u,3),'two':(u,2),'four':(u,4),'broad':(t,3),
            'short':(u[u.duration==6],3),'dry_initial':(u[u.initial<.7*u.phi],3),
            'lag3':(lag,3),'complete':(u[u.complete],3),'omit89184':(u[u.cell!=89184],3),
            'positive':(u[u.delta>0],3),'rise005':(u[u.delta>=.005],3)}


def annual(data,minimum=3):
    by = data.groupby(ID+['year'])
    g = by[STATIC].first().join(by.q.agg(q='median',events='size')).reset_index()
    g = g[g.events>=minimum].copy()
    g['Z'] = 1/g.q.where(g.q>0)
    return g


def paired(g):
    old = g[ID+['year','q','Z']].copy()
    old.year += 1
    return g.merge(old,on=ID+['year'],suffixes=('','_past'),validate='one_to_one')


def pixel_years(g):
    k = ['cell','pixel','year']
    h = g.groupby(k).q.mean().reset_index()
    return h.merge(h.assign(year=h.year+1),on=k,suffixes=('','_past'))


def persist(g,key):
    z = paired(g)
    px = pixel_years(g)
    for typ,v,x,y,grp in [('signed_gain',z,'q_past','q',None),
                          ('positive_depth',z,'Z_past','Z',None),
                          ('local_order',px,'q_past','q',['cell','year'])]:
        pairs = v.dropna(subset=[x,y])
        if grp:
            pairs = pairs[pairs.groupby(grp)[x].transform('size')>=2]
        unit = 'pixel' if grp else 'station'
        row = dict(test=key,target=typ,units=len(pairs[['cell',unit]].drop_duplicates()),
                   **corr(pairs,x,y,grp))
        if typ=='positive_depth':
            row.update(median_fold=np.exp(np.log(pairs.Z/pairs.Z_past).abs().median()),
                       within_factor2=(np.log(pairs.Z/pairs.Z_past).abs()<=np.log(2)).mean())
        yield row


def soil_table(g):
    k = ['cell','pixel']
    d = g.groupby(k+['year']).q.mean().groupby(level=[0,1]).median().to_frame()
    d = d.join(g.groupby(k)[['Z0']+PROPS].first()).reset_index()
    d['Z'] = 1/d.q.where(d.q>0)
    d['predicted_q'] = 1/d.Z2
    d['relative_q'] = d.q*d.Z0
    return d


def associations(g,key):
    d = soil_table(g)
    for predictor in ['retention','clay','sand','bdod','deficit','predicted_q','Z2','gain']:
        y = ('Z' if predictor=='Z2' else 'relative_q' if predictor=='gain' else 'q')
        targets = [y,'Z'] if predictor in ['retention','clay','sand','bdod','deficit'] else [y]
        for target in targets:
            for name,groups in [('pooled',None),('within_parent',['cell'])]:
                yield dict(test=key,predictor=predictor,target=target,scale=name,
                           **corr(d,predictor,target,groups))


def inventory(v,name):
    a = annual(v)
    positive = v.delta>0
    z = v.z_app.dropna()
    return dict(group=name,parents=v.cell.nunique(),stations=len(v[ID].drop_duplicates()),
                pixels=len(v[['cell','pixel']].drop_duplicates()),events=len(v),
                pixel_events=len(v[['cell','pixel','start','end']].drop_duplicates()),
                nonpositive=int((~positive).sum()),negative=int((v.delta<0).sum()),
                accepted_years=len(a),positive_years=int(a.Z.notna().sum()),
                median_mm=v.P.median(),median_hour=v.duration.median(),median_delta=v.delta.median(),
                median_q=v.q.median(),depth_p25=z.quantile(.25),depth_median=z.median(),
                depth_p75=z.quantile(.75),annual_depth_median=a.Z.median())


def main(b):
    raw = pd.read_csv(b/'events_private.csv.gz')
    data = raw[raw['mode']=='pixel'].copy()
    primary = data[data.core]
    info = [inventory(primary,'all')]
    for label in ('network','year'):
        info.extend(inventory(v,str(k)) for k,v in primary.groupby(label))
    save('counts',info)
    years = annual(primary)
    years.to_csv(b/'annual_private.csv',index=False)
    soil_table(years).to_csv(b/'pixels_private.csv',index=False)
    rows,soil = [],[]
    for key,(v,n) in samples(data).items():
        g = annual(v,n)
        rows.extend(persist(g,key))
        if key in ('primary','four','broad','complete','omit89184','rise005'):
            soil.extend(associations(g,key))
    for y in (2022,2023,2024):
        rows.extend(persist(years[years.year.isin([y-1,y])],f'{y-1}_{y}'))
    save('persistence',rows)
    save('associations',soil)
    print('Annual stations',len(years),'adjacent transitions',len(paired(years)))


if __name__=='__main__':
    main(Path(sys.argv[1]))
