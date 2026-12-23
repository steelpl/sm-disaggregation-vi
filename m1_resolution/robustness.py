"""Exploratory checks of regional dependence and changing support across scales."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from inference import exact,holm,statistics,parents
from maps import save
from scores import MOM,UNIT,COUNTS


def components(cells,radius):
    # Combine connected components, so parents sharing a boundary or a corner
    # cannot be treated as independent in this sensitivity analysis.
    cells = np.asarray(cells)
    rc = np.stack([cells//1000,cells%1000],axis=1)
    near = abs(rc[:,None]-rc[None,:]).max(axis=2)<=radius
    labels = np.arange(len(rc))
    for _ in range(len(rc)):
        labels = np.where(near,labels,10000).min(axis=1)
    return labels


def clustered(t):
    out = []
    for radius in [0,1,2]:
        family = []
        for k,g in t.groupby('fine'):
            m = parents(g)
            groups = components(m.index,radius)
            # Keep point estimates and unit weights fixed. Flip the sign of
            # every member of a connected region together.
            z = m.groupby(groups).sum()
            family.append(dict(radius=radius,fine=k,parents=len(m),clusters=len(z),
                        largest=np.bincount(groups).max(),
                        p_info=exact(z.xy.to_numpy()),p_mse=exact((z.yy-z.mse).to_numpy())))
        for label in ['info','mse']:
            p = holm([r['p_'+label] for r in family])
            for row,v in zip(family,p):
                row['holm_'+label] = v
        out.extend(family)
    save('regional',out)


def pooled(g):
    daily = g.groupby(['cell','year','day'])[MOM].mean()
    return daily.groupby(level=[0,1]).mean().groupby(level=0).mean()


def same_days(d):
    # Overlap requires eligibility at multiple steps on the same parent-day.
    # Blocks need not coincide inside the parent.
    rows = []
    for subset in [(9,3),(3,1),(9,3,1)]:
        key = ['cell','year','day']
        ok = d[d.fine.isin(subset)].copy()
        ok = ok[ok.groupby(key).fine.transform('nunique')==len(subset)]
        days = ok[key].drop_duplicates()
        use = days.groupby(['cell','year']).size()
        ok = ok.merge(use[use>=60].rename('days').reset_index(),on=['cell','year'])
        for k,v in ok.groupby('fine'):
            m = pooled(v)
            r,s = statistics(m.mean().to_numpy())
            rows.append(dict(scales='_'.join(map(str,subset)),fine=k,parents=len(m),
                             days=len(v[key].drop_duplicates()),r=float(r),skill=s))
    save('overlap',rows)


def sampling(b):
    from scores import pixel_data,child_rows,daily,keep,DAY
    from maps import STEPS,TEXAS
    from inference import summary
    q = pixel_data(b)
    px = q[(q.cell!=TEXAS)&(q.metric=='level')]
    support,full = [],[]
    for p,k in STEPS:
        t = keep(child_rows(px,p,k),2)
        n = t.groupby(DAY).size()
        support.append(dict(coarse=p,fine=k,child_days=len(t),one_station=(t.station_days==1).sum(),
                       one_pixel=(t.pixel_days==1).sum(),block_days=len(n),two_children=(n==2).sum()))
        d = daily(keep(child_rows(px,36,k),2),'area',36,k)
        z = d.groupby(UNIT,as_index=False).agg({'day':'size',**dict.fromkeys(COUNTS,'sum'),
                                                  **dict.fromkeys(MOM,'mean')})
        full.append(dict(fine=k,**summary(z)))
    save('sampling',support)
    save('area',full)


def main(b):
    u = pd.read_csv(b/'units_private.csv',converters={k:float for k in MOM})
    d = pd.read_csv(b/'daily_private.csv.gz',converters={k:float for k in MOM})
    def subset(t):
        return t[(t.design=='nested')&(t.metric=='level')&(t['sample']=='external')]
    t = subset(u)
    sampling(b)
    clustered(t)
    same_days(subset(d))
    rows = []
    for k,g in t.groupby('fine'):
        for name,q in [('outside_SNOTEL',g[g.network!='SNOTEL']),('omit89184',g[g.cell!=89184]),
                       ('two_summers',g[g.groupby(['cell','group']).year.transform('nunique')==2])]:
            if q.empty:
                continue
            m = parents(q)
            r,s = statistics(m.mean().to_numpy())
            rows.append(dict(test=name,fine=k,parents=len(m),block_days=q.day.sum(),
                             r=float(r),skill=s))
    save('sensitivity',rows)
    print('Spatial dependence and matched-date checks complete')


if __name__=='__main__':
    main(Path(sys.argv[1]))
