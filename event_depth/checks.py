"""Exploratory controls for forcing, positive-only depths and local information."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from six_hour import TIMES,save
from archive import DATES
from annual import annual,paired,persist,ID,soil_table
from predict import pulse,point_tests,PAIRS
from statistics_ed import corr


def common_rain(base,data):
    # Only check the local pixel. Cover the event plus both isolation windows.
    mismatch = pd.Series(index=data.index,dtype=float)
    for c,g in data.groupby('cell'):
        with np.load(base.parent/'m2_transfer'/f'rain_{c}_private.npz') as f:
            ref = f['rain'].astype(float)
        for yr,part in g.groupby('year'):
            with np.load(base/f'rain_{c}_{yr}_private.npz') as f:
                r = f['rain'].astype(float)
            ends = TIMES[yr]
            i = np.where((ends.hour==11)&(np.arange(len(ends))>=3))[0]
            dates = ends[i]
            idx = DATES.get_indexer(dates.normalize())
            diff = abs(r[i]+r[i-1]+r[i-2]+r[i-3]-ref[np.maximum(idx,0)])
            diff[idx<0] = np.nan
            for row in part.itertuples():
                active = ((dates>row.start-pd.Timedelta('24h'))&
                          (dates<row.end+pd.Timedelta('48h')))
                assert 3<=active.sum()<=4
                mismatch.loc[row.Index] = diff[active,row.pixel].max()
    assert np.isfinite(mismatch[data.year<2024]).all()
    return mismatch


def extra_history(u):
    # A previous-year regional median omitting the target 36 km parent.
    # Use all qualified stations and one vote per donor parent.
    past = annual(u)[ID+['year','q']].rename(columns={'q':'prior'})
    past.year += 1
    h = u.merge(past,on=ID+['year'],validate='many_to_one')
    med = past.groupby(['year','cell']).prior.median().reset_index()
    def other(r):
        return med.loc[(med.year==r.year)&(med.cell!=r.cell),'prior'].median()
    h['regional'] = h.P*np.array([other(r) for r in h.itertuples()])
    h['previous'] = h.P*h.prior
    h['nonnegative'] = h.previous.clip(lower=0)
    h['zero'] = 0.
    return list(point_tests(h,'controls','delta',
                [('previous','regional'),('previous','zero'),('regional','m2_1'),
                 ('nonnegative','m2_1'),('nonnegative','regional')]))


def influence(u):
    a = annual(u)
    z = paired(a)
    pix = soil_table(a).dropna(subset=['Z'])
    rows = []
    for key,t,x,y in [('signed_gain',z,'q_past','q'),
                      ('positive_depth',z.dropna(subset=['Z','Z_past']),'Z_past','Z'),
                      ('M2_depth',pix,'Z2','Z')]:
        for cell in sorted(t.cell.unique()):
            d = t[t.cell!=cell]
            rows.append(dict(target=key,excluded_parent=cell,n=len(d),
                             rho=spearmanr(d[x],d[y]).statistic))
    save('omissions',rows)


def main(b):
    raw = pd.read_csv(b/'events_private.csv.gz',parse_dates=['start','end'])
    v = pulse(raw[(raw['mode']=='pixel')&raw.core])
    diff = common_rain(b,v)
    rows = []
    for yr,g in v.groupby('year'):
        d = diff.loc[g.index]
        rows.append(dict(year=yr,n=len(g),no_daily_reference=d.isna().sum(),above_1mm=(d>1).sum(),
                         maximum_mm=d.max(),reconstructed=(~g.original).sum()))
    save('event_check',rows)
    influence(v)
    p = v[v.delta>0]
    a = annual(p)
    # A median over event depths differs from the reciprocal of the median
    # gain for an even number of positive responses.
    med = p.groupby(ID+['year'],as_index=False).z_app.median()
    a = a.merge(med,on=ID+['year'],validate='one_to_one')
    a['Z'] = a.z_app
    z = paired(a)
    t = a.groupby(['cell','pixel','year']).Z.median().groupby(level=[0,1]).median()
    t = t.to_frame().join(a.groupby(['cell','pixel'])[['clay','sand','bdod','retention','Z2']].first()).reset_index()
    extra = [dict(predictor='previous_depth',scale='station',**corr(z,'Z_past','Z'))]
    for x in ['clay','sand','bdod','retention','Z2']:
        for scale,groups in [('pooled',None),('within_parent',['cell'])]:
            extra.append(dict(predictor=x,scale=scale,**corr(t,x,'Z',groups)))
    save('event_depths',extra)
    scores = extra_history(v)
    stats = []
    for k,h in [('consistent',v[diff<=1]),('original',v[v.original])]:
        stats.extend(persist(annual(h),k))
        if k=='consistent':
            scores.extend(point_tests(h,k,'delta',PAIRS))
    save('controls',scores)
    save('rain_persistence',stats)
    print('Rain check, leave-one-parent tests and historical controls complete')


if __name__=='__main__':
    main(Path(sys.argv[1]))
