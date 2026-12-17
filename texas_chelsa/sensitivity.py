"""Support, timing and concentration checks. Never refit from these results."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from tx_inputs import RAIN_DATES, load_rain, EVAL, OUT
from metrics_tx import corr, parts, gain


def compare(x,y,days,domain):
    a,b=parts(x),parts(y)
    rows=[]
    for key in ['parent36','within9']:
        u,v=a[key],b[key]
        err=((u-v)**2).mean(1)
        zero=(v**2).mean(1)
        rows.append(dict(domain=domain,days=len(days),scale=key,
             r_means=corr(x.mean(1),y.mean(1)),r_spatial=corr(u,v),
             rms_ratio=np.sqrt(np.mean(u**2)/np.mean(v**2)),**gain(err,zero,days)))
    return rows


def station_rain(g,pred,ref):
    # Same sampled 1 km pixels, area weighting and dates as Stage 2.
    loc=g.drop_duplicates(['date','i','j']).copy()
    times=EVAL.get_indexer(loc.date)
    cell=(loc.i*36+loc.j).values
    loc['x']=pred[times,cell]
    loc['y']=ref[times,cell]
    by=['date','tile']
    a=loc[loc.groupby(by)['x'].transform('size')>=2].copy()
    c=a[['x','y']]-a.groupby(by)[['x','y']].transform('mean')
    a['xx']=c.x**2
    a['yy']=c.y**2
    a['xy']=c.x*c.y
    scores=a.groupby(by)[['xx','yy','xy']].mean().groupby('date').mean()
    assert len(scores)==311
    xx,yy,xy=scores.mean()
    return dict(domain='station_pixels_00',days=len(scores),scale='within9',
            r_means=np.nan,r_spatial=xy/np.sqrt(xx*yy),rms_ratio=np.sqrt(xx/yy),
            **gain(scores.xx+scores.yy-2*scores.xy,scores.yy,scores.index.day_of_year.values-1))


def check(base):
    f=load_rain(base)
    g=pd.read_csv(base/'matches_private.csv.gz',parse_dates=['date'])
    rows=[]
    annual=EVAL.day_of_year.values-1
    for year in [2021,2022]:
        k=np.flatnonzero(RAIN_DATES.year==year)
        rows+=compare(f['P1'][k],f['P2'][k],annual,'rain_'+str(year))
    days=pd.DatetimeIndex(g.date.unique()).sort_values()
    ix=RAIN_DATES.get_indexer(days-pd.Timedelta(days=1))
    assert len(days)==311 and (days==EVAL[:311]).all()
    late=np.load(base.parent/'fine_recovery'/'mrms11.npz')
    late_dates=pd.to_datetime(late['end'].astype(str),format='%Y%m%d')
    t=late_dates.get_indexer(days)
    assert (t>=0).all() and (late['hour'][t]==11).all()
    p1=f['P1'][ix]
    p2=f['P2'][ix]
    for tag,mrms in [('00',p2),('11',late['rain'][t].reshape(len(t),-1))]:
        rows+=compare(p1,mrms,days.day_of_year.values-1,'matched_'+tag)
    rows.append(station_rain(g,p1,p2))
    z=pd.DataFrame(rows)
    z.to_csv(OUT/'rain_sensitivity.csv',index=False,float_format='%.10g')
    print(z.round(6).to_string(index=False))
    # Check robustness to block duration and removal of a dominant storm.
    rain=pd.read_csv(base/'rain_losses.csv.gz',parse_dates=['date'])
    soil=pd.read_csv(base/'soil_daily_private.csv.gz',parse_dates=['date'])
    rain=rain[rain.accum_days==1]
    stats=[]
    for name,d in [('rain',rain),('soil',soil)]:
        for scale in ('parent36','within9'):
            x=d[d.scale==scale]
            for block in (7,14,30):
                for k,ref in [('P1','P3'),('P1','P0')]:
                    stats.append(dict(endpoint=name,scale=scale,method=k,reference=ref,
                             block_days=block,**gain(x[k],x[ref],x.date.dt.day_of_year.to_numpy()-1,block)))
    pd.DataFrame(stats).to_csv(OUT/'interval_sensitivity.csv',index=False,float_format='%.10g')
    ref=(parts(p2)['within9']**2).mean(1)
    rank=np.argsort(-ref)
    outputs=[]
    for n in [0,1,3,5,10]:
        keep=np.sort(rank[n:])
        y=parts(p2[keep])['within9']
        x=parts(p1[keep])['within9']
        s=soil[soil.scale=='within9'].set_index('date').loc[days[keep]]
        outputs.append(dict(excluded=n,days=len(keep),fraction_rain_energy_removed=1-ref[keep].sum()/ref.sum(),
                     rain_skill=1-np.mean((x-y)**2)/np.mean(y**2),soil_skill=1-s.P1.mean()/s.P3.mean()))
    pd.DataFrame(outputs).to_csv(OUT/'storm_sensitivity.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(outputs).round(7).to_string(index=False))
    print('Illustration',days[rank[0]]-pd.Timedelta(days=1))


if __name__=='__main__':
    check(Path(sys.argv[1]))
