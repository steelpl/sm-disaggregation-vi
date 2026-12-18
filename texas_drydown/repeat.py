"""Separate reproducible spatial structure from event-to-event variation."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from events import read, windows, PRED, OUT
from rain import DATES

TARGETS=['theta0','logk','loss4','k']
NBOOT=5000
MIN=3


def cor(x,y):
    if len(x)<3 or np.std(x)<1.e-10 or np.std(y)<1.e-10:
        return np.nan
    return float(np.corrcoef(x,y)[0,1])


def frame(g,target,scope='parent',unit='pixel'):
    """One vote per pixel in each event even if multiple stations coincide."""
    z=g.dropna(subset=[target])
    keys=['year','event','tile',unit]
    x=z.groupby(keys,as_index=False)[[target,*PRED]].mean().rename(columns={target:'value'})
    if scope=='local':
        group=['event','tile']
        x=x.loc[x.groupby(group).value.transform('size')>=2].copy()
    else:
        group=['event']
        x=x.loc[x.groupby(group).value.transform('size')>=6].copy()
    x['anomaly']=x.value-x.groupby(group).value.transform('mean')
    return x


def repeat_stat(x,unit='pixel',boot=False):
    year=[x[x.year==y].pivot(index='event',columns=unit,values='anomaly') for y in (2021,2022)]
    common=[q.columns[q.count()>=MIN] for q in year]
    keys=common[0].intersection(common[1])
    a,b=[q[keys].values for q in year]
    cols=dict(n2021=len(a),n2022=len(b),repeated=len(keys))
    if len(keys)<4:
        return cols,None
    avg=np.column_stack([np.nanmean(h,axis=0) for h in (a,b)])
    cols.update(r=cor(*avg.T),rho=cor(*rankdata(avg,axis=0).T))
    if boot:
        # Resample entire storms independently in each year, holding sites fixed.
        rng=np.random.default_rng(20261218)
        def means(h):
            draws=rng.multinomial(len(h),np.full(len(h),1/len(h)),size=NBOOT)
            count=draws@np.isfinite(h)
            return (draws@np.nan_to_num(h))/np.where(count>0,count,np.nan)
        v,w=means(a),means(b)
        present=np.isfinite(v)&np.isfinite(w)
        ok=present.sum(1)>=max(4,int(np.ceil(.75*len(keys))))
        def center(t):
            z=np.where(present[ok],t[ok],np.nan)
            return np.nan_to_num(z-np.nanmean(z,axis=1,keepdims=True))
        u,v=center(v),center(w)
        vals=(u*v).sum(1)/np.sqrt((u*u).sum(1)*(v*v).sum(1))
        if np.isfinite(vals).any():
            cols.update(zip(('lo','hi'),np.nanpercentile(vals,[2.5,97.5])))
            cols['usable_draws']=np.isfinite(vals).sum()
    return cols,pd.DataFrame({unit:keys,'y2021':avg[:,0],'y2022':avg[:,1]})


def report(base):
    z=pd.read_csv(base/'events_private.csv.gz')
    g=z[z.case=='primary']
    a,rain=read(base)
    rows=[]
    for yr in [2021,2022,'both']:
        y=g.copy() if yr=='both' else g[g.year==yr]
        matched=y.dropna(subset=['k','k_day'])
        candidates=sum(1 for i,_,_ in windows(rain) if yr=='both' or DATES[i].year==yr)
        sel=y.dropna(subset=['k'])
        rows.append(dict(year=yr,candidate_storms=candidates,storms=y.event.nunique(),
            sites=y.sid.nunique(),pixels=y.pixel.nunique(),station_events=len(y),
            pixel_events=y[['event','pixel']].drop_duplicates().shape[0],valid_3h=len(sel),
            sites_3h=sel.sid.nunique(),pixels_3h=sel.pixel.nunique(),median_k=sel.k.median(),
            boundary_fraction=sel.boundary.mean(),valid_daily=y.k_day.count(),paired=len(matched),
            daily_vs_3h_r=cor(np.log(matched.k),np.log(matched.k_day)),
            median_abs_log_error=np.abs(np.log(matched.k/matched.k_day)).median(),
            median_day_over_3h=(matched.k_day/matched.k).median(),
            median_loss4=y.loss4.median(),t0_median=y.theta0.median(),
            age_median=y.age.median(),age_p95=y.age.quantile(.95)))
    support=pd.DataFrame(rows)
    support.to_csv(OUT/'support.csv',index=False,float_format='%.10g')
    print(support.round(4).T.to_string())
    rows=[]
    plot=[]
    for case,d in z.groupby('case',sort=False):
        for target in TARGETS:
            for unit,scope in [('pixel','parent'),('pixel','local'),('sid','parent')]:
                if case!='primary' and (unit!='pixel' or scope!='parent'):
                    continue
                x=frame(d,target,scope,unit)
                stats,m=repeat_stat(x,unit,case=='primary')
                by=['event'] if scope=='parent' else ['event','tile']
                variation=x.groupby(by).value.std()
                rows.append(dict(case=case,target=target,unit=unit,scope=scope,
                       samples=len(x),groups=len(variation),median_spatial_sd=variation.median(),**stats))
                if case=='primary' and unit=='pixel' and scope=='parent' and m is not None:
                    plot.append(m.assign(target=target))
    pd.concat(plot).to_csv(base/'repeat_private.csv',index=False)
    rep=pd.DataFrame(rows)
    rep.to_csv(OUT/'repeatability.csv',index=False,float_format='%.10g')
    print(rep[rep.case=='primary'].round(4).to_string(index=False))


if __name__=='__main__':
    report(Path(sys.argv[1]))
