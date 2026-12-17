"""Verify the same exponential memory at 108 -> 36 km on withheld native SMAP."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from decay import OUT, DATES, HORIZON, SITES, REGIONS, storage, chosen
from regional import summary, stats, MEASURES
from models import data, model, centered, constrain, predict_parts

METHODS=['uniform','static_rain','static_decay','decay','decay_lag30']


def paired(f):
    rng=np.random.default_rng(20261217)
    reps=[]
    totals=[]
    counts=[]
    for reg,g in f[f.subset=='both'].groupby('region'):
        a=g.pivot(index=['block','lat','lon'],columns='method',values='mse')[METHODS].reset_index()
        groups=a.groupby([np.floor(a.lat/5),np.floor(a.lon/5)])
        u=groups[METHODS].sum().to_numpy()
        n=groups.size().to_numpy()
        draw=rng.multinomial(len(u),np.full(len(u),1/len(u)),size=5000)
        draw=np.vstack([np.ones(len(u)),draw])
        totals.append(draw@u)
        counts.append((draw@n)[:,None])
        reps.append(totals[-1]/counts[-1])
    summaries=dict(REGION_MEAN=np.mean(reps,axis=0),ALL_BLOCKS=np.sum(totals,axis=0)/np.sum(counts,axis=0))
    rows=[]
    for scope,v in summaries.items():
        for k,ref in [(k,'uniform') for k in METHODS[1:]]+[
                ('static_decay','static_rain'),('decay','decay_lag30')]:
            gain=1-v[:,METHODS.index(k)]/v[:,METHODS.index(ref)]
            lo,hi=np.percentile(gain[1:],[2.5,97.5])
            rows.append(dict(scope=scope,method=k,reference=ref,gain=gain[0],lo=lo,hi=hi))
    return pd.DataFrame(rows)


def evaluate(base):
    prev=base.parent/'spatial_transfer'
    d=data(prev)
    fits={r:(model(prev,r,2023),*chosen(r,2023)) for r in REGIONS}
    rows=[]
    stop=(DATES.year<2023).sum()
    for i in range(len(SITES),len(d['table'])):
        row=d['table'].iloc[i]
        m,tau,b=fits[row.region]
        days=np.flatnonzero(d['valid'][i] & (DATES.year>=2023))
        obs=d['sm'][i,days]
        mean=obs.mean(1)
        y=centered(obs)
        p=d['rain'][i]
        z=predict_parts(m,d['fixed'][i],p,days)
        h=centered(storage(p,tau))
        h=b*(h-h[HORIZON-1:stop-1].mean(0))
        a=h[days-1]
        candidates=dict(uniform=np.zeros(9),static_rain=z['static']+z['rain'],
                        static_decay=z['static']+a,decay=a,decay_lag30=h[days-31])
        maps={k:constrain(x,mean,d['phi'][i]) for k,x in candidates.items()}
        wet=p[days-1].max(1)>=5.
        for tag,sel in [('both',np.ones(len(days),bool)),('2023',DATES.year[days]==2023),
                        ('2024',DATES.year[days]==2024),('wet',wet),('other',~wet)]:
            if sel.sum()<10:
                continue
            for k,x in maps.items():
                rows.append((row['name'],row.region,row.lat,row.lon,tag,k,*stats(x[sel],y[sel]),
                             sel.sum(),(mean[sel]>=d['phi'][i]).sum()))
    f=pd.DataFrame(rows,columns=['block','region','lat','lon','subset','method',*MEASURES])
    s=summary(f)
    key=['scope','subset','method']
    prior=pd.read_csv(OUT.parents[1]/'spatial_transfer/results/regional_scores.csv',keep_default_na=False)
    prior=prior[prior.method.isin(['uniform','static_rain'])].set_index(key)
    cols=['blocks','days','skill','rmse']
    np.testing.assert_allclose(s.set_index(key).loc[prior.index,cols],prior[cols],atol=1.e-9)
    intervals=paired(f)
    f.to_csv(base/'transfer_private.csv.gz',index=False)
    s.to_csv(OUT/'transfer.csv',index=False,float_format='%.10g')
    intervals.to_csv(OUT/'transfer_intervals.csv',index=False,float_format='%.10g')
    print(intervals.to_string(index=False))
    print(s[s.subset=='both'].pivot(index='scope',columns='method',values='skill').round(5).to_string())


if __name__=='__main__':
    evaluate(Path(sys.argv[1]))
