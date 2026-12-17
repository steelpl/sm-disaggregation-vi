"""Blind native-SMAP evaluation over six held-out geographic strata."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from models import (OUT, REGIONS, SITES, data, model, centered, constrain,
                    DATES, predict_parts)

METHODS = ('uniform','soil','terrain','cover','static','rain','static_rain','lag30','static_lag30')
MEASURES = ('mse','fixed','variable','power','target','days','fallback')


def parts(z):
    return dict(uniform=np.zeros(9),soil=z['soil'],terrain=z['terrain'],cover=z['cover'],
                static=z['static'],rain=z['rain'],static_rain=z['static']+z['rain'],
                lag30=z['lag30'],static_lag30=z['static']+z['lag30'])


def stats(pred,y):
    e = pred-y
    mse = np.mean(e**2)
    fixed = np.mean(e.mean(0)**2)
    return mse,fixed,mse-fixed,np.mean(pred**2),np.mean(y**2)


def measure(d,base):
    table = d['table']
    fits = {r:model(base,r,2023) for r in REGIONS}
    rows = []
    for i in range(len(SITES),len(table)):
        row = table.iloc[i]
        days = np.flatnonzero(d['valid'][i] & (DATES.year>=2023))
        obs = d['sm'][i,days]
        mean = obs.mean(1)
        y = centered(obs)
        z = predict_parts(fits[row.region],d['fixed'][i],d['rain'][i],days)
        candidates = {m:constrain(x,mean,d['phi'][i]) for m,x in parts(z).items()}
        # Each event subset is compared with its own matched uniform comparator.
        wet = d['rain'][i,days-1].max(1)>=5.
        for subset,sel in [('both',np.ones(len(y),bool)),('2023',DATES.year[days]==2023),
                           ('2024',DATES.year[days]==2024),('wet',wet),('other',~wet)]:
            if sel.sum()<10:
                continue
            day_count=sel.sum()
            n_above=(mean[sel]>=d['phi'][i]).sum()
            for key,a in candidates.items():
                rows.append((row['name'],row.region,row.lat,row.lon,subset,key,
                             *stats(a[sel],y[sel]),day_count,n_above))
        if i%500==0:
            print('evaluated',i,flush=True)
    return pd.DataFrame(rows,columns=['block','region','lat','lon','subset','method',*MEASURES])


def boot(df):
    # Sample whole five-degree geographic groups, separately inside each region.
    # Keep all dates and paired predictions for each selected group.
    rng = np.random.default_rng(20261217)
    reps,clusters = [],[]
    methods = list(METHODS)
    for reg,g in df[df.subset=='both'].groupby('region'):
        a = g.pivot(index=['block','lat','lon'],columns='method',values='mse')[methods].reset_index()
        xy = [np.floor(a.lat/5),np.floor(a.lon/5)]
        u = a.groupby(xy)[methods].sum().to_numpy()
        n = a.groupby(xy).size().to_numpy()
        draw = rng.multinomial(len(u),np.full(len(u),1/len(u)),size=5000)
        reps.append((draw@u)/(draw@n)[:,None])
        clusters.append(len(u))
    v = np.mean(reps,axis=0)
    res=[]
    for m,base in [(m,'uniform') for m in methods]+[
            ('static_rain','static'),('static_rain','rain'),('rain','lag30'),('static_rain','static_lag30')]:
        delta = 1-v[:,methods.index(m)]/v[:,methods.index(base)]
        lo,hi = np.percentile(delta,[2.5,97.5])
        res.append(dict(method=m,comparator=base,spatial_groups=sum(clusters),lo=lo,hi=hi))
    return pd.DataFrame(res)


def summary(df):
    rows=[]
    for subset,f in df.groupby('subset'):
        for scope in ['REGION_MEAN','ALL_BLOCKS',*REGIONS]:
            a = f if scope in ('REGION_MEAN','ALL_BLOCKS') else f[f.region==scope]
            by = a.groupby(['region','method'])[list(MEASURES)].mean()
            s = (by.groupby('method').mean() if scope=='REGION_MEAN'
                 else a.groupby('method')[list(MEASURES)].mean())
            b = s.loc['uniform']
            for key,r in s.iterrows():
                sub = a[a.method==key].set_index('block')
                ref = a[a.method=='uniform'].set_index('block')
                assert sub.index.equals(ref.index)
                rows.append(dict(scope=scope,subset=subset,method=key,blocks=len(sub),
                    days=sub.days.sum(),above_phi=sub.fallback.sum(),rmse=np.sqrt(r.mse),
                    skill=1-r.mse/b.mse,static_skill=1-r.fixed/b.fixed,
                    dynamic_skill=1-r.variable/b.variable,rms_ub=np.sqrt(r.variable),
                    amplitude=np.sqrt(r.power/b.target),n_better=(sub.mse<ref.mse-1.e-15).sum()))
    return pd.DataFrame(rows)


def run(base):
    f=measure(data(base),base)
    f.to_csv(base/'metrics_by_block.csv.gz',index=False)
    s=summary(f)
    s.to_csv(OUT/'regional_scores.csv',index=False,float_format='%.10g')
    ci=boot(f)
    ci.to_csv(OUT/'regional_intervals.csv',index=False,float_format='%.10g')
    print(s[(s.scope=='REGION_MEAN')&(s.subset=='both')].round(6).to_string(index=False))
    print(s[(s.subset=='both')&(s.method=='static_rain')].round(5).to_string(index=False))
    print(ci.round(5).to_string(index=False))


if __name__=='__main__':
    run(Path(sys.argv[1]))
