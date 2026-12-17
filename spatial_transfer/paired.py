"""The five new HLS sites. Evaluate fixed components on matched native dates."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat,savemat

from models import (OUT,SITES,OLD,NEW,data,model,centered,constrain,
                    predict_parts,slope,DATES,YMD)
from regional import stats
from score import correlation


def to_mat(base):
    for b in NEW:
        q=base/'optical'
        v=np.load(q/(b+'.npz'))
        savemat(q/(b+'_vi.mat'),dict(vi=v['ndvi'].reshape(-1,3,3).transpose(1,2,0).astype('f4'),ymd=v['ymd']))


def residual_slope(base,d,donors,m):
    # Additional sensitivity. Use the same 2022 donors and one slope to
    # predict only what the static and rainfall model left unexplained.
    xy,xx=[],[]
    for donor in donors:
        i=list(SITES).index(donor)
        k=np.flatnonzero((DATES.year==2022)&d['valid'][i])
        vi=np.load(base/'optical'/(donor+'.npz'))['ndvi'][d['valid'][i,DATES.year==2022]]
        x=centered(vi)
        z=predict_parts(m,d['fixed'][i],d['rain'][i],k)
        y=centered(d['sm'][i,k])-z['static']-z['rain']
        xy.append(np.mean(x*y))
        xx.append(np.mean(x*x))
    return np.mean(xy)/(1.25*np.mean(xx))


def evaluate(base):
    d=data(base)
    metrics,slopes,params=[],[],[]
    for b in NEW:
        i=list(SITES).index(b)
        q=base/'optical'
        v=np.load(q/(b+'.npz'))
        inv=loadmat(q/(b+'_inversion.mat'),simplify_cells=True)
        params.append(dict(site=b,preset=inv['preset'],**{k:inv['par'][k] for k in ['k','L','alpha','R2']}))
        assert np.array_equal(inv['dates'],YMD[DATES.year==2024])
        assert np.array_equal(v['ymd'],YMD[DATES.year>=2023])
        donors=[name for name in OLD if d['table'].region.iloc[list(SITES).index(name)]!=b]
        beta=slope(base,d,donors,2022)
        resbeta=residual_slope(base,d,donors,model(base,b,2023))
        slopes.append(dict(site=b,donors='+'.join(donors),slope=beta,residual=resbeta))
        sel=(DATES.year>=2023)&d['valid'][i]
        days=np.flatnonzero(sel)
        obs=d['sm'][i,days]
        mean=obs.mean(1)
        y=centered(obs)
        vi=v['ndvi'][d['valid'][i,DATES.year>=2023]]
        h=beta*centered(vi)
        z=predict_parts(model(base,b,2023),d['fixed'][i],d['rain'][i],days)
        a,p=z['static'],z['rain']
        preds=dict(uniform=np.zeros(9),single=h,static=a,rain=p,static_rain=a+p,
                   single_static=h+a,single_rain=h+p,combined=h+a+p,residual_added=resbeta*centered(vi)+a+p,
                   proportional=mean[:,None]*centered(vi)/vi.mean(1,keepdims=True),
                   static_lag30=a+z['lag30'])
        original=inv['original'].transpose(2,0,1).reshape(-1,9).astype(float)
        original=original[d['valid'][i,DATES.year==2024]]
        assert np.max(abs(original.mean(1)-mean[DATES.year[days]==2024]))<1.e-4
        maps={k:constrain(x,mean,d['phi'][i]) for k,x in preds.items()}
        select24=DATES.year[days]==2024
        maps['original']=constrain(centered(original),mean[select24],d['phi'][i])
        np.savez_compressed(base/(b+'_contrasts.npz'),ymd=YMD[days],parent=mean,**maps)
        for subset,use in [('both',np.ones(len(days),bool)),('2023',~select24),('2024',select24)]:
            for key,x in maps.items():
                if key=='original' and subset!='2024':
                    continue
                pred=x if key=='original' else x[use]
                target=y[use]
                mse,fixed,dynamic,power,total=stats(pred,target)
                r=correlation(pred,target,1)
                metrics.append(dict(site=b,period=subset,method=key,days=use.sum(),mse=mse,
                                fixed=fixed,dynamic=dynamic,power=power,variance=total,
                                median_day_r=np.nanmedian(r) if np.isfinite(r).any() else np.nan))
    frame=pd.DataFrame(metrics)
    keys=['days','mse','fixed','dynamic','power','variance']
    avg=frame.groupby(['period','method'],as_index=False)[keys].mean()
    avg['days']=frame.groupby(['period','method']).days.sum().to_numpy()
    avg['site']='MEAN'
    tab=pd.concat([frame,avg],ignore_index=True)
    tab['rmse']=np.sqrt(tab.mse)
    tab['rms_ub']=np.sqrt(tab.dynamic)
    tab['skill']=1-tab.mse/tab.variance
    tab['relative_amplitude']=np.sqrt(tab.power/tab.variance)
    tab.to_csv(OUT/'hls_scores.csv',index=False,float_format='%.10g')
    pd.DataFrame(slopes).to_csv(OUT/'hls_slopes.csv',index=False)
    pd.DataFrame(params).to_csv(OUT/'inversion.csv',index=False)
    print(tab[(tab.site=='MEAN')&(tab.period!='2023')][['period','method','days','rmse','rms_ub','skill']].round(6).to_string(index=False))
    print(tab[tab.period=='both'].pivot(index='site',columns='method',values='skill').round(5).to_string())


if __name__=='__main__':
    if '--mat' in sys.argv:
        to_mat(Path(sys.argv[1]))
    else:
        evaluate(Path(sys.argv[1]))
