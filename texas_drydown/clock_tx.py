"""Assess how source transitions, forcing time and model choice affect drydowns."""
from pathlib import Path
import sys
import h5py
import numpy as np
import pandas as pd
from rain import OUT, DATES
from events import windows, read
from parent_tx import samples, signals, summarize
from repeat import NBOOT


def wbm(product,a):
    outputs=[]
    for sub in ['r049_c193','r097_c193']:
        folder=product/'SMAP_am'/sub
        with h5py.File(folder/'patch.mat') as f:
            i=np.flatnonzero(f['rows'][:,0]==101).item()
            j=np.flatnonzero(f['cols'][:,0]==218).item()
            assert f['stableOffset'][j,i]==1 and f['offset'][j,i]==1
            shift=int(f['offset'][j,i])
        with h5py.File(folder/'physics.mat') as f:
            assert f['wbm'].shape[0]==1828
            outputs.append(f['wbm'][:,j,i].astype(float))
    np.testing.assert_allclose(*outputs,rtol=1.e-6,atol=1.e-7)
    # As in nc_read_patch.m and nc_run_patch.m, observations at or after
    # 12 UTC are indexed to the next midnight on the production WBM clock.
    with h5py.File(product/'SM_SMAP_am_PGMN.mat') as f:
        ix=pd.to_datetime(f['dateYMD'][0].astype(int).astype(str),format='%Y%m%d').get_indexer(DATES)
        assert ix.min()>=0 and np.all(np.diff(ix)==1)
        np.testing.assert_allclose(f['sm_all'][ix[0]:ix[-1]+1,217,100]/1000.,a['sm'],atol=1.e-10)
    return outputs[0][ix+shift],outputs[0][ix]


def compare(base,product):
    a,p=read(base)
    baseline,earlier=wbm(product,a)
    _,p00=read(base,early=True)
    z=a['sm']
    cases={'merged':z,'WBM':baseline,'WBM_previous_midnight':earlier}
    events=[]
    obs=[]
    daily=[]
    for clock in ['matched','noon','next_midnight']:
        signals_obs=dict(a)
        if clock!='matched':
            signals_obs['y']=a['v3'][0::8] if clock=='noon' else a['v3'][4::8]
        for idx,t,end in windows(p):
            y,_=samples(signals_obs,t,end,'pixels')
            dry00=p00[t+1:end+2].mean(1).max()<=2
            split='fit_period' if DATES[t]<=pd.Timestamp('2022-05-31') else 'later'
            status=a['flag'][t:end+1]
            info=dict(event=idx,clock=clock,no_extra_rain=dry00,period=split)
            ref=signals(y)
            for key,raw in cases.items():
                vv=raw[t:end+1]
                s=signals(vv)
                events.append(dict(**info,method=key,**{'ref_'+k:v for k,v in ref.items()},**s))
                for j,(u,v) in enumerate(zip(y,vv)):
                    daily.append(dict(**info,method=key,lag=j,ref=u,value=v))
                    if j:
                        obs.append(dict(**info,method=key,lag=j,ref=u-y[j-1],value=v-vv[j-1],
                                   switch=int(status[j]!=status[j-1])))
    e=pd.DataFrame(events)
    d=pd.DataFrame(daily)
    q=pd.DataFrame(obs)
    q['error']=abs(q.value-q.ref)
    q.to_csv(base/'clock_steps_private.csv.gz',index=False)
    e.to_csv(base/'clock_events_private.csv.gz',index=False)
    vals=[]
    for (clock,method),g in e.groupby(['clock','method']):
        if clock!='matched' and method=='WBM_previous_midnight':
            continue
        for sample,keep in [('all',g),('dry_both_clocks',g[g.no_extra_rain]),('later',g[g.period=='later'])]:
            if clock!='matched' and sample!='all':continue
            x=d[(d.clock==clock)&(d.method==method)&d.event.isin(keep.event)]
            u=q[(q.clock==clock)&(q.method==method)&q.event.isin(keep.event)]
            for key in ['level','daily_change','loss4','theta0','k']:
                if key in ['level','daily_change']:
                    table=x if key=='level' else u
                    metrics=summarize(table.ref,table.value)
                else:
                    metrics=summarize(keep['ref_'+key],keep[key])
                vals.append(dict(clock=clock,sample=sample,method=method,target=key,windows=len(keep),**metrics))
    result=pd.DataFrame(vals)
    result.to_csv(OUT/'clock_model.csv',index=False,float_format='%.10g')
    print(result.query("clock=='matched' and sample=='all'").round(5).to_string(index=False))
    rows=[]
    for (clock,method),u in q.groupby(['clock','method']):
        for label,x in [('all',u),('after_day1',u[u.lag>1]),('dry_both_clocks',u[u.no_extra_rain])]:
            if method=='WBM_previous_midnight' or (clock!='matched' and label!='all'):continue
            paired=x.groupby(['event','switch']).error.mean().unstack().dropna()
            diff=paired[1]-paired[0]
            if len(diff)==0:continue
            rng=np.random.default_rng(20261218)
            low,high=np.quantile(rng.choice(diff.to_numpy(),size=(NBOOT,len(diff))).mean(1),[.025,.975])
            rows.append(dict(clock=clock,method=method,sample=label,events=len(diff),same=paired[0].mean(),
                    switch=paired[1].mean(),delta=diff.mean(),lo=low,hi=high))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'clock_switch.csv',index=False,float_format='%.10g')
    print(df.round(5).to_string(index=False))


if __name__=='__main__':
    compare(Path(sys.argv[1]),Path(sys.argv[2]))
