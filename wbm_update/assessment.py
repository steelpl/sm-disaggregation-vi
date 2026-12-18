"""Matched, equal-parent evaluation with paired block uncertainty."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from drivers import SITES,OUT
from experiment import matches,METHODS
from evaluate import draws,resample

EST=['coarse','fine','old_joint','land_rain',*METHODS]
CORE=['coarse','old_joint','land_rain','offset','full','mean','nearby','nearby_b','nearby_k']
PAIRS=[(k,'coarse') for k in EST[1:]]
PAIRS+=[('full',k) for k in ['old_joint','land_rain','offset','vi_split','no_rate',
         'no_land','no_rain','no_bias','no_trend','no_pet','rain9','earlier_rain','soil9']]
PAIRS+=[(k,'full') for k in METHODS if k not in ['full','offset','no_land','no_pet','no_rain',
        'no_rate','vi_split','no_bias','no_trend','rain9','earlier_rain','soil9']]
PAIRS+=[(k,ref) for k in ['mean','nearby'] for ref in ['old_joint','land_rain',k+'_b',k+'_k']]
PAIRS+=[('nearby','mean')]
assert len(set(PAIRS))==len(PAIRS)


def read(base,site):
    f=matches(base,site)
    with np.load(base/(site+'_sample_private.npz')) as z:
        days=pd.to_datetime(z['date'].astype(str))
        day=days.get_indexer(f.date)
        col=pd.Index(z['pixels']).get_indexer(f.pixel)
        assert day.min()>=0 and col.min()>=0
        for method in METHODS:f[method]=z[method][day,col]
    old=base.parent/'wbm_vi'
    with np.load(old/('heldout_private.npz' if site=='Texas' else site+'_maps.npz')) as z:
        f['old_joint']=z['joint'][day,f.pixel.values]
    rc=SITES[site][1]
    with np.load(base.parent/'fine_recovery'/'maps'/rc/'maps.npz') as z:
        t=pd.Index(z['ymd']).get_indexer(f.date.dt.strftime('%Y%m%d').astype(int))
        assert np.min(t)>=0
        f['land_rain']=z['S9_D'][t,f.i.to_numpy(int),f.j.to_numpy(int)]
    assert np.isfinite(f[['observed',*EST]]).all().all()
    assert not f.duplicated(['date','station']).any()
    return f,days


def losses(f,local,change,columns=EST):
    names=['observed',*columns]
    table=f.groupby(['pixel','date','tile'],as_index=False)[names].mean()
    if change:
        y=table.groupby('pixel')
        adj=y.date.diff()==pd.Timedelta(days=1)
        table[names]=y[names].diff()
        table=table.loc[adj].copy()
    keys=['date','tile'] if local else ['date']
    keep=table.groupby(keys).pixel.transform('size')>=(2 if local else 3)
    table=table.loc[keep].copy()
    # Daily spatial loss is the variance of the residual (population denominator).
    err=table[columns].sub(table.observed,axis=0)
    err[keys]=table[keys]
    daily=err.groupby(keys)[columns].var(ddof=0)
    return daily.groupby('date').mean(),dict(days=table.date.nunique(),pixels=table.pixel.nunique(),
                areas=table.tile.nunique(),units=len(daily),pixel_days=len(table))


def scores(site,scope,v):
    for k,ref in PAIRS:
        a,b=v[:,EST.index(k)],v[:,EST.index(ref)]
        s=1-a/b
        lo,hi=np.quantile(s[1:],[.025,.975])
        yield dict(site=site,scope=scope,method=k,reference=ref,rmse=np.sqrt(a[0]),
                   ref_rmse=np.sqrt(b[0]),skill=s[0],lo=lo,hi=hi)


def temporal(f,site):
    out=[]
    for name in EST:
        rows=[]
        for _,p in f.groupby('station'):
            if len(p)<30:continue
            x,y=p[name].values,p.observed.values
            rows.append((np.sqrt(((x-y)**2).mean()),np.std(x-y),np.corrcoef(x,y)[0,1]))
        a=np.array(rows)
        if name=='coarse':ref=a
        rmse,ub,r=np.median(a,axis=0)
        out.append(dict(site=site,method=name,stations=len(a),pairs=len(f),rmse=rmse,ubrmse=ub,r=r,
                improved_rmse=int((a[:,0]<ref[:,0]).sum()),improved_ubrmse=int((a[:,1]<ref[:,1]).sum()),
                improved_r=int((a[:,2]>ref[:,2]).sum())))
    return out


def save(table,name):
    pd.DataFrame(table).to_csv(OUT/(name+'.csv'),index=False,float_format='%.10g')


def main(base):
    support=[]
    results=[]
    time=[]
    sens=[]
    samples={}
    for site in SITES:
        f,dates=read(base,site)
        time.extend(temporal(f,site))
        draws_site=draws(dates)
        with np.load(base/(site+'_input.npz')) as z:
            n=len(dates)
            flag=z['flag'][-n:]
            rain=z['rain'][-n:].mean(1)
        is_tx=site=='Texas'
        for scope in ['parent','local','parent_change','local_change']:
            loss,info=losses(f,scope.startswith('local'),scope.endswith('change'))
            support.append(dict(site=site,scope=scope,stations=f.station.nunique(),pairs=len(f),**info))
            samples.setdefault(scope,{})[site]=resample(loss,dates,draws_site)
            loss.to_csv(base/(site+'_'+scope+'_private.csv'))
            if scope in ('parent','local'):
                for key,sub in [('after30',np.arange(n)>=30),('after90',np.arange(n)>=90),
                   ('native',flag==1),('gap',flag==2),('wet',rain>5),('dry',rain<=2),
                   ('after_fit',dates>pd.Timestamp('2022-05-31') if is_tx else np.ones(n,bool))]:
                    y=loss.loc[loss.index.isin(dates[sub])]
                    if len(y)==0:continue
                    for name in CORE[1:]:
                        sens.append(dict(site=site,scope=scope,sample=key,method=name,days=len(y),
                                 skill=1-y[name].mean()/y.coarse.mean()))
        print(site,len(f),len(dates),'days',flush=True)
    for scope,g in samples.items():
        for label,sites in [('Spain',['Spain_N','Spain_S']),('all',list(SITES))]:
            g[label]=np.mean([g[x] for x in sites],axis=0)
        for label,values in g.items():results.extend(scores(label,scope,values))
    stat=pd.DataFrame(results)
    out=stat[stat.reference=='coarse']
    prev=pd.read_csv(OUT.parent.parent/'wbm_vi'/'results'/'skill.csv')
    for site in SITES:
        a=prev[(prev.site==site)&(prev.method=='joint')].set_index('scope')
        b=out[(out.site==site)&(out.method=='old_joint')].set_index('scope')
        np.testing.assert_allclose(a.loc[b.index,'skill'],b.skill,atol=1.e-9)
    assert sum(x['pairs'] for x in support if x['scope']=='parent')==15604
    check=out.query("site=='all' and scope=='parent' and method=='land_rain'").skill.item()
    np.testing.assert_allclose(check,.02800318491,atol=1.e-7)
    save(support,'support')
    save(time,'temporal')
    save(sens,'subsets')
    save(out,'skill')
    save(stat[stat.reference!='coarse'],'paired')
    print(out.query("scope=='parent'").pivot(index='method',columns='site',values='skill').round(5).to_string())
    print(out[(out.site=='all')&out.method.isin(CORE)].pivot(
        index='method',columns='scope',values='skill').round(6).to_string())


if __name__=='__main__':
    main(Path(sys.argv[1]))
