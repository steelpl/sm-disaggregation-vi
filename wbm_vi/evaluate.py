"""Test spatial contrasts, daily changes and temporal errors on matched ISMN dates."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from inputs import folder,OUT,SITES,TILES
from simulate import MODELS

EST=['coarse','fine','proportional',*MODELS]
TAGS=['Texas','Spain_N','Spain_S','Texas_repeat']
PAIRS=[(m,'coarse') for m in EST[1:]]+[
    ('joint',m) for m in ('fine','proportional','bias','rate','last','smooth','open',
                          'reset','joint_no_k','joint_no_b','constant')]+[('smooth','last')]
SEED=20261218


def frame(base,key):
    site=key.split('_repeat')[0]
    f=pd.read_csv(folder(base,site)/'matches_private.csv',parse_dates=['date'],dtype={'station':str})
    with np.load(base/(site+'_maps.npz')) as z:
        dates=pd.to_datetime(z['date'].astype(str))
        day=dates.get_indexer(f.date)
        assert day.min()>=0
        np.testing.assert_allclose(z['parent'][day],f.coarse,atol=1.e-8)
    pixel=(36*f.i+f.j).to_numpy(int)
    f['pixel']=pixel
    f['tile']=TILES[pixel]
    src='heldout_private' if key=='Texas' else site+'_maps'
    with np.load(base/(src+'.npz')) as z:
        for k in MODELS:f[k]=z[k][day,pixel]
    assert np.isfinite(f[['observed',*EST]].values).all()
    assert not f.duplicated(['station','date']).any()
    return f,dates


def time_scores(f,site):
    out=[]
    for key in EST:
        rows=[]
        for _,d in f.groupby('station'):
            if len(d)<30:continue
            x=d[key].to_numpy()
            y=d.observed.to_numpy()
            rows.append([np.sqrt(np.mean((x-y)**2)),np.std(x-y),np.corrcoef(x,y)[0,1]])
        a=np.array(rows)
        if key=='coarse':ref=a
        rmse,ub,r=np.median(a,axis=0)
        out.append(dict(site=site,method=key,stations=len(a),pairs=len(f),median_rmse=rmse,
                median_ubrmse=ub,median_r=r,lower_rmse=int(np.sum(a[:,0]<ref[:,0])),
                lower_ubrmse=int(np.sum(a[:,1]<ref[:,1])),higher_r=int(np.sum(a[:,2]>ref[:,2]))))
    return out


def spatial(f,local=False,change=False):
    names=['observed',*EST]
    y=f.groupby(['date','pixel','tile'],as_index=False)[names].mean().sort_values(['pixel','date'])
    if change:
        keep=y.groupby('pixel').date.diff()==pd.Timedelta(days=1)
        y[names]=y.groupby('pixel')[names].diff()
        y=y[keep].copy()
    keys=['date','tile'] if local else ['date']
    y=y[y.groupby(keys).pixel.transform('size')>=(2 if local else 3)].copy()
    v=y[names]-y.groupby(keys)[names].transform('mean')
    e=v[EST].sub(v.observed,axis=0)**2
    e[keys]=y[keys]
    loss=e.groupby(keys).mean().groupby('date').mean()
    return loss,dict(days=len(loss),pixels=y.pixel.nunique(),pixel_days=len(y),
                     tiles=y.tile.nunique(),units=y.groupby(keys).ngroups)


def draws(dates):
    n=len(dates)
    rng=np.random.default_rng(SEED+dates[0].year)
    start=rng.integers(n,size=(5000,(n+29)//30))
    index=((start[:,:,None]+np.arange(30))%n).reshape(5000,-1)[:,:n]
    return np.array([np.bincount(row,minlength=n) for row in index],dtype=float)


def resample(loss,dates,w):
    z=loss.reindex(dates)
    weight=w[:,z['coarse'].notna().values]
    weight/=weight.sum(1,keepdims=True)
    return np.vstack([loss.mean().values,weight@loss.values])


def summarize(v,site,scope):
    out=[]
    for method,reference in PAIRS:
        a=v[:,EST.index(method)]
        b=v[:,EST.index(reference)]
        skill=1-a/b
        lo,hi=np.quantile(skill[1:],[.025,.975])
        out.append(dict(site=site,scope=scope,method=method,reference=reference,rmse=np.sqrt(a[0]),
                    ref_rmse=np.sqrt(b[0]),skill=skill[0],lo=lo,hi=hi))
    return out


def main(base):
    times=[]
    support=[]
    results=[]
    groups={}
    flag=[]
    for key in TAGS:
        f,dates=frame(base,key)
        times.extend(time_scores(f,key))
        w=draws(dates)
        for scope in ['parent','local','parent_change','local_change']:
            loss,info=spatial(f,scope.startswith('local'),scope.endswith('change'))
            support.append(dict(site=key,scope=scope,**info))
            v=resample(loss,dates,w)
            groups.setdefault(scope,{})[key]=v
            results.extend(summarize(v,key,scope))
            if scope in ('parent','local'):
                for val,d in f.groupby('flag'):
                    part=loss.loc[loss.index.isin(d.date.unique())]
                    for model in ['fine','joint','last','smooth','open','bias','rate']:
                        flag.append(dict(site=key,scope=scope,flag=val,method=model,days=len(part),
                           skill=1-part[model].mean()/part.coarse.mean()))
        print(key,len(f),f.station.nunique(),f.pixel.nunique(),flush=True)
    for scope,g in groups.items():
        for name,keys in [('Spain',TAGS[1:3]),('three_parents',TAGS[:3])]:
            v=np.mean([g[k] for k in keys],axis=0)
            results.extend(summarize(v,name,scope))
    def save(rows,fn):
        pd.DataFrame(rows).to_csv(OUT/(fn+'.csv'),index=False,float_format='%.10g')
    stat=pd.DataFrame(results)
    save(stat[stat.reference=='coarse'],'skill')
    save(stat[stat.reference!='coarse'],'paired')
    save(times,'temporal')
    save(support,'support')
    save(flag,'by_source')
    print(stat.query("site=='three_parents' and reference=='coarse'").pivot(
        index='method',columns='scope',values='skill').round(5).to_string())
    print(stat.query("scope=='parent' and method=='joint' and reference=='coarse'").round(5).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
