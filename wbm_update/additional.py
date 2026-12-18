"""Check the fixed-rate background model in another year and with frozen offsets."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from drivers import SITES,TILES,OUT,centre,features,folder
from reference import offset
from model import loop,make_driver,RUNS
from assessment import losses,draws,resample,save
from experiment import observe,matches

COLUMNS=['coarse','base','once','rolling']
PAIR=[('base','coarse'),('once','coarse'),('rolling','coarse'),('rolling','base'),('rolling','once')]


def spanish(base,site,year):
    p=folder(base.parent/'wbm_vi',site)
    c=loadmat(p/'coarse.mat',simplify_cells=True)
    dates=pd.date_range(f'{year}-01-01',f'{year}-12-31')
    code=dates.strftime('%Y%m%d').astype(int)
    t=pd.Index(c['ymd']).get_indexer(code)
    assert t.min()>=0 and np.isin(c['flag'][t],[1,2]).all()
    assert (c['seconds'][t]<43200).all()
    src=base.parent/'brf36'
    inv=pd.read_csv(p.parent/'inventory_private.csv',dtype={'station':str})
    sensors=pd.read_csv(src/'inventory_private.csv')
    ids={Path(v).name:k for k,v in sensors[sensors.network=='REMEDHUS'].path.items()}
    rows=[]
    daily=(dates-pd.Timestamp('2020-01-01')).days.values
    hours=24*daily+c['seconds'][t]/3600
    lo,hi=hours.astype(int),np.ceil(hours).astype(int)
    for s in inv[(inv.row==c['row'])&(inv.col==c['col'])].itertuples():
        if s.file not in ids:continue
        with np.load(src/'hours'/('%05d.npz'%ids[s.file])) as f:
            assert Path(str(f['path'])).name==s.file
            v=np.full(24*1827,np.nan)
            v[f['ix']]=f['values']
            ref=v[lo]+(hours-lo)*(v[hi]-v[lo])
        pixel=int(36*s.i+s.j)
        rows.append(pd.DataFrame(dict(date=dates,pixel=pixel,tile=TILES[pixel],station=s.station,
                                  observed=ref,coarse=c['sm'][t])).dropna())
    frame=pd.concat(rows,ignore_index=True)
    if year==2024:
        orig=matches(base,site)
        keys=['station','pixel','date']
        check=orig.merge(frame,on=keys,validate='one_to_one')
        assert len(orig)==len(frame)==len(check)
        np.testing.assert_allclose(check.observed_x,check.observed_y,atol=2.e-8,rtol=0)
        return orig,dict(np.load(base/(site+'_input.npz')))
    assert year==2023
    vi=loadmat(p/'vi.mat',simplify_cells=True)
    x,_=features(vi,dates)
    rc=SITES[site][1]
    a=np.load(base.parent/'fine_recovery'/(rc+'_land.npz'))
    soils=[centre(a[key].ravel().astype(float))/scale for key,scale in
                 [('clay',.05),('sand',.08),('bdod',.05),('elevation',60.),('relief',10.)]]
    z=centre(np.clip(np.column_stack([x[0,:,0],*soils]),-3,3).T).T
    w=np.load(src/'physics_private.npz')
    col=np.flatnonzero(w['cells']==int(c['row'])*1000+int(c['col'])).item()
    w=w['wbm'][daily,col].astype(float)
    g=np.load(base.parent/'fine_recovery'/('pti_'+rc+'.npz'))
    idx=pd.Index(g['end']).get_indexer(code)
    assert idx.min()>=0 and np.isfinite(w).all()
    # No local rate term or ET0 is needed in this fixed-rate check.
    return frame,dict(date=code.values,m=c['sm'][t],flag=c['flag'][t],phi=c['phi'],
                 k0=np.maximum(0.,-np.diff(np.log(w),prepend=np.log(w[0]))),w=w,z=z,
                 x=np.zeros((len(t),1296,4)),rain=g['rain'][idx].reshape(len(t),1296).astype(float))


def calculate(base,site,year):
    if site=='Texas':
        f=matches(base,site)
        d=dict(np.load(base/'Texas_input.npz'))
        start=365
    else:
        f,d=spanish(base,site,year)
        start=0
    dates=pd.to_datetime(d['date'][start:].astype(str))
    g=make_driver(d,'full')
    g['reference']=offset(base,site)
    f=f.reset_index(drop=True)
    for tile,part in f.groupby('tile'):
        prior=tile if site=='Texas' else -1
        p=np.load(base/f'training_{prior}_private.npz')['full']
        p[:10]=0.
        neigh=observe(f,dates,tile)
        t=dates.get_indexer(part.date)
        assert t.min()>=0
        for key in COLUMNS[1:]:
            config=RUNS['nearby_b'] if key!='base' else None
            grid,audit,_,_=loop(g,p,start,config,neigh if config else None,first_only=key=='once')
            if key=='once':assert len(audit)==1
            f.loc[part.index,key]=grid[t,part.pixel.values]
    assert np.isfinite(f[COLUMNS].values).all()
    if year!=2023:
        with np.load(base/(site+'_reference_private.npz')) as h:
            ij=pd.Index(h['pixels']).get_indexer(f.pixel)
            for key,name in [('rolling','rain_update_b'),('base','background_rain')]:
                np.testing.assert_allclose(f[key],h[name][dates.get_indexer(f.date),ij],atol=1.e-12)
    return f,dates


def main(base):
    groups={}
    summary=[]
    timing=[]
    for site,year in [('Spain_N',2023),('Spain_S',2023),('Spain_N',2024),('Spain_S',2024),('Texas',2022)]:
        f,dates=calculate(base,site,year)
        label=f'{site}_{year}'
        print(label,len(f),'pairs',f.pixel.nunique(),'pixels',flush=True)
        for key in COLUMNS:
            station=[]
            for _,z in f.groupby('station'):
                if len(z)<30:continue
                e=z[key].values-z.observed.values
                station.append((np.sqrt(np.mean(e*e)),e.std(),np.corrcoef(z[key],z.observed)[0,1]))
            v=np.asarray(station)
            if key=='coarse':ref=v
            rmse,ub,corr=np.median(v,axis=0)
            timing.append(dict(sample=label,method=key,stations=len(v),pairs=len(f),median_rmse=rmse,
                median_ubrmse=ub,median_r=corr,improved_rmse=(v[:,0]<ref[:,0]).sum(),
                improved_ubrmse=(v[:,1]<ref[:,1]).sum(),improved_r=(v[:,2]>ref[:,2]).sum()))
        for period,start in [('all',0),('after60',60)]:
            days=dates[start:]
            w=draws(days)
            for scope in ['parent','local','parent_change','local_change']:
                y,info=losses(f,scope.startswith('local'),scope.endswith('change'),COLUMNS)
                y=y.loc[y.index.isin(days)]
                groups.setdefault((period,scope),{})[label]=resample(y,days,w)
    for (period,scope),g in groups.items():
        for year in [2023,2024]:
            g['Spain_'+str(year)]=(g['Spain_N_'+str(year)]+g['Spain_S_'+str(year)])/2
        g['original']=(2*g['Spain_2024']+g['Texas_2022'])/3
        g['without_south']=(g['Spain_N_2024']+g['Texas_2022'])/2
        for label,v in g.items():
            for key,ref in PAIR:
                x,y=v[:,COLUMNS.index(key)],v[:,COLUMNS.index(ref)]
                skill=1-x/y
                lo,hi=np.quantile(skill[1:],[.025,.975])
                summary.append(dict(sample=label,period=period,scope=scope,method=key,reference=ref,
                       rmse=np.sqrt(x[0]),ref_rmse=np.sqrt(y[0]),skill=skill[0],lo=lo,hi=hi))
    save(summary,'additional')
    save(timing,'additional_temporal')
    tab=pd.DataFrame(summary)
    print(tab.query("period=='all' and scope=='parent' and method=='rolling'").pivot(
          index='sample',columns='reference',values='skill').round(5).to_string())


if __name__=='__main__':
    main(Path(sys.argv[1]))
