"""Remote map generation with excluded-area calibration and delayed reference updates."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from drivers import SITES,TILES,folder,OUT
from model import METHODS,FIXED,RUNS,make_driver,calibrate,loop

FIELDS=('full','mean','nearby')
MEAN=[k for k,v in RUNS.items() if v[0]!='neighbors']
LOCAL=[k for k in RUNS if k not in MEAN]


def matches(base,site):
    f=pd.read_csv(folder(base.parent/'wbm_vi',site)/'matches_private.csv',
                  parse_dates=['date'],dtype={'station':str})
    f['pixel']=(36*f.i+f.j).astype(int)
    f['tile']=TILES[f.pixel]
    return f


def observe(f,dates,omit):
    x=f[f.tile!=omit].groupby(['date','pixel'])['observed'].mean().unstack('pixel').reindex(dates)
    pixels=x.columns.to_numpy(int)
    assert not (TILES[pixels]==omit).any()
    return pixels,x.to_numpy()


def training(base,omit):
    with np.load(base.parent/'wbm_vi'/'training_private.npz') as a:
        pix=a['pixels']
        use=TILES[pix]!=omit
        assert not (TILES[pix[use]]==omit).any()
        return pix[use],a['y'][:,use]


def fit(base,tx,omit):
    pix,y=training(base,omit)
    assert tx['date'][len(y)-1]==20211231
    p={}
    g=make_driver(tx,'full')
    for name in FIXED:
        if name=='earlier_rain' or name=='rain9' or name=='soil9':
            h=make_driver(tx,name)
        else:h=g
        p[name]=calibrate(h,pix,y,name)
    np.savez(base/f'training_{omit}_private.npz',**p)
    return p


def main(base):
    tx=dict(np.load(base/'Texas_input.npz'))
    prior=fit(base,tx,-1)
    print('Texas prior',prior['full'],flush=True)
    audits=[]
    checks=[]
    for site in SITES:
        d=tx if site=='Texas' else dict(np.load(base/(site+'_input.npz')))
        start=365 if site=='Texas' else 0
        dates=pd.to_datetime(d['date'][start:].astype(str))
        f=matches(base,site)
        assert dates[0]==f.date.min() and dates[-1]==f.date.max()
        pix=np.sort(f.pixel.unique())
        result={k:np.full((len(dates),len(pix)),np.nan) for k in METHODS}
        for k in FIELDS:
            result[k+'__decay']=np.full_like(result[k],np.nan)
            result[k+'__offset']=np.full_like(result[k],np.nan)
        assert len(result)==len(METHODS)+2*len(FIELDS)
        full_maps={}
        base_drivers={k:make_driver(d,k) for k in ['full','earlier_rain','rain9','soil9']}
        # Separate complete maps use the full Texas prior. Only excluded-area
        # samples enter Texas scores. No Spanish labels enter any fixed prior.
        for omit in [-1,*np.unique(TILES[pix])]:
            shared=omit==-1
            params=prior if shared or site!='Texas' else fit(base,tx,omit)
            if shared:
                names=FIXED+MEAN
            elif site=='Texas':
                names=METHODS
            else:names=LOCAL
            wh=TILES[pix]==omit
            neighbor=None if shared else observe(f,dates,omit)
            for name in names:
                g=base_drivers.get(name,base_drivers['full'])
                par=params.get(name,params['full'])
                a,steps,k,b=loop(g,par,start,RUNS.get(name),
                           neighbor if name in LOCAL else None,return_fields=name in FIELDS)
                if shared:
                    if name in ('full','mean','offset','no_rain','no_pet'):
                        full_maps[name]=a
                        if k is not None:
                            full_maps[name+'__decay']=k
                            full_maps[name+'__offset']=b
                    if site=='Texas':continue
                pick=np.ones(len(pix),bool) if shared else wh
                result[name][:,pick]=a[:,pix[pick]]
                if k is not None:
                    result[name+'__decay'][:,pick]=k[:,pix[pick]]
                    result[name+'__offset'][:,pick]=b[:,pix[pick]]
                for item in steps:audits.append(dict(site=site,method=name,**item))
                checks.append(dict(site=site,method=name,days=len(dates),
                             error=np.abs(a.mean(1)-g['m'][start:]).max(),
                             min_sm=a.min(),max_sm=a.max(),phi=g['phi'],
                             bounded=int(((a==0)|(a==g['phi'])).any(1).sum())))
            print('Simulated',site,'fold',omit,'methods',len(names),flush=True)
        assert all(np.isfinite(a).all() for a in result.values())
        for method in FIELDS:
            k0=d['k0'][start:,None]
            rate=result[method+'__decay']
            assert (rate>=k0/3.-1.e-12).all() and (rate<=3*k0+1.e-12).all()
        np.savez_compressed(base/(site+'_sample_private.npz'),pixels=pix,
                            date=d['date'][start:],**result)
        np.savez_compressed(base/(site+'_maps.npz'),date=d['date'][start:],
                            parent=d['m'][start:],**full_maps)
    log=pd.DataFrame(audits)
    log.to_csv(base/'update_private.csv',index=False)
    log.groupby(['site','method']).agg(blocks=('day','size'),**{k:(k,'mean') for k in log.columns[3:]}).reset_index().to_csv(
        OUT/'updates.csv',index=False,float_format='%.10g')
    summary=pd.DataFrame(checks).groupby(['site','method']).agg(folds=('days','size'),
            days=('days','max'),max_mean_error=('error','max'),minimum=('min_sm','min'),
            maximum=('max_sm','max'),porosity=('phi','max'),bounded_fold_days=('bounded','sum'))
    summary.reset_index().to_csv(OUT/'conservation.csv',index=False,float_format='%.10g')
    print('Finished',len(checks),'map sequences and',len(log),'updates',flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
