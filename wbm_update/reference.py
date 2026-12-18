"""Exploratory sensitivity to importing a 9 km soil and terrain offset."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from drivers import SITES,TILES,OUT
from model import make_driver,loop,RUNS,aggregate
from experiment import matches,observe
from assessment import read,losses,draws,resample,save

# Same wetting coefficient in all rain runs. Only the specified terms change.
VARIANTS={'background':None,'background_rain':None,'background_k':None,
          'fixed':None,'mean':'mean','nearby':'nearby','nearby_b':'nearby_b',
          'nearby_k':'nearby_k','rain_update_b':'nearby_b','rain_mean_b':'mean_b'}


def offset(base,site):
    # Rebuild from the earlier regional transfer parameters, without station data.
    src=base.parent/'spatial_transfer'
    rc=SITES[site][1]
    region,year=('NA',2022) if site=='Texas' else ('EU',2023)
    x=np.load(src/(rc+'_aux.npz'))['fixed'].reshape(1296,5)
    beta=np.load(src/f'models_{year}.npz')[region+'_soil_elev']
    out=(x-x.mean(0))@beta
    np.testing.assert_allclose(out,aggregate(out),atol=1.e-10)
    # Check the static pattern using common land pixels on the archive's first day.
    with np.load(base.parent/'fine_recovery'/'maps'/rc/'maps.npz') as f:
        observed=(f['S9_D'][0]-f['D'][0]).ravel()
    keep=np.isfinite(observed)
    diff=observed[keep]-out[keep]
    assert np.ptp(diff)<1.e-6
    return out


def generate(base,site):
    d=dict(np.load(base/(site+'_input.npz')))
    g=make_driver(d,'full')
    g['reference']=offset(base,site)
    start=365 if site=='Texas' else 0
    dates=pd.to_datetime(d['date'][start:].astype(str))
    f=matches(base,site)
    pix=np.sort(f.pixel.unique())
    result={key:np.full((len(dates),len(pix)),np.nan) for key in VARIANTS}
    fields={}
    for tile in [-1,*np.unique(TILES[pix])]:
        idx=tile if site=='Texas' else -1
        with np.load(base/f'training_{idx}_private.npz') as fp:
            prior=fp['full']
        neighbor=None if tile==-1 else observe(f,dates,tile)
        for key,run in VARIANTS.items():
            local=run is not None and run.startswith('nearby')
            if (tile==-1 and local) or (tile!=-1 and not local and site!='Texas'):continue
            p=prior.copy()
            p[:6]=0.
            if key in ('background','background_rain','rain_update_b','rain_mean_b'):p[6:10]=0.
            if key in ('background','background_k'):p[10]=0.
            y,_,_,_=loop(g,p,start,RUNS.get(run),neighbor if local else None)
            if tile==-1:
                fields[key]=y
                if site=='Texas':continue
            wh=np.ones(len(pix),bool) if tile==-1 else TILES[pix]==tile
            result[key][:,wh]=y[:,pix[wh]]
    assert all(np.isfinite(a).all() for a in result.values())
    np.savez_compressed(base/(site+'_reference_maps.npz'),date=d['date'][start:],parent=g['m'][start:],**fields)
    np.savez_compressed(base/(site+'_reference_private.npz'),**result,pixels=pix)
    return pix,result


def main(base):
    groups={}
    for site in SITES:
        pix,z=generate(base,site)
        f,dates=read(base,site)
        i=dates.get_indexer(f.date)
        j=pd.Index(pix).get_indexer(f.pixel)
        assert min(i.min(),j.min())>=0
        keys=list(VARIANTS)
        f=f[['date','pixel','tile','observed','coarse','land_rain','full']].rename(columns={'full':'prior_model'})
        for key in keys:f[key]=z[key][i,j]
        w=draws(dates)
        for scope in ['parent','local','parent_change','local_change']:
            subset,_=losses(f,scope.startswith('local'),scope.endswith('change'),
                            ['coarse','land_rain','prior_model',*keys])
            groups.setdefault(scope,{})[site]=resample(subset,dates,w)
        print('Scored',site,flush=True)
    output=[]
    for scope,values in groups.items():
        values['all']=np.mean(list(values.values()),axis=0)
        values['without_south']=(values['Texas']+values['Spain_N'])/2
        for site,v in values.items():
            columns=list(subset)
            pairs=[(name,'coarse') for name in keys]
            pairs+=[('background_rain','background'),('fixed','background_rain'),('mean','fixed'),
                    ('nearby','fixed'),('nearby_b','fixed'),('nearby_k','fixed'),
                    ('rain_update_b','background_rain'),('rain_update_b','land_rain'),('rain_mean_b','background_rain'),
                    ('fixed','prior_model'),('background_rain','land_rain'),('fixed','land_rain')]
            for name,ref in pairs:
                x,y=v[:,columns.index(name)],v[:,columns.index(ref)]
                if min(y)<1.e-12:continue
                skill=1-x/y
                lo,hi=np.quantile(skill[1:],[.025,.975])
                output.append(dict(site=site,scope=scope,method=name,reference=ref,
                      rmse=np.sqrt(x[0]),ref_rmse=np.sqrt(y[0]),skill=skill[0],lo=lo,hi=hi))
    tab=pd.DataFrame(output)
    save(tab,'reference')
    print(tab.query("scope=='parent' and reference=='coarse'").pivot(
            index='method',columns='site',values='skill').round(5).to_string())


if __name__=='__main__':
    main(Path(sys.argv[1]))
