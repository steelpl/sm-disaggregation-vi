"""External daily inputs. Previous-day reference evapotranspiration is a temporal driver."""
from pathlib import Path
import hashlib
import sys
import time
import requests
import numpy as np
import pandas as pd
from scipy.io import loadmat

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
sys.path.insert(0,str(HERE.parent/'wbm_vi'))
from inputs import SITES,TILES,features,folder

URL='https://archive-api.open-meteo.com/v1/archive'
FIELD='et0_fao_evapotranspiration'


def demand(base,site,days,lat,lon):
    dates=days-pd.Timedelta(days=1)
    path=base/(site+'_et0.json')
    if not path.exists():
        query=dict(latitude=round(float(lat),5),longitude=round(float(lon),5),
                   start_date=str(dates[0].date()),end_date=str(dates[-1].date()),
                   daily=FIELD,timezone='GMT',elevation='nan',models='era5')
        for retry in range(4):
            try:
                response=requests.get(URL,params=query,timeout=70)
                response.raise_for_status()
                assert 'daily' in response.json()
                path.write_bytes(response.content)
                break
            except requests.RequestException:
                if retry==3:raise
                time.sleep(2**(retry+1))
    import json
    obj=json.loads(path.read_bytes())
    assert obj['daily_units'][FIELD]=='mm' and obj['utc_offset_seconds']==0
    assert abs(obj['latitude']-lat)<.18 and abs(obj['longitude']-lon)<.18
    np.testing.assert_array_equal(pd.to_datetime(obj['daily']['time']),dates)
    v=np.asarray(obj['daily'][FIELD],float)
    assert np.isfinite(v).all() and v.min()>=0 and v.max()<25
    return v,hashlib.sha256(v.astype('<f8').tobytes()).hexdigest()


def centre(z):
    return z-z.mean(-1,keepdims=True)


def build(base,prod):
    base.mkdir(exist_ok=True,parents=True)
    OUT.mkdir(exist_ok=True)
    src=base.parent/'fine_recovery'
    old=base.parent/'wbm_vi'
    meta=loadmat(prod/'grid.mat')
    rows=[]
    for site,(_,rc,_,_) in SITES.items():
        d=dict(np.load(old/(site+'_drivers.npz')))
        i,j=int(rc[1:4])-1,int(rc[5:])-1
        dates=pd.to_datetime(d['date'].astype(str))
        et,checksum=demand(base,site,dates,meta['lat'][i,j],meta['lon'][i,j])
        print(site,'ET0',len(et),et.min(),et.mean(),et.max(),flush=True)
        p=folder(old,site)
        vi=loadmat(p/'vi.mat',simplify_cells=True)
        # Recompute the archived causal smoother. The first 30 days have no
        # within-run 30-day difference and use a zero tendency.
        x,_=features(vi,dates)
        np.testing.assert_allclose(x,d['x'],atol=1.e-11)
        persistent=x[0,:,0]
        smoothed=x[:,:,0]+x[:,:,1]
        change=np.zeros_like(smoothed)
        change[30:]=smoothed[30:]-smoothed[:-30]
        # Atmospheric demand modulates greener and less green pixels differently.
        dynamic=np.stack([smoothed,x[:,:,2],change,smoothed*((et-4.)/3.)[:,None]],axis=-1)
        land=np.load(src/(rc+'_land.npz'))
        soil=[centre(land[name].reshape(-1).astype(float))/scale for name,scale in
              [('clay',.05),('sand',.08),('bdod',.05),('elevation',60.),('relief',10.)]]
        static=np.column_stack([persistent,*soil])
        static=centre(np.clip(static,-3,3).T).T
        if site=='Texas':
            storm=np.load(base.parent/'texas_drydown'/'mrms11.npz')
            rain=storm['rain']
            np.testing.assert_array_equal(storm['date'],d['date'])
            early=np.load(src/'mrms.npz')
            lag=pd.Index(early['end']).get_indexer(d['date'])
            assert lag.min()>=0
            alt=early['rain'][lag]
        else:
            storm=np.load(src/('pti_'+rc+'.npz'))
            idx=pd.Index(storm['end']).get_indexer(d['date'])
            assert idx.min()>=1
            rain=storm['rain'][idx]
            alt=storm['rain'][idx-1]
        rain=rain.reshape(len(dates),1296).astype(float)
        alt=alt.reshape(rain.shape).astype(float)
        assert min(rain.min(),alt.min())>=0
        for z in [static,dynamic,rain,alt]:assert np.isfinite(z).all()
        loss=np.maximum(0.,-np.diff(np.log(d['w']),prepend=np.log(d['w'][0])))
        np.savez_compressed(base/(site+'_input.npz'),z=static,x=dynamic,rain=rain,alt=alt,
                  date=d['date'],w=d['w'],m=d['m'],flag=d['flag'],phi=d['phi'],k0=loss,et=et)
        rows.append(dict(site=site,start=d['date'][0],end=d['date'][-1],days=len(et),
                   mean_et0=et.mean(),min_et0=et.min(),max_et0=et.max(),
                   mean_rain=rain.mean(),wet_days=int((rain.mean(1)>5).sum()),
                   drying_days=int((loss>0).sum()),et0_value_sha256=checksum))
    pd.DataFrame(rows).to_csv(OUT/'inputs.csv',index=False,float_format='%.10g')


if __name__=='__main__':
    build(Path(sys.argv[1]),Path(sys.argv[2]))
