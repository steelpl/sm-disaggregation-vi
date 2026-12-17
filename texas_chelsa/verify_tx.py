"""Check source pixels, conservative maps and a second calculation of local MSE."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio as rio
from pyproj import Transformer
import h5py
from tx_inputs import RAIN_DATES, EVAL, OUT, TILE, X, Y, RES, load_rain
from fetch import url, CROP
from predict_tx import NEW, archive, response
from decay import chosen


def raw_checks(base,mswep_dir):
    # Compare the range reader against GDAL's own COG implementation on three days.
    dates=pd.to_datetime(['2020-11-30','2021-07-01','2022-09-03'])
    rain=load_rain(base)
    tx=Transformer.from_crs(6933,4326,always_xy=True)
    i,j=np.indices((36,36))
    x,y=tx.transform(X+(j+.5)*RES,Y-(i+.5)*RES)
    ii,jj=np.floor((90-y)*10).astype(int),np.floor((180+x)*10).astype(int)
    with rio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='35',GDAL_HTTP_MAX_RETRY='2',
                 GDAL_HTTP_MULTIRANGE='SERIAL',CPL_VSIL_CURL_CHUNK_SIZE='131072'):
        for d in dates:
            cached=np.load(base/'chelsa'/f'{d:%Y%m%d}.npz')
            with rio.open(url(d)) as src:
                np.testing.assert_array_equal(cached['raw'],src.read(1,window=CROP))
                np.testing.assert_allclose(cached['transform'],np.array(src.window_transform(CROP))[:6])
                assert cached['scale']==src.scales[0] and str(cached['date'])==src.tags()['datetime']
            if mswep_dir:
                with h5py.File(mswep_dir/f'{d:%Y%j}.nc') as ds:
                    assert int(ds['time'][0])==(d-pd.Timestamp('1900-01-01')).days
                    z=ds['precipitation'][0,ii.min():ii.max()+1,jj.min():jj.max()+1]
                    v=z[ii-ii.min(),jj-jj.min()]
                    np.testing.assert_array_equal(v.ravel(),rain['MSWEP_center'][RAIN_DATES.get_loc(d)])
            print('Native check',d.date(),flush=True)


def verify(base):
    raw,phi=archive(base)
    with np.load(base/'soil_1km.npz') as a:
        for key in NEW:
            with rio.open(base/'maps'/(key+'.tif')) as ds:
                assert ds.count==365 and ds.crs.to_epsg()==6933
                assert ds.transform.almost_equals(rio.transform.from_origin(X,Y,RES,RES))
                assert list(ds.descriptions)==list(EVAL.strftime('%Y-%m-%d'))
                x=ds.read()
                np.testing.assert_array_equal(x,a[key])
                np.testing.assert_allclose(x.mean((1,2),dtype=float),raw['coarse'],atol=5.e-8,rtol=0)
                assert np.min(x)>=0 and np.max(x)<=phi+1.e-7
    # Compute the selected soil estimates from 30 explicit lags on six dates.
    tau,beta=chosen('NA',2022)
    rain=load_rain(base)
    test=np.array([0,13,70,175,310,364])
    prev=pd.date_range('2021-01-01','2021-12-31')
    for k in ['P0','P1','P2','P3']:
        days=prev.append(EVAL[test])
        d=RAIN_DATES.get_indexer(days)
        p=rain[k]
        val=np.log1p(sum(p[d-l-1]*np.exp(-l/tau) for l in range(30)))
        a=val-val.mean(1,keepdims=True)
        np.testing.assert_allclose(beta*(a[len(prev):]-a[:len(prev)].mean(0)),
                                   response(p,EVAL,tau,beta)[test],atol=2.e-12,rtol=0)
    # An independent pairwise identity for both local scores on the observed support.
    g=pd.read_csv(base/'matches_private.csv.gz',parse_dates=['date'])
    cols=['observed','coarse','P0','P1','P2','P3']
    pix=g.groupby(['date','tile','i','j'])[cols].mean().reset_index()
    rows=[]
    for (day,tile),q in pix.groupby(['date','tile']):
        n=len(q)
        if n<2: continue
        index=(q.i*36+q.j).values
        assert np.all(TILE[index]==tile)
        iy=RAIN_DATES.get_loc(day-pd.Timedelta(days=1))
        weather=(rain['P1'][iy,index]-rain['P2'][iy,index])[:,None]
        v=q[cols].to_numpy()
        e=np.column_stack([v[:,1:]-v[:,0,None],weather,rain['P2'][iy,index]])
        i,j=np.triu_indices(n,k=1)
        rows.append([day,*(((e[i]-e[j])**2).sum(axis=0)/n**2)])
    m=pd.DataFrame(rows,columns=['date',*cols[1:],'rain_loss','ref_loss']).groupby('date').mean().mean()
    assert len(rows)==1232
    s=pd.read_csv(OUT/'soil_spatial.csv')
    ss=s[(s.scale=='within9')&(s.subset=='all')].set_index('method')
    names=cols[1:]
    np.testing.assert_allclose(np.sqrt(m[names]),ss.loc[names,'rmse'],atol=1.e-10,rtol=0)
    r=pd.read_csv(OUT/'rain_sensitivity.csv')
    np.testing.assert_allclose(1-m.rain_loss/m.ref_loss,r.loc[r.domain=='station_pixels_00','skill'],atol=1.e-10)
    for path in OUT.glob('*.csv'):
        cols=path.read_text().splitlines()[0].split(',')
        assert set(cols).isdisjoint({'station','lat','lon','i','j','observed','target_utc'})
    print('Verified 9 full map stacks, explicit lags and',len(rows),'station area-days')


if __name__=='__main__':
    base=Path(sys.argv[1])
    verify(base)
    if '--raw' in sys.argv:
        k=sys.argv.index('--raw')
        raw_checks(base,Path(sys.argv[k+1]) if len(sys.argv)>k+1 else None)
