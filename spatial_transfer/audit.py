"""Cross-check the three test samples and the fold boundaries."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import rasterio

from models import data, DATES, YMD, SITES, NEW, REGIONS, OUT, centered, model, predict_parts, constrain
from regional import METHODS


def table(name):
    return pd.read_csv(OUT/(name+'.csv'),keep_default_na=False)


def audit(base):
    d=data(base)
    inv=d['table']
    idx=d['rr']*964+d['cc']
    assert np.unique(idx).size==idx.size
    assert len(inv)-len(SITES)==2949
    for year in range(2020,2025):
        n=d['valid'][:,DATES.year==year].sum(1)
        assert np.array_equal(n,inv['n'+str(year)]) and n.min()>=60
    geo=table('regional_scores')
    background=pd.read_csv(base/'metrics_by_block.csv.gz',keep_default_na=False)
    primary=background[background.subset=='both']
    assert primary.block.nunique()==2949
    assert not primary.block.isin(SITES).any()
    assert set(primary.method)==set(METHODS)
    for k,g in primary.groupby('method'):
        ref=geo[(geo.method==k)&(geo.subset=='both')&(geo.scope=='REGION_MEAN')].iloc[0]
        assert len(g)==2949 and g.days.sum()==ref.days==714156
        np.testing.assert_allclose(g.fixed+g.variable,g.mse,atol=2e-13)
        by_region=g.groupby('region').mse.mean()
        assert len(by_region)==6
        assert abs(np.sqrt(by_region.mean())-ref.rmse)<1.e-9
    for yr in [2022,2023]:
        co=table(f'coefficients_{yr}')
        assert (co.nearest_km>=500).all()
    # Independent direct-sum check of the three rain windows on a block per stratum.
    for region in REGIONS:
        i=inv.index[(inv.region==region)&(~inv.name.isin(SITES))][0]
        dates=np.flatnonzero(d['valid'][i]&(DATES.year>=2023))
        m=model(base,region,2023)
        z=predict_parts(m,d['fixed'][i],d['rain'][i],dates)
        p=d['rain'][i].astype(float)
        t=np.arange(7,len(DATES))
        chart=np.stack([centered(np.log1p(sum(p[t-k] for k in lags)))
            for lags in [[1],[2,3],[4,5,6,7]]],axis=-1)
        chart-=chart[DATES.year[7:]<2023].mean(0)
        np.testing.assert_allclose(chart[dates-7]@m['rain'],z['rain'],atol=1.e-10,rtol=0)
        # Contrast RMSE equals absolute field RMSE when the mean is conserved.
        y=d['sm'][i,dates]
        mean=y.mean(1)
        pred=constrain(z['static']+z['rain'],mean,d['phi'][i])+mean[:,None]
        row=primary[(primary.block==inv.name.iloc[i])&(primary.method=='static_rain')].iloc[0]
        assert abs(row.mse-np.mean((pred-y)**2))<1.e-11
    scores=table('hls_scores')
    for b in NEW:
        i=list(SITES).index(b)
        with np.load(base/(b+'_contrasts.npz')) as f:
            dates=np.flatnonzero((DATES.year>=2023)&d['valid'][i])
            assert np.array_equal(YMD[dates],f['ymd'])
            y=d['sm'][i,dates]
            np.testing.assert_allclose(f['parent'],y.mean(1),atol=1.e-12,rtol=0)
            for k in set(f.files)-{'ymd','parent'}:
                x=f[k]
                np.testing.assert_allclose(x.mean(1),0.,atol=1.e-11,rtol=0)
                for yr in (['2024'] if k=='original' else ['2023','2024','both']):
                    use=np.ones(len(y),bool) if yr=='both' else DATES.year[dates]==int(yr)
                    pred=(x if k=='original' else x[use])+f['parent'][use,None]
                    m=scores[(scores.site==b)&(scores.method==k)&(scores.period==yr)].iloc[0]
                    assert abs(np.mean((pred-y[use])**2)-m.mse)<1.e-11
    assert len(table('acquisitions'))==480 and len(table('early_acquisitions'))==48
    assert len(list((base/'optical'/'hls').glob('*.tif')))==1056
    files=list((base/'maps_1km').glob('*/*.tif'))
    assert len(files)==18
    for file in files:
        with rasterio.open(file) as f:
            assert f.crs.to_epsg()==6933 and f.width==f.height==36 and f.count in (365,366)
    fine=table('ismn_spatial')
    for row in table('ismn_summary').itertuples():
        g=fine[(fine.method==row.method)&(fine.subset==row.subset)]
        assert len(g)==3 and g.days.sum()==row.days
        assert abs(np.sqrt((g.spatial_rmse**2).mean())-row.rmse)<1.e-8
    print('PASS. Disjoint supports, native counts, 500 km buffer, lag windows, spatial scores,')
    print('HLS predictions, 1 km GeoTIFFs and matched station metrics verified.')


if __name__=='__main__':
    audit(Path(sys.argv[1]))
