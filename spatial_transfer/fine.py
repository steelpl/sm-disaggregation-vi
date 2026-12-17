"""Independent 1 km transfer audit on the original ISMN matches."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat

from models import data, slope, model, DATES, centered, constrain, rain_features, fixed_contrasts
from sites import OUT, HERE
from fine_inputs import CELLS
import validate as old

METHODS = ('coarse','fine','single','soil_elev','rain','fixed_rain','single_rain','combined')


def check(base,network,rc,beta,m,year):
    r,c = rc
    name = f'r{r:03d}c{c:03d}'
    folder = base.parent/'pilot_1km'/network/name
    p = loadmat(folder/'daily_1km.mat',simplify_cells=True)
    phi = loadmat(folder/'coarse.mat',simplify_cells=True)['phi']
    v = loadmat(folder/'vi.mat',simplify_cells=True)
    dates = pd.to_datetime(p['dates'].astype(str),format='%Y%m%d')
    assert np.array_equal(p['dates'],v['dates'][-len(dates):])
    ix = DATES.get_indexer(dates)
    assert (ix>=7).all()
    land = p['land'].astype(bool)
    valid = p['source']>0
    parent = p['coarse'][valid]
    assert np.isfinite(parent).all()
    h = centered(v['vi'][land][:,-len(dates):].T[valid].astype(float))*beta
    aux = np.load(base/(name+'_aux.npz'))
    static = fixed_contrasts(aux['fixed'][land]) @ m['soil_elev']
    weather = rain_features(aux['rain'][:,land])
    weather -= weather[7:int((DATES.year<year).sum())].mean(0)
    precip = weather[ix[valid]] @ m['rain']
    preds = dict(single=h,soil_elev=static,rain=precip,fixed_rain=static+precip,
                 single_rain=h+precip,combined=h+precip+static)
    archive = base/'maps_1km'/name
    archive.mkdir(exist_ok=True,parents=True)
    fields = {}
    for k,x in preds.items():
        maps = constrain(x,parent,phi)+parent[:,None]
        full = np.full((len(dates),36,36),np.nan,dtype='f4')
        packed = np.full((len(dates),land.sum()),np.nan,dtype='f4')
        packed[valid]=maps
        full[:,land]=packed
        np.testing.assert_allclose(full[valid][:,land].mean(1,dtype=float),parent,atol=5.e-8,rtol=0)
        old.geotiff(archive/(k+'.tif'),dict(fine=full.transpose(1,2,0),source=p['source'],
                    x0=p['x0'],y0=p['y0']),dates)
        fields[k]=full
    # No station file is opened until estimates have been saved.
    pairs = pd.read_csv(folder/'matches_private.csv',parse_dates=['date'])
    t = dates.get_indexer(pairs.date)
    assert (t>=0).all() and valid[t].all()
    i,j = pairs.i.to_numpy(),pairs.j.to_numpy()
    np.testing.assert_allclose(pairs.coarse,p['coarse'][t],atol=1.e-12,rtol=0)
    np.testing.assert_allclose(pairs.fine,p['fine'][i,j,t],atol=1.e-7,rtol=0)
    for k,full in fields.items():
        pairs[k] = full[t,i,j].astype(float)
    assert np.isfinite(pairs[list(METHODS)].to_numpy()).all()
    return pairs


def audit(base):
    beta = slope(base,data(base),['SA21'],2021)
    print('2021 single-slope calibration',beta,flush=True)
    pd.DataFrame([dict(donor='SA21',coefficient=beta)]).to_csv(OUT/'fine_slope.csv',index=False)
    pairs=[]
    for network,cells in CELLS.items():
        region,year = ('NA',2022) if network=='TxSON' else ('EU',2023)
        m = model(base,region,year)
        for rc in cells:
            pairs.append(check(base,network,rc,beta,m,year))
    all_pairs = pd.concat(pairs,ignore_index=True)
    assert len(all_pairs)==15604
    all_pairs.to_csv(base/'fine_matches_private.csv.gz',index=False)
    # Reuse the exact station and spatial metrics from the first 1 km pilot.
    old.METHODS = METHODS
    station = pd.concat([old.temporal(q) for _,q in all_pairs.groupby('network')],ignore_index=True)
    temporal = old.summarize(station)
    # Avoid classifying GeoTIFF precision differences as improvements.
    for i,r in temporal.iterrows():
        q = station[(station.network==r.network)&(station.subset==r.subset)]
        compare = q[q.method==r.method].set_index('station')
        ref = q[q.method=='coarse'].set_index('station')
        for key in ['ubrmse','rmse','r']:
            delta = compare[key] - ref[key]
            temporal.at[i,'better_'+key] = ((delta>1.e-8) if key=='r' else (delta < -1.e-8)).sum()
    daily,spatial = old.spatial(all_pairs)
    daily.to_csv(base/'fine_spatial_private.csv.gz',index=False)
    station.to_csv(base/'fine_station_private.csv.gz',index=False)
    for key,frame,idx,cols in [
        ('temporal',temporal,['network','subset','method'],['stations','pairs','median_ubrmse','median_rmse']),
        ('spatial',spatial,['network','parent','subset','method'],['days','spatial_rmse','spatial_skill'])]:
        prev = pd.read_csv(HERE.parent/'pilot'/'results'/(key+'.csv'))
        prev = prev[prev.method.isin(['coarse','fine'])].set_index(idx)
        np.testing.assert_allclose(frame.set_index(idx).loc[prev.index,cols],prev[cols],rtol=1.e-6,atol=1.e-8)
        frame.to_csv(OUT/('ismn_'+key+'.csv'),index=False,float_format='%.10g')
    print(temporal[temporal.subset=='all'][['network','method','stations','pairs','median_ubrmse',
             'better_ubrmse','median_rmse','median_r']].round(6).to_string(index=False))
    print(spatial[spatial.subset=='all'].pivot(index='parent',columns='method',values='spatial_skill').round(5))


if __name__=='__main__':
    audit(Path(sys.argv[1]))
