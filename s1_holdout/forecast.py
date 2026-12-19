"""Freeze all radar and soil predictions without opening the ISMN series."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys,json
import numpy as np
import pandas as pd
import rasterio as rio

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0,str(HERE.parent/'s1_order'))
from maps import power, median, percentile
sys.path.insert(0,str(HERE.parent/'s1_response'))
from response import TILE, phases, aggregate, features
sys.path.insert(0,str(HERE.parent/'simple_offsets'))
from predict import transform, field
from retention import NAME, check


def grid_soil(b,sites):
    target = b/'soil_private.npz'
    if not target.exists():
        maps = {}
        with rio.open(check(b.parent/'simple_offsets'/NAME)) as d:
            assert d.tags()['Mapped_units']=='10-3cm3cm-3'
            for s in sites.itertuples():
                v,mask = field(d,s.cell)
                maps[str(s.cell)] = np.where(mask,v,np.nan)
        np.savez_compressed(target,**maps)
    with np.load(target) as z:
        return dict(z)


def weather(b):
    rain = {}
    for year in range(2021,2025):
        with np.load(b/f'hourly_{year}.npz') as z:
            rain[year] = z['cells'],pd.DatetimeIndex(z['hours']),z['precip'].astype(float)
    return rain


def rainfall(rain,c,dates):
    a,d = [np.full((len(dates),16),np.nan) for _ in range(2)]
    for yr in dates.year.unique():
        cells,hours,x = rain[yr]
        col, = np.flatnonzero(cells==c)
        index = np.flatnonzero(dates.year==yr)
        end = hours.get_indexer(dates[index].floor('h'))+1
        assert end.min()>=144 and (hours[end-1]<=dates[index]).all()
        v = x[:,col]
        a[index] = np.stack([v[t-48:t].sum(0) for t in end])
        d[index] = np.stack([v[t-144:t-48].sum(0) for t in end])
    return a,d


def export(b,c,year,data):
    with rio.open(b/'maps'/f'{c}_{year}.tif','w',driver='GTiff',height=36,width=36,
                  count=2,dtype='float32',nodata=-9999.,compress='deflate',predictor=3,
                  crs='EPSG:6933',transform=transform(c)) as out:
        for i,v in enumerate([data,percentile(data)],1):
            out.write(np.where(np.isfinite(v),v,-9999.).reshape(36,36).astype('f4'),i)
        out.descriptions = ('Drying minus dry median VV (dB)','Percentile within nominal 9 km tile')
        out.update_tags(first_summer=year-3,last_summer=year-1,target=year,
                        interpretation='Higher values assumed wetter. No volumetric calibration.')


def build(b,s,plans,objects,rain,soil):
    c = s.cell
    raw = {}
    rows = []
    for yr in (2025,2024):
        passes = plans[str(yr)]
        if not passes:
            raise ValueError('No eligible orbit')
        central = [objects[p[0]][0] for p in passes]
        dates = pd.DatetimeIndex([pd.Timestamp(v['when']).tz_convert(None) for v in central])
        assert dates.normalize().is_unique and dates.is_monotonic_increasing
        assert dates.month.isin([6,7,8,9]).all()
        assert set(dates.year)==set(range(yr-3,yr))
        assert len(set((v['track'],v['direction']) for v in central))==1
        returns = []
        for group in passes:
            for name in group:
                if name not in raw:
                    raw[name] = power(b,objects[name],c)
            z = raw[group[0]].copy()
            for k in group[1:]:
                fill = ~np.isfinite(z)
                z[fill] = raw[k][fill]
            returns.append(z)
        db = np.stack(returns)
        base = np.stack([median(db[dates.year==t]) for t in range(yr-3,yr)]).mean(0)
        recent,early = rainfall(rain,c,dates)
        available = np.isfinite(recent+early)
        state = phases(recent,early,5) & available[None,:,:]
        med,n = aggregate(db,state[:,:,TILE],minimum=2)
        scores = features(med)
        md = scores['retained']
        assert np.array_equal(np.isfinite(md),(n[1]>=2)&(n[2]>=2))
        export(b,c,yr,md)
        np.savez_compressed(b/'maps'/f'{c}_{yr}.npz',dates=dates.to_numpy(),db=db,levels=med,
                            states=state,counts=n,recent=recent,early=early,vv=base,soil=soil,**scores)
        rows.append(dict(site=s.site,target=yr,passes=len(dates),direction=central[0]['direction'],
                         first=dates.min().strftime('%Y-%m-%d'),last=dates.max().strftime('%Y-%m-%d'),
                         missing_tile_passes=(~available).sum(),valid_md=np.isfinite(md).sum(),
                         valid_combined=np.isfinite(scores['response']).sum(),
                         valid_vv=np.isfinite(base).sum(),valid_soil=np.isfinite(soil).sum()))
    return rows


def main(b,soil_only=False):
    (b/'maps').mkdir(exist_ok=True)
    sites = pd.read_csv(b/'sites_private.csv').drop_duplicates('cell')
    soil = grid_soil(b,sites)
    print('SoilGrids',len(soil),flush=True)
    if soil_only:
        return
    plans = json.loads((b/'windows_private.json').read_text())
    objects = {x['id']:(x,c) for x,c in json.loads((b/'queue_private.json').read_text())}
    rain = weather(b)
    def task(s):
        return build(b,s,plans[str(s.cell)],objects,rain,soil[str(s.cell)])
    rows = []
    with ThreadPoolExecutor(5) as pool:
        for r in pool.map(task,sites.itertuples()):
            rows.extend(r)
            print('parent',len(rows)//2,flush=True)
    z = pd.DataFrame(rows)
    z.to_csv(OUT/'coverage.csv',index=False)
    print(z.groupby('target')[['passes','valid_md','valid_combined']].sum().to_string())


if __name__=='__main__':
    main(Path(sys.argv[1]),'--soil-only' in sys.argv)
