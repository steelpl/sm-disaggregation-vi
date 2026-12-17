"""Sample the original 9 km land constants and 0.1-degree daily rain at 1 km centres."""
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np
import pandas as pd
from pyproj import Transformer
from sites import OUT
from inputs import RES, corner
from prepare import SOIL, DATES

CELLS = {'TxSON':[(101,218)],'REMEDHUS':[(69,468),(70,468)]}


def inputs(base,resources,raw):
    path = next(resources.glob('SMAP_L4_SM_lmc_00000000T000000_Vv8011_001.h5'))
    inv = Transformer.from_crs(6933,4326,always_xy=True)
    rain_idx = {}
    fixed = {}
    with h5py.File(path) as h:
        group = h['Land-Model-Constants_Data']
        for network,cells in CELLS.items():
            for r,c in cells:
                name = f'r{r:03d}c{c:03d}'
                x,y = corner(r,c)
                i,j = np.indices((36,36))
                lon,lat = inv.transform(x+(j+.5)*RES,y-(i+.5)*RES)
                row,col = ((90-lat)*10).astype(int),((lon+180)*10).astype(int)
                rain_idx[name] = row,col
                values = []
                for k in ('mwrtm_clay','mwrtm_sand','clsm_poros','clsm_wp','cell_elevation'):
                    ds = group[k]
                    v = ds[(r-1)*4:r*4,(c-1)*4:c*4].astype(float)
                    assert np.all(v!=ds.attrs['_FillValue'])
                    values.append(v[i//9,j//9])
                fixed[name] = np.stack(values,-1)
                print(name,'native rain grid points',len(np.unique(row*3600+col)),'porosity range',
                      values[2].min(),values[2].max(),flush=True)
    days = DATES[:-1]
    def visit(day):
        file = raw/(day.strftime('%Y%j')+'.nc')
        with h5py.File(file) as h:
            assert int(h['time'][0]) == (day-pd.Timestamp('1900-01-01')).days
            assert h['precipitation'].attrs['units'] in (b'mm/d',b'mm/day',b'mm d-1')
            assert np.isclose(h['lat'][0],89.95) and np.isclose(h['lon'][0],-179.95)
            result = []
            for row,col in rain_idx.values():
                a,b = row.min(),col.min()
                rain = h['precipitation'][0,a:row.max()+1,b:col.max()+1]
                assert np.isfinite(rain).all() and rain.min()>=0
                result.append(rain[row-a,col-b])
            return np.stack(result)
    pages=[]
    for yr in range(2020,2025):
        cache=base/f'fine_rain_{yr}.npy'
        if not cache.exists():
            with ThreadPoolExecutor(4) as pool:
                cube=np.stack(list(pool.map(visit,days[days.year==yr])))
            np.save(cache,cube)
        pages.append(np.load(cache))
        print('fine rain',yr,pages[-1].shape,flush=True)
    rain=np.concatenate(pages)
    assert len(rain)==len(days)
    for i,(key,x) in enumerate(fixed.items()):
        np.savez_compressed(base/(key+'_aux.npz'),fixed=x, rain=rain[:,i])
    print('FINE INPUTS COMPLETE',flush=True)


if __name__=='__main__':
    inputs(*map(Path,sys.argv[1:]))
