"""Crop each archived CONUS GRIB once for all sites and verify the Texas overlap."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import gzip
import os
import sys
import time

import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio as rio
from rasterio.warp import reproject, Resampling

from archive import ENDS, paths, save
from screen import DX, corner, TEXAS

RES = DX/36
BACK = Transformer.from_crs(6933,4326,always_xy=True)


@lru_cache(maxsize=None)
def geometry(cell, transform):
    x,y = corner(cell)
    dst = rio.transform.from_origin(x,y,RES,RES)
    west,north = BACK.transform(x,y)
    east,south = BACK.transform(x+DX,y-DX)
    j,i = ~transform*(west,north)
    j2,i2 = ~transform*(east,south)
    win = rio.windows.Window(int(j)-2,int(i)-2,int(j2)-int(j)+5,int(i2)-int(i)+5)
    return dst,win


def unpack(f, dt, hours, cells):
    with rio.MemoryFile(gzip.decompress(f.read_bytes())) as raw, raw.open() as src:
        tags = src.tags(1)
        assert tags['GRIB_UNIT']=='[mm]' and f'{hours:02}H_Pass2' in tags['GRIB_ELEMENT']
        assert pd.to_datetime(int(tags['GRIB_VALID_TIME']),unit='s')==dt
        assert abs(src.transform.a-.01)<1.e-6 and abs(src.bounds.left+130)<.001
        geo = [geometry(c,src.transform) for c in cells]
        x1 = min(win.col_off for _,win in geo)
        y1 = min(win.row_off for _,win in geo)
        x2 = max(win.col_off+win.width for _,win in geo)
        y2 = max(win.row_off+win.height for _,win in geo)
        full = src.read(1,window=rio.windows.Window(x1,y1,x2-x1,y2-y1))
        field = np.full((len(cells),36,36),np.nan)
        for j,(dst,win) in enumerate(geo):
            r,c = win.row_off-y1,win.col_off-x1
            a = full[r:r+win.height,c:c+win.width]
            assert a.shape==(win.height,win.width)
            reproject(np.where(a>=0,a,np.nan),field[j],src_transform=src.window_transform(win),
                      src_crs='EPSG:4326',src_nodata=np.nan,dst_transform=dst,
                      dst_crs='EPSG:6933',dst_nodata=np.nan,resampling=Resampling.average)
        assert np.nanmin(field)>=0 and np.nanmax(field)<1500
    return field


def one(job):
    b, dt, cells = job
    target = b/'crops'/f'{dt:%Y%m%d}.npz'
    if not target.exists():
        for _ in range(75):
            pr = paths(b,dt)
            if all(f for _,_,f in pr):
                break
            time.sleep(4)
        else:
            raise FileNotFoundError(str(dt))
        data = sum(unpack(f,d,h,cells) for d,h,f in pr).astype('f4')
        with target.with_suffix('.part').open('wb') as f:
            np.savez_compressed(f, cells=cells, rain=data, periods=len(pr), stamp=dt.strftime('%Y%m%d'))
        target.with_suffix('.part').replace(target)
    with np.load(target) as a:
        np.testing.assert_array_equal(a['cells'],cells)
        assert str(a['stamp'])==dt.strftime('%Y%m%d')
        return a['rain'],int(a['periods'])


def main(b):
    cells = sorted(pd.read_csv(b/'inventory_private.csv').cell.unique().tolist())+[TEXAS]
    (b/'crops').mkdir(exist_ok=True)
    rain = np.empty((len(ENDS),len(cells),36,36),'f4')
    pieces = []
    with ProcessPoolExecutor(max_workers=int(os.environ.get('RADAR_JOBS','12'))) as pool:
        for i,(a,n) in enumerate(pool.map(one,[(b,d,cells) for d in ENDS])):
            rain[i] = a
            pieces.append(n)
            if i%50==0:
                print(i,ENDS[i].date(),'missing',np.isnan(rain[:i+1]).sum(),flush=True)
    with np.load(b.parent/'texas_drydown'/'mrms11.npz') as d:
        old = d['rain']
        diff = np.max(abs(old-rain[:len(old),-1]))
        print('Texas maximum difference',diff,flush=True)
        np.testing.assert_allclose(rain[:len(old),-1],old,rtol=0,atol=1.e-5)
        np.testing.assert_array_equal(np.array(pieces[:len(old)])>1,d['rebuilt'])
    rows = []
    for j,cell in enumerate(cells[:-1]):
        x = rain[:,j].reshape(len(ENDS),1296)
        np.savez_compressed(b/f'rain_{cell}_private.npz',rain=x,periods=pieces,
                            dates=ENDS.strftime('%Y%m%d').to_numpy(dtype=int))
        rows.append(dict(cell=cell,days=len(x),periods=sum(pieces),rebuilt=sum(n>1 for n in pieces),
                         missing=int(np.isnan(x).sum()),max_mm=np.nanmax(x),
                         texas_overlap_days=len(old),texas_max_diff_mm=diff))
    save('rain',rows)
    print('MRMS completed',len(cells)-1,'external cells')


if __name__=='__main__':
    main(Path(sys.argv[1]))
