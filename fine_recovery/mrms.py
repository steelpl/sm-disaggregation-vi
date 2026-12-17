"""NOAA MRMS gauge-adjusted precipitation. Index by the END of the 24 h UTC period."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import time
import gzip
import pandas as pd
import numpy as np
import requests
import rasterio as rio
from rasterio.warp import reproject, Resampling

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'pilot'))
from inputs import corner, RES

PRODUCT = 'MultiSensor_QPE_24H_Pass2_00.00'
DST = rio.transform.from_origin(*corner(101,218),RES,RES)


def one(d,folder,hours=24):
    product=PRODUCT.replace('24H',f'{hours:02d}H')
    key = d.strftime('%Y%m%d')
    fn = f'MRMS_{product}_{key}-{d:%H}0000.grib2.gz'
    path = folder/fn
    for k in range(4):
        try:
            if not path.exists():
                primary = f'https://noaa-mrms-pds.s3.amazonaws.com/CONUS/{product}/{key}/{fn}'
                backup = f"https://mtarchive.geol.iastate.edu/{d:%Y/%m/%d}/mrms/ncep/{product[:-6]}/{fn}"
                r = requests.get(primary if k<2 else backup,timeout=60)
                r.raise_for_status()
                raw = r.content
            else:
                raw = path.read_bytes()
            with rio.MemoryFile(gzip.decompress(raw)) as f, f.open() as src:
                t = src.tags(1)
                assert t['GRIB_UNIT']=='[mm]' and f'{hours:02d}H_Pass2' in t['GRIB_ELEMENT']
                assert pd.to_datetime(int(t['GRIB_VALID_TIME']),unit='s')==d
                assert abs(src.transform.a-.01)<1.e-6 and abs(src.bounds.left+130)<.001
                win = rio.windows.Window(3095,2445,55,50)
                x = src.read(1,window=win)
                out = np.full((36,36),np.nan)
                reproject(x,out,src_transform=src.window_transform(win),src_crs='EPSG:4326',
                          dst_transform=DST,dst_crs='EPSG:6933',dst_nodata=np.nan,
                          resampling=Resampling.average)
                assert np.isfinite(out).all() and x.min()>=0 and x.max()<1500
            if not path.exists():
                path.write_bytes(raw)
            return out
        except Exception as exc:
            if k==3:
                print('Problem',d,repr(exc)[:180],flush=True)
                return np.full((36,36),np.nan)
            time.sleep(1+k)


def sum_shorter(d,folder):
    # End-dated contiguous periods spanning exactly (d - 24 hours, d].
    hours=[12,6,3,1,1,1]
    ends=d-pd.to_timedelta(24-np.cumsum(hours),unit='h')
    assert ends[0]-pd.Timedelta(hours=hours[0])==d-pd.Timedelta(hours=24) and ends[-1]==d
    with ThreadPoolExecutor(4) as pool:
        pieces=list(pool.map(lambda args:one(args[0],folder,args[1]),zip(ends,hours)))
    v=np.stack(pieces).sum(0)
    assert np.isfinite(v).all()
    print('Sum of shorter accumulations',d,v.min(),v.max(),flush=True)
    return v


def main(base,late=False):
    folder=base/'mrms'
    folder.mkdir(exist_ok=True)
    dates=(pd.date_range('2021-12-01 11:00','2022-11-07 11:00') if late else
           pd.date_range('2020-12-01','2022-12-31'))
    with ThreadPoolExecutor(7 if late else 5) as pool:
        arr=[]
        for i,y in enumerate(pool.map(lambda d:one(d,folder),dates)):
            arr.append(y)
            if i%40==0:
                print(i,dates[i],np.nanmax(y),flush=True)
    p=np.stack(arr).astype('f4')
    print('Unavailable',dates[~np.isfinite(p).all((1,2))])
    missing=~np.isfinite(p).all((1,2))
    for j in np.flatnonzero(missing):
        p[j]=sum_shorter(dates[j],folder)
    assert np.isfinite(p).all()
    name='mrms11.npz' if late else 'mrms.npz'
    np.savez_compressed(base/name,end=dates.strftime('%Y%m%d').astype(int).values,
                        hour=dates.hour.to_numpy(),rain=p,reconstructed=missing)


if __name__=='__main__':
    main(Path(sys.argv[1]),'--late' in sys.argv)
