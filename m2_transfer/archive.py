"""Reuse CONUS MRMS from the Texas experiments. Cache only missing periods."""
import gzip
from pathlib import Path
import sys
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests

DATES = pd.date_range('2021-01-01','2024-09-30')
ENDS = DATES + pd.Timedelta(hours=11)
OUT = Path(__file__).parent.resolve()/'results'


def save(key, rows):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/f'{key}.csv', index=False, float_format='%.11g')


def source(b, dt, hours, fetch=False):
    prod = f'MultiSensor_QPE_{hours:02}H_Pass2_00.00'
    fn = f'MRMS_{prod}_{dt:%Y%m%d-%H}0000.grib2.gz'
    for root in [b,b.parent/'fine_recovery',b.parent/'texas_drydown']:
        f = root/'mrms'/fn
        if f.exists():
            return f
    if not fetch:
        return None
    urls = [f'https://noaa-mrms-pds.s3.amazonaws.com/CONUS/{prod}/{dt:%Y%m%d}/{fn}',
            f'https://mtarchive.geol.iastate.edu/{dt:%Y/%m/%d}/mrms/ncep/{prod[:-6]}/{fn}']
    for i in range(4):
        try:
            r = requests.get(urls[i//2],timeout=45)
            r.raise_for_status()
            assert gzip.decompress(r.content)[:4]==b'GRIB'
            f = b/'mrms'/fn
            tmp = f.with_suffix('.part')
            tmp.write_bytes(r.content)
            tmp.replace(f)
            return f
        except (requests.RequestException, OSError, EOFError, AssertionError):
            time.sleep(1+i)
    return None


def paths(b, dt, fetch=False):
    daily = source(b,dt,24,False)
    if daily:
        return [(dt,24,daily)]
    spans = [12,6,3,1,1,1]
    ends = dt - pd.to_timedelta(24-np.cumsum(spans),unit='h')
    pieces = [(d,h,source(b,d,h)) for d,h in zip(ends,spans)]
    if all(p for d,h,p in pieces):
        return pieces
    if fetch:
        daily = source(b,dt,24,True)
        if daily:
            return [(dt,24,daily)]
        return [(d,h,source(b,d,h,True)) for d,h in zip(ends,spans)]
    return pieces


def main(b):
    (b/'mrms').mkdir(exist_ok=True, parents=True)
    def one(dt):
        parts = paths(b,dt,True)
        missing = sum(p is None for _,_,p in parts)
        if len(parts)>1:
            print(dt,'short periods',len(parts),'missing',missing,flush=True)
        return len(parts),missing
    with ThreadPoolExecutor(6) as pool:
        rows = []
        for i,info in enumerate(pool.map(one,ENDS)):
            rows.append(info)
            if i%50==0:
                print(i,ENDS[i].date(),flush=True)
    assert all(n==0 for _,n in rows)
    print(len(rows),'totals, reconstructed',sum(k>1 for k,n in rows))


if __name__=='__main__':
    main(Path(sys.argv[1]))
