"""Fetch only the native Texas crop from the CHELSA-daily v2.1 prec COGs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import struct
import sys
import threading
import time

import numpy as np
import pandas as pd
import rasterio as rio
import requests
from rasterio.windows import Window

ROOT='https://zhc-c.s3.cloud.switch.ch/chelsadailyprec/chelsa/global/daily/prec'
DATES=pd.date_range('2020-11-30','2022-12-31')
CROP=Window(9720,6419,54,48)
LOCAL=threading.local()


def url(d):
    return f'{ROOT}/{d:%Y}/CHELSA_prec_{d:%d_%m_%Y}_V.2.1.tif'


def part(path,start,stop,etag=None):
    if not hasattr(LOCAL,'s'):
        LOCAL.s=requests.Session()
    headers={'Range':f'bytes={start}-{stop-1}','Accept-Encoding':'identity'}
    if etag:headers['If-Match']=etag
    with LOCAL.s.get(path,headers=headers,timeout=(15,40),stream=True) as r:
        r.raise_for_status()
        assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {start}-{stop-1}/')
        raw=r.content
        assert len(raw)==stop-start
        return raw,r.headers.get('ETag','')


def span(h):
    # The first TIFF directory describes full resolution. Read its tile address table.
    assert h[:4]==b'II*\x00'
    pos=struct.unpack_from('<I',h,4)[0]
    tags={}
    for i in range(struct.unpack_from('<H',h,pos)[0]):
        code,typ,n,off=struct.unpack_from('<HHII',h,pos+2+12*i)
        tags[code]=(typ,n,off)
    width,tw,th=[tags[k][2] for k in (256,322,323)]
    assert width==43200 and tw==th==512
    offsets=[]
    for k in (324,325):
        typ,n,off=tags[k]
        assert typ==4
        offsets.append(np.frombuffer(h,dtype='<u4',count=n,offset=off).astype(int))
    beg,size=offsets
    (r0,r1),(c0,c1)=CROP.toranges()
    assert r0//th==(r1-1)//th
    row=r0//th*((width+tw-1)//tw)
    ids=np.arange(row+c0//tw,row+(c1-1)//tw+1)
    start,stop=beg[ids].min()-4,(beg[ids]+size[ids]).max()+4
    assert stop-start<3*1024**2 and start>=len(h)
    return start,stop


def fetch(d):
    h,tag=part(url(d),0,65536)
    start,stop=span(h)
    tiles,etag=part(url(d),start,stop,tag)
    assert tag==etag
    # Let GDAL decode predictors and compression. Keep only the raw pixel window.
    with rio.MemoryFile() as f:
        f.write(h)
        f.seek(int(start))
        f.write(tiles)
        f.seek(0)
        with f.open() as ds:
            meta=ds.tags()
            assert ds.crs.to_epsg()==4326 and ds.shape==(20880,43200)
            assert np.isclose(ds.res[0],1/120) and np.isclose(ds.res[1],1/120)
            assert ds.nodata==65535 and np.isclose(ds.scales[0],.1) and ds.offsets[0]==0
            assert meta['datetime']==d.strftime('%Y-%m-%d') and meta['forcing']=='ERA5'
            assert meta['variable_unit']=='kg m-2 day-1'
            data=ds.read(1,window=CROP)
            assert data.shape==(48,54) and data.max()<15000
            return dict(raw=data,transform=np.array(ds.window_transform(CROP))[:6],
                        scale=ds.scales[0],date=meta['datetime'],variable=meta['variable'],
                        source=url(d),etag=tag,digest=hashlib.sha256(h+tiles).hexdigest())


def download(base,test=False):
    root=base/'chelsa'
    root.mkdir(exist_ok=True,parents=True)
    def run(day):
        cache=root/f'{day:%Y%m%d}.npz'
        if not cache.is_file():
            for attempt in range(4):
                try:
                    data=fetch(day)
                    tmp=cache.with_suffix('.partial')
                    with tmp.open('wb') as f:
                        np.savez_compressed(f,**data)
                    tmp.replace(cache)
                    break
                except Exception as e:
                    if attempt==3:
                        print('FAILED',day,repr(e)[:245],flush=True)
                        return False
                    time.sleep(2**attempt)
        return True
    days=DATES if not test else pd.DatetimeIndex(['2020-11-30','2021-07-01','2022-09-02'])
    with ThreadPoolExecutor(6) as pool:
        ok=[]
        for n,success in enumerate(pool.map(run,days),1):
            ok.append(success)
            if n%50==0 or n==len(days):
                print(n,days[n-1].date(),sum(ok),'cached',flush=True)
            if n>=6 and not any(ok[:6]):
                raise RuntimeError('Check remote data layout before continuing')
    assert all(ok)
    rows=[]
    for d in days:
        with np.load(root/f'{d:%Y%m%d}.npz') as f:
            assert str(f['date'])==str(d.date()) and str(f['source'])==url(d)
            rows.append(dict(date=str(d.date()),tag=str(f['variable']),source=str(f['source']),
                             etag=str(f['etag']),sha256=str(f['digest'])))
    if not test:
        pd.DataFrame(rows).to_csv(base/'chelsa_inventory.csv',index=False)
    print('TIFF variable metadata',pd.Series([r['tag'] for r in rows]).value_counts().to_dict())


if __name__=='__main__':
    download(Path(sys.argv[1]),'--test' in sys.argv)
