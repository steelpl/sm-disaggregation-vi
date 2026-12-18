"""Read reduced-resolution VV tiles with HTTP range requests. Never log a signed URL."""
from concurrent.futures import ThreadPoolExecutor,as_completed
import sys,time,threading
import numpy as np
import pandas as pd
import requests
from rasterio.io import MemoryFile
from rasterio.warp import reproject,Resampling
from rasterio.transform import Affine
from catalog import Path,DX,API,select,extent

lock=threading.Lock()
warp_lock=threading.Lock()
keys={}
local=threading.local()


def signed(u):
    key=(u.split('//')[1].split('.')[0],u.split('/')[3])
    assert key[0].startswith('sentinel1') and key[1]=='sentinel1-grd-rtc'
    with lock:
        if key not in keys or keys[key][0]<time.monotonic():
            q=requests.get(API+'/sas/v1/token/'+'/'.join(key),timeout=30)
            q.raise_for_status()
            token=q.json()['token']
            keys[key]=(time.monotonic()+1800,token)
        return u+'?'+keys[key][1]


def getrange(u,a,b):
    if not hasattr(local,'s'):local.s=requests.Session()
    for i in range(4):
        try:
            with local.s.get(signed(u),headers={'Range':f'bytes={a}-{b}'},timeout=(12,52),stream=True) as q:
                if q.status_code==206 and q.headers['content-range'].startswith(f'bytes {a}-{b}/'):
                    v=q.content
                    if len(v)==b-a+1:return v
                if q.status_code==403:
                    with lock:keys.clear()
        except (requests.RequestException,ValueError):pass
        time.sleep(1+i*3)
    raise RuntimeError('Range request failed')


def warp(data,cell,level=4):
    x,y=extent(cell)
    affine=Affine(DX/36,0,x,0,-DX/36,y)
    with warp_lock,MemoryFile(data) as m:
        with m.open(OVERVIEW_LEVEL=str(level)) as ds:
            assert ds.crs is not None and ds.transform.e<0
            assert 315<ds.transform.a<325 if level==4 else 155<ds.transform.a<165
            a=ds.read(1,masked=True).filled(np.nan)
            a[~(a>0)]=np.nan
            out=np.full((36,36),np.nan,dtype='f4')
            reproject(a,out,src_transform=ds.transform,src_crs=ds.crs,src_nodata=np.nan,
                dst_transform=affine,dst_crs='EPSG:6933',dst_nodata=np.nan,resampling=Resampling.average)
            return out.ravel()


def fetch(base,scene,cells):
    path=base/'vv'/(scene['id']+'.npz')
    if path.exists():
        with np.load(path) as z:
            if np.array_equal(z['cells'],cells):return
    data=b''
    for size in [2097152,3145728,5242880]:
        data+=getrange(scene['href'],len(data),size-1)
        try:
            vv=np.stack([warp(data,c) for c in cells])
            break
        except Exception as ex:
            if size==5242880:raise RuntimeError(type(ex).__name__) from None
    tmp=path.with_suffix('.tmp')
    with tmp.open('wb') as out:
        np.savez_compressed(out,vv=vv,cells=cells,when=scene['when'],track=scene['track'],nbytes=len(data))
    tmp.replace(path)


def main(base):
    table=pd.read_csv(base/'support_private.csv')
    queue={}
    (base/'vv').mkdir(exist_ok=True)
    for cell in table.loc[table.role!='excluded','cell']:
        for scene in select(base,cell):
            queue.setdefault(scene['id'],(scene,[]))[1].append(cell)
    print('Selected acquisitions',len(queue),flush=True)
    err=[]
    with ThreadPoolExecutor(6) as ex:
        futures={ex.submit(fetch,base,*v):k for k,v in queue.items()}
        for i,f in enumerate(as_completed(futures)):
            if f.exception():
                err.append(futures[f])
                print('failed',err[-1],type(f.exception()).__name__,flush=True)
            if i%25==0:print('done',i+1,'failures',len(err),flush=True)
    print('Complete',len(queue)-len(err),'failed',len(err),flush=True)
    if err:raise RuntimeError('Incomplete radar cache. Retry.')


if __name__=='__main__':main(Path(sys.argv[1]))
