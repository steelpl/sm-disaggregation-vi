"""NOAA AORC hourly precipitation on the 16 equal-area tiles of each US parent."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import threading
import time
import sys
import json
import numpy as np
import pandas as pd
import requests
import zstandard as zstd
from pyproj import Transformer
from scipy.sparse import csr_matrix

ROOT = 'https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com/'
DX = 36032.220840584
PROJ = Transformer.from_crs(4326,6933,always_xy=True)
LOCAL = threading.local()
OUT = Path(__file__).resolve().parent/'results'


def raw(b,year,key):
    path = b/'aorc'/str(year)/key.replace('/','_')
    if path.exists():
        return path.read_bytes()
    if not hasattr(LOCAL,'session'):
        LOCAL.session = requests.Session()
    for i in range(5):
        try:
            r = LOCAL.session.get(ROOT+str(year)+'.zarr/'+key,timeout=(12,60))
            r.raise_for_status()
            if 'Content-Length' in r.headers:
                assert len(r.content)==int(r.headers['Content-Length'])
            if '/.' in key:
                r.json()
            else:
                assert r.content[:4]==bytes.fromhex('28b52ffd')
            tmp = path.with_suffix(path.suffix+'.part')
            tmp.write_bytes(r.content)
            tmp.replace(path)
            return r.content
        except (requests.RequestException,ValueError,AssertionError):
            if i==4:
                raise
            time.sleep(1+2**i)


def read(b,y,key,typ='<f8'):
    return np.frombuffer(zstd.ZstdDecompressor().decompress(raw(b,y,key)),dtype=typ)


def panel(b):
    a = pd.read_csv(b.parent/'simple_offsets'/'panel_private.csv')
    return a[a.cell%1000<400].reset_index(drop=True)


def weights(cells,n=4):
    lon = -130+np.arange(8402)*.008333-.008333/2
    lat = 20+np.arange(4202)*.008333-.008333/2
    x = PROJ.transform(lon,np.zeros_like(lon))[0]
    y = PROJ.transform(np.zeros_like(lat),lat)[1]
    terms = {}
    for j,c in enumerate(cells):
        for tile in range(n*n):
            l = (c%1000-483+tile%n/n)*DX
            t = (204-c//1000-tile//n/n)*DX
            w = np.minimum(x[1:],l+DX/n)-np.maximum(x[:-1],l)
            h = np.minimum(y[1:],t)-np.maximum(y[:-1],t-DX/n)
            ids = np.flatnonzero(h>0)
            cols = np.flatnonzero(w>0)
            for i in ids:
                for k in cols:
                    key = (i//128,k//256)
                    terms.setdefault(key,[]).append((j*n*n+tile,(i%128)*256+k%256,h[i]*w[k]/(DX/n)**2))
    blocks = {}
    total = np.zeros(n*n*len(cells))
    for key,items in terms.items():
        rr,cc,v = np.array(items).T
        ind,ix = np.unique(rr.astype(int),return_inverse=True)
        pixels,iy = np.unique(cc.astype(int),return_inverse=True)
        mat = csr_matrix((v,(ix,iy)),shape=(len(ind),len(pixels)))
        blocks[key] = ind,pixels,mat
        total[ind] += np.asarray(mat.sum(1)).ravel()
    np.testing.assert_allclose(total,1,rtol=0,atol=1.e-10)
    return blocks


def year_data(b,year,grid,cells,workers):
    path = b/f'hourly_{year}.npz'
    if path.exists():
        with np.load(path) as z:
            np.testing.assert_array_equal(z['cells'],cells)
        print(year,'ready',flush=True)
        return
    (b/'aorc'/str(year)).mkdir(exist_ok=True,parents=True)
    start = pd.Timestamp(year,1,1)
    lo = (pd.Timestamp(year,5,15)-start).days//6
    hi = (pd.Timestamp(year,10,1)-start).days//6+1
    blocks = range(lo,hi)
    need = [('APCP_surface', '.zarray'),('APCP_surface','.zattrs'),('time','.zattrs')]
    chunk = {v:json.loads(raw(b,year,v+'/.zarray'))['chunks'][0]
             for v in ['latitude','longitude','time']}
    for idx,var,step in [(0,'latitude',128),(1,'longitude',256)]:
        assert chunk[var]>=step
        need += [(var,str(i)) for i in sorted({k[idx]*step//chunk[var] for k in grid})]
    first = lo*144//chunk['time']
    tk = range(first,(hi*144-1)//chunk['time']+1)
    need += [('time',str(i)) for i in tk]
    tm = time.monotonic()
    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(lambda k:len(raw(b,year,'/'.join(k))),need))
        meta = json.loads(raw(b,year,'APCP_surface/.zarray'))
        attrs = json.loads(raw(b,year,'APCP_surface/.zattrs'))
        assert meta['chunks']==[144,128,256] and meta['compressor']['id']=='zstd'
        assert meta['dtype']=='<i2' and meta['order']=='C' and not meta['filters']
        assert attrs['_ARRAY_DIMENSIONS']==['time','latitude','longitude']
        assert attrs['units']=='kg/m^2' and np.isclose(attrs['scale_factor'],.1)
        for var,k in need:
            if var in ['latitude','longitude']:
                a = read(b,year,var+'/'+k)
                ref = (20 if var=='latitude' else -130)+(.008333*(len(a)*int(k)+np.arange(len(a))))
                np.testing.assert_allclose(a,ref,rtol=0,atol=1.e-7)
        secs = np.concatenate([read(b,year,'time/'+str(i)) for i in tk])
        shift = first*chunk['time']
        secs = secs[lo*144-shift:hi*144-shift]
        times = pd.to_datetime(secs,unit='s')
        assert times.equals(pd.date_range(start+pd.Timedelta(hours=144*lo),periods=len(times),freq='h'))
        sums = np.zeros((len(times),len(cells)*16))
        support = np.zeros_like(sums)
        def fetch(task):
            i,key = task
            z = read(b,year,'APCP_surface/'+f'{i}.{key[0]}.{key[1]}','<i2').reshape(144,-1)
            ind,pixels,mat = grid[key]
            x = z[:,pixels]
            valid = x!=attrs['missing_value']
            assert np.all(x[valid]>=0)
            return i,ind,(mat@np.where(valid,x,0).T).T*.1,(mat@valid.T).T
        tasks = [(i,key) for i in blocks for key in sorted(grid)]
        for n,(i,ind,val,wt) in enumerate(pool.map(fetch,tasks),1):
            part = slice((i-lo)*144,(i-lo+1)*144)
            sums[part,ind] += val
            support[part,ind] += wt
            if n%250==0:
                print(year,n,len(tasks),'elapsed',round(time.monotonic()-tm),flush=True)
    assert support.max()<=1+1e-7
    p = sums/np.where(support>=.95,support,np.nan)
    np.savez_compressed(path,cells=cells,hours=times.to_numpy(),precip=p.reshape(len(times),-1,16).astype('f4'),
                        area=support.reshape(len(times),-1,16).astype('f4'))
    print(year,'complete',len(tasks),'max',round(np.nanmax(p),2),'missing',np.isnan(p).sum(),flush=True)


if __name__=='__main__':
    b = Path(sys.argv[1])
    cells = panel(b).cell.to_numpy()
    grid = weights(cells)
    print('parents',len(cells),'chunks per period',len(grid),flush=True)
    for year in [2021,2022,2023,2020,2019,2024]:
        year_data(b,year,grid,cells,12)
