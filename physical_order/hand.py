"""Cache native GLO-30 HAND blocks over the new and previous study cells."""
from census import Path, np, pd, sys, DX, INVERSE, ThreadPoolExecutor
from collections import defaultdict
from rasterio.io import MemoryFile
from rasterio.windows import Window, from_bounds
from concurrent.futures import as_completed
import requests, time, math, threading

ROOT = 'https://glo-30-hand.s3.us-west-2.amazonaws.com/v1/2021/'
LOCAL = threading.local()


def panels(b):
    a = pd.read_csv(b/'sites_private.csv')
    v = pd.read_csv(b.parent/'s1_holdout'/'comparisons_private.csv')
    us = v[(v.year==2025)&v.common][['cell','site']].drop_duplicates()
    assert not set(a.cell)&set(us.cell)
    return pd.concat([a,us],ignore_index=True)


def corners(c):
    return (c%1000-483)*DX,(204-c//1000)*DX


def tiles(c):
    x,y = corners(c)
    w,s = INVERSE.transform(x,y-DX)
    e,n = INVERSE.transform(x+DX,y)
    for lat in range(math.floor(s-.001),math.floor(n+.001)+1):
        for lon in range(math.floor(w-.001),math.floor(e+.001)+1):
            name = f"Copernicus_DSM_COG_10_N{lat:02d}_00_{'E' if lon>=0 else 'W'}{abs(lon):03d}_00_HAND.tif"
            yield name,(w,s,e,n)


def bytes_at(url,p,q):
    if not hasattr(LOCAL,'session'):
        LOCAL.session = requests.Session()
    for k in range(5):
        try:
            r = LOCAL.session.get(url,headers={'Range':f'bytes={p}-{q}'},timeout=(10,75))
            if r.status_code==404:
                return None,None
            r.raise_for_status()
            assert r.headers['content-range'].startswith(f'bytes {p}-{q}/')
            assert len(r.content)==q-p+1
            return r.content,int(r.headers['content-range'].split('/')[-1])
        except (requests.RequestException,AssertionError,KeyError):
            if k==4:
                raise
            time.sleep(2**k)


def download(b,name,boxes):
    path = b/'hand'/(name+'.npz')
    if path.exists():
        with np.load(path) as z:
            if np.array_equal(z['boxes'],boxes):
                return 0
    url = ROOT+name
    head,size = bytes_at(url,0,65535)
    if head is None:
        print('Missing tile',name,flush=True)
        return 0
    with MemoryFile(head) as mem, mem.open() as ds:
        assert ds.crs.to_epsg()==4326 and ds.count==1 and ds.transform.b==ds.transform.d==0
        coords = np.array(boxes)
        bounds = [coords[:,0].min(),coords[:,1].min(),coords[:,2].max(),coords[:,3].max()]
        win = from_bounds(*bounds,transform=ds.transform)
        l,t = max(0,math.floor(win.col_off)),max(0,math.floor(win.row_off))
        r,h = min(ds.width,math.ceil(win.col_off+win.width)),min(ds.height,math.ceil(win.row_off+win.height))
        if l>=r or t>=h:
            return 0
        wh,ww = ds.block_shapes[0]
        ranges = []
        for j in range(t//wh,(h-1)//wh+1):
            for i in range(l//ww,(r-1)//ww+1):
                p = int(ds.get_tag_item(f'BLOCK_OFFSET_{i}_{j}','TIFF',bidx=1) or 0)
                n = int(ds.get_tag_item(f'BLOCK_SIZE_{i}_{j}','TIFF',bidx=1) or 0)
                if p and n:
                    ranges.append((p,p+n-1))
        left = ds.transform.c+ds.transform.a*np.arange(l,r+1)
        top = ds.transform.f+ds.transform.e*np.arange(t,h+1)
    merged = []
    for p,q in sorted(ranges):
        if merged and p-merged[-1][1]<65536:
            merged[-1][1] = q
        else:
            merged.append([p,q])
    data = bytearray(size)
    data[:len(head)] = head
    downloaded = len(head)
    for p,q in merged:
        block,total = bytes_at(url,p,q)
        assert total==size
        data[p:q+1] = block
        downloaded += len(block)
    with MemoryFile(bytes(data)) as mem, mem.open() as ds:
        v = ds.read(1,window=Window(l,t,r-l,h-t),masked=True).filled(np.nan)
        assert v.shape==(len(top)-1,len(left)-1)
    with path.with_suffix('.part').open('wb') as f:
        np.savez_compressed(f,x=left,y=top,v=v,boxes=boxes)
    path.with_suffix('.part').replace(path)
    return downloaded


def main(b):
    (b/'hand').mkdir(exist_ok=True)
    jobs = defaultdict(list)
    for c in panels(b).cell:
        for name,box in tiles(c):
            jobs[name].append(box)
    print('HAND tiles',len(jobs),flush=True)
    size = 0
    start = time.monotonic()
    with ThreadPoolExecutor(8) as pool:
        tasks = [pool.submit(download,b,k,v) for k,v in jobs.items()]
        for i,f in enumerate(as_completed(tasks),1):
            size += f.result()
            if i%10==0 or i==len(tasks):
                print(i,'of',len(tasks),'MB',size//1000000,'seconds',int(time.monotonic()-start),flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
