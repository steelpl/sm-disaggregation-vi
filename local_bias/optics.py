"""Geolocate HLS 30 m centres and quality-mask monthly observations. No soil moisture inputs."""
import sys,time
from concurrent.futures import ThreadPoolExecutor
from rasterio.io import MemoryFile
from rasterio.windows import Window
import rasterio as rio
from base import Path,pd,np,labels,years,publish,zone,Transformer,extent,RES,coords
from acquire import assets



def value(row,cache,routes):
    affine,window,here,idx,total=routes[row.tile]
    # Bulk local network reads avoid per-strip I/O for scanline TIFFs.
    with (MemoryFile(cache[row.NDVI.split('/')[-1]].read_bytes()) as fm,
          MemoryFile(cache[row.Fmask.split('/')[-1]].read_bytes()) as fq,
          fm.open() as d,fq.open() as q):
        assert d.crs==q.crs and d.transform==q.transform==affine
        assert d.scales[0]==1.e-4 and d.offsets[0]==0 and q.nodata==255
        nd=d.read(1,window=window)[here]
        mask=q.read(1,window=window)[here]
        valid=(nd!=d.nodata)&(nd>=-10000)&(nd<=10000)&((mask&63)==0)&((mask>>6)<3)
    n=np.bincount(idx[valid],minlength=1296)
    s=np.bincount(idx[valid],nd[valid],minlength=1296)
    ok=(n>0)&(2*n>=total)&(s>0)
    a=np.zeros(1296)
    a[ok]=1.e-4*s[ok]/n[ok]
    return row.month,a,(total>0).astype(int)


def geometry(c,d,cache):
    """Assign each pixel to its most interior tile. Require full coverage of its footprint."""
    x0,y0=extent(c)
    u,v=coords(c)
    z=32600+zone(c)
    from_utm=Transformer.from_crs(z,6933,always_xy=True)
    to_utm=Transformer.from_crs(6933,z,always_xy=True)
    j,i=np.meshgrid(np.arange(37),np.arange(37))
    x,y=to_utm.transform(x0+j*RES,y0-i*RES)
    edges=[(x[:-1,:-1],y[:-1,:-1]),(x[:-1,1:],y[:-1,1:]),(x[1:,1:],y[1:,1:]),(x[1:,:-1],y[1:,:-1])]
    area=0.;perimeter=0.
    for (a,b),(h,k) in zip(edges,edges[1:]+edges[:1]):
        area+=.5*((a-u)*(k-v)-(b-v)*(h-u))
        perimeter+=np.hypot(a-h,b-k)
    area=abs(area)
    params={};margins=[]
    for row in d.drop_duplicates('tile').itertuples():
        with rio.open(cache[row.NDVI.split('/')[-1]]) as ds:
            assert ds.res==(30.,30.) and int(ds.crs.to_dict()['zone'])==z-32600
            l,b,r,t=ds.bounds
            params[row.tile]=ds.transform
            margins.append(np.minimum.reduce([u-l,r-u,v-b,t-v]))
    owner=np.argmax(margins,axis=0)
    routes={};counts=np.zeros((36,36),int)
    for n,(tile,geo) in enumerate(params.items()):
        own=owner==n
        assert own.any() and np.min(margins[n][own])>1000.
        for a,b in edges:
            cols,rows=~geo*(a[own],b[own])
            assert min(rows.min(),cols.min())>0 and max(rows.max(),cols.max())<3660
        col,row=~geo*(u[own],v[own])
        c0,c1=int(col.min())-31,int(col.max())+32
        r0,r1=int(row.min())-31,int(row.max())+32
        assert min(c0,r0)>=0 and max(c1,r1)<=3660
        window=Window(c0,r0,c1-c0,r1-r0)
        col,row=np.meshgrid(np.arange(c0,c1)+.5,np.arange(r0,r1)+.5)
        xx,yy=from_utm.transform(*(geo*(col,row)))
        j=np.floor((xx-x0)/RES).astype(int)
        i=np.floor((y0-yy)/RES).astype(int)
        here=(j>=0)&(i>=0)&(i<36)&(j<36)
        here[here]&=own[i[here],j[here]]
        assert not any(a.any() for a in (here[0],here[-1],here[:,0],here[:,-1]))
        idx=i[here]*36+j[here]
        total=np.bincount(idx,minlength=1296)
        counts+=total.reshape(36,36)
        routes[tile]=geo,window,here,idx,total
    # Centre counts can exceed 1,160 near alignment. The possible area mismatch
    # is bounded by a strip of half the source pixel diagonal along the perimeter.
    radius=30./np.sqrt(2.)
    assert (abs(counts*900.-area)<perimeter*radius+np.pi*radius**2).all()
    assert abs(counts.sum()*900./area.sum()-1)<.003
    return routes,counts


def aggregate(base,c,d,cache):
    routes,counts=geometry(c,d,cache)
    months=pd.period_range(str(years(c)[0])+'-01',periods=36,freq='M').astype(str)
    v=np.zeros((36,1296))
    assigned=np.zeros_like(v,dtype=int)
    with ThreadPoolExecutor(3) as pool:
        for month,a,k in pool.map(lambda row:value(row,cache,routes),d.itertuples()):
            j=months.get_loc(month)
            v[j]+=a
            assigned[j]+=k
    assert (assigned==1).all() and v.max()<=1
    v[v==0]=np.nan
    path=base/f'ndvi_{c}.npz'
    with path.with_suffix('.tmp').open('wb') as fp:
        np.savez_compressed(fp,v=v,counts=counts,months=months.to_numpy(dtype='U7'),scenes=d.scene.to_numpy(dtype='U70'))
    path.with_suffix('.tmp').replace(path)
    print('Aggregated',c,'months per pixel',np.percentile(np.isfinite(v).sum(0),[5,50,95]),flush=True)


def main(base,follow=False):
    t=labels(base)
    chosen=pd.read_csv(base/'scenes_private.csv',dtype={'parents':str})
    assert len(chosen)==540 and not chosen.duplicated(['tile','month']).any()
    # A monitoring run will also process parents completed while downloading the others.
    to_do=set(t.cell)
    for attempt in range(150 if follow else 1):
        cache=assets(base)
        for c in sorted(to_do):
            d=chosen[chosen.parents.str.split('|',regex=False).map(lambda ids:str(c) in ids)].copy()
            assert len(d)==36*d.tile.nunique()>0
            file=base/f'ndvi_{c}.npz'
            if file.exists():
                with np.load(file) as z:
                    np.testing.assert_array_equal(d.scene.to_numpy(),z['scenes'])
                    refresh='counts' not in z
                if refresh:aggregate(base,c,d,cache)
            else:
                if any(u.rsplit('/',1)[1] not in cache for u in [*d.NDVI,*d.Fmask]):continue
                aggregate(base,c,d,cache)
            to_do.remove(c)
        if not to_do:break
        if follow:time.sleep(15)
    assert not to_do,to_do
    publish(chosen[['scene','date','tile','sensor','cloud']],'hls_manifest')
    print('HLS aggregation complete',flush=True)


if __name__=='__main__':main(Path(sys.argv[1]),'--follow' in sys.argv)
