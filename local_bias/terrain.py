"""90 m UTM slope and contributing area, then aggregate to the common nominal 1 km grid."""
import heapq
import sys
from concurrent.futures import ProcessPoolExecutor

import rasterio as rio
from rasterio.merge import merge
from rasterio.warp import reproject,Resampling,transform_bounds
from scipy.ndimage import distance_transform_edt
from base import Path,labels,zone,np,pd,publish
from land_cache import soil,terrain_box,dsm,land


def drainage(z):
    """Priority-flood from perimeter outlets, then D8 with a flood-tree fallback for flats."""
    assert z.ndim==2 and np.isfinite(z).all()
    h,w=z.shape
    edges=np.zeros_like(z,dtype=bool)
    edges[:,[0,-1]]=True
    edges[[0,-1],:]=True
    bordering=np.flatnonzero(edges).tolist()
    visited=bytearray(edges.ravel().astype('u1'))
    values=z.ravel().tolist()
    tree=[-1]*len(values)
    queue=[(values[i],i) for i in bordering]
    heapq.heapify(queue)
    order=[]
    # Restrict boundary neighbours to avoid wrapping around the array.
    jumps=(-w-1,-w,-w+1,-1,1,w-1,w,w+1)
    while queue:
        level,i=heapq.heappop(queue)
        order.append(i)
        row,col=divmod(i,w)
        offsets=jumps
        if row==0 or row==h-1 or col==0 or col==w-1:
            offsets=[dr*w+dc for dr in [-1,0,1] for dc in [-1,0,1]
                     if 0<row+dr<h-1 and 0<col+dc<w-1]
        for off in offsets:
            j=i+off
            if visited[j]:continue
            visited[j]=1
            tree[j]=i
            values[j]=max(values[j],level)
            heapq.heappush(queue,(values[j],j))
    assert len(order)==len(values)
    filled=np.asarray(values).reshape(h,w)
    recv=np.asarray(tree).reshape(h,w)
    slope=np.zeros_like(filled)
    ix=np.arange(z.size).reshape(z.shape)
    for dr,dc in [(-1,0),(1,0),(0,-1),(0,1),(-1,-1),(1,1),(-1,1),(1,-1)]:
        drop=(filled-np.roll(filled,(-dr,-dc),axis=(0,1)))/(90*np.hypot(dr,dc))
        use=(drop>slope)&~edges
        slope[use]=drop[use]
        recv[use]=ix[use]+dr*w+dc
    # Strictly descending edges point to earlier nodes, as do parent links on flats.
    rank=np.empty(z.size,int)
    rank[order]=np.arange(z.size)
    inside=~edges.ravel()
    assert (rank[recv.ravel()[inside]]<rank[inside]).all()
    flow=recv.ravel().tolist()
    count=[1]*z.size
    for i in reversed(order):
        dest=flow[i]
        if dest>=0:count[dest]+=count[i]
    area=np.asarray(count).reshape(z.shape)
    assert area[edges].sum()==area.size
    return area,filled


def wetness(z):
    area,filled=drainage(z)
    dz=np.hypot(*np.gradient(z,90.))
    # Cell area / contour width. The index has a 0.001 lower bound on tan(beta).
    twi=np.log(90.*area/np.maximum(.001,dz))
    return np.arctan(dz)*180/np.pi,twi,(filled>z)


def utm(paths,c):
    box=terrain_box(c)
    code=32600+zone(c)
    l,b,r,t=transform_bounds(code,4326,*box,densify_pts=40)
    arr,g=merge(paths,bounds=(l-.003,b-.003,r+.003,t+.003),target_aligned_pixels=True,
                dtype='float32',nodata=np.nan,indexes=[1])
    x0,y0,x1,y1=box
    tr=rio.transform.from_origin(x0,y1,90,90)
    z=np.zeros(((y1-y0)//90,(x1-x0)//90),float)
    reproject(arr[0],z,src_transform=g,src_crs=4326,src_nodata=np.nan,
              dst_transform=tr,dst_crs=code,dst_nodata=np.nan,resampling=Resampling.average)
    assert np.isfinite(z).all() and z.min()>-200 and z.max()<5500
    return z,box


def derivatives(c,z,box,buffer):
    code=32600+zone(c)
    x0,y0,x1,y1=terrain_box(c,buffer)
    data=z[(box[3]-y1)//90:(box[3]-y0)//90,(x0-box[0])//90:(x1-box[0])//90]
    assert data.shape==((y1-y0)//90,(x1-x0)//90)
    slope,twi,filled=wetness(data)
    def avg(v):
        out=np.zeros((36,36),float)
        reproject(v.astype(float),out,src_transform=rio.transform.from_origin(x0,y1,90,90),
          src_crs=code,src_nodata=np.nan,dst_transform=land.transform(divmod(c,1000)),
          dst_crs=6933,dst_nodata=np.nan,resampling=Resampling.average)
        assert np.isfinite(out).all()
        return out
    return avg(slope),avg(twi),avg(filled)


def process(job):
    base,c,files=job
    rc=divmod(c,1000)
    v={}
    for prop,paths in files.items():
        data,avg=land.patch(paths,rc)
        v[prop+'_coverage']=avg(np.isfinite(data))
        raw=avg(data)
        missing=~np.isfinite(raw)
        assert missing.mean()<.2
        if missing.any():raw=raw[tuple(distance_transform_edt(missing,return_distances=False,return_indices=True))]
        v[prop]=raw/(100 if prop=='bdod' else 1000)
    assert np.min(v['clay'])>=0 and np.min(v['sand'])>=0
    assert np.max(v['clay']+v['sand'])<=1.001 and .2<v['bdod'].min()<v['bdod'].max()<2.6
    paths=[p for _,p in dsm(base,c)]
    data,avg=land.patch(paths,rc)
    # The merge adds four pixels of padding. Test coverage on the actual grid.
    assert np.isfinite(data[2:-2,2:-2]).all()
    np.testing.assert_allclose(avg(np.isfinite(data)),1.,rtol=0,atol=1.e-7)
    v['elevation']=avg(data)
    v['relief']=np.sqrt(np.maximum(0,avg(data.astype(float)**2)-v['elevation']**2))
    z,box=utm(paths,c)
    v['slope'],v['twi'],v['filled']=derivatives(c,z,box,10000)
    _,v['twi_4km'],_=derivatives(c,z,box,4000)
    assert all(np.isfinite(q).all() for q in v.values())
    np.savez_compressed(base/f'land_{c}.npz',**{k:q.ravel() for k,q in v.items()})
    delta=v['twi']-v['twi_4km']
    out=dict(cell=c,soil_min_mean_coverage=min(v[k+'_coverage'].mean() for k in files),
             soil_filled_pixels=int(np.logical_or.reduce([v[k+'_coverage']==0 for k in files]).sum()),
             twi_change_rmse=np.sqrt(np.mean(delta**2)),twi_change_max=abs(delta).max(),
             twi_buffer_r=np.corrcoef(v['twi'].ravel(),v['twi_4km'].ravel())[0,1],
             flood_fraction=v['filled'].mean())
    print(c,'coverage',round(out['soil_min_mean_coverage'],3),'twi',round(out['twi_buffer_r'],4),flush=True)
    return out


def main(base):
    table=labels(base)
    cells=list(table.cell)
    inputs={k:soil(base,cells,k) for k in land.PROPS}
    jobs=[(base,c,{k:inputs[k][c] for k in inputs}) for c in cells]
    with ProcessPoolExecutor(3) as pool:q=pd.DataFrame(list(pool.map(process,jobs)))
    publish(table[['site','cell']].merge(q).drop(columns='cell'),'terrain_checks')


if __name__=='__main__':main(Path(sys.argv[1]))
