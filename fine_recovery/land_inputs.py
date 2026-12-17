"""Prepare sub-kilometre covariates, retaining tiles and VRTs only on the research drive."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import xml.etree.ElementTree as ET
import sys
import time
import numpy as np
import requests
import rasterio as rio
from rasterio.warp import transform_bounds, reproject, Resampling
from rasterio.merge import merge
from scipy.ndimage import distance_transform_edt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'pilot'))
from inputs import corner, RES

CELLS = [(101,218),(69,468),(70,468)]
SOIL = 'https://files.isric.org/soilgrids/latest/data/'
PROPS = ('clay','sand','bdod')
LAND = [[10,95],[20],[],[30],[90],[40],[50],[60,70,100],[80]]


def fetch(url,path):
    if not path.exists():
        path.parent.mkdir(parents=True,exist_ok=True)
        for k in range(4):
            try:
                with requests.get(url,timeout=100,stream=True) as r:
                    r.raise_for_status()
                    tmp=path.with_suffix(path.suffix+'.part')
                    with tmp.open('wb') as f:
                        for chunk in r.iter_content(1024**2):
                            f.write(chunk)
                    if 'Content-Length' in r.headers and 'Content-Encoding' not in r.headers:
                        assert tmp.stat().st_size==int(r.headers['Content-Length'])
                    tmp.replace(path)
                print(path.name,path.stat().st_size,flush=True)
                break
            except Exception:
                if k==3: raise
                time.sleep(2**k)
    return path


def transform(rc):
    return rio.transform.from_origin(*corner(*rc),RES,RES)


def bounds(rc,crs='EPSG:4326'):
    return transform_bounds('EPSG:6933',crs,*rio.transform.array_bounds(36,36,transform(rc)),densify_pts=40)


def soil_files(base,prop):
    fname=f'{prop}_0-5cm_mean.vrt'
    url=SOIL+prop+'/'
    vrt=fetch(url+fname,base/fname)
    doc=ET.parse(vrt)
    crs=doc.find('SRS').text
    geo=rio.Affine.from_gdal(*map(float,doc.find('GeoTransform').text.split(',')))
    boxes=[bounds(rc,crs) for rc in CELLS]
    for src in doc.findall('.//SourceFilename/..'):
        rect=src.find('DstRect').attrib
        x,y,w,h=(float(rect[k]) for k in ('xOff','yOff','xSize','ySize'))
        l,t=geo*(x,y)
        r,b=geo*(x+w,y+h)
        if any(L-750<r and R+750>l and B-750<t and T+750>b for L,B,R,T in boxes):
            name=src.find('SourceFilename').text.lstrip('./')
            fetch(url+name,base/prop/name)


def tiles(base):
    todo=[]
    for key in ('N30_00_W099','N40_00_W006','N41_00_W006'):
        f=f'Copernicus_DSM_COG_10_{key}_00_DEM'
        todo.append((f'https://copernicus-dem-30m.s3.amazonaws.com/{f}/{f}.tif',base/(f+'.tif')))
    for key in ('N30W099','N39W006'):
        f=f'ESA_WorldCover_10m_2021_v200_{key}_Map.tif'
        todo.append(('https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/'+f,base/f))
    with ThreadPoolExecutor(5) as pool:
        tasks=[pool.submit(fetch,*t) for t in todo]+[pool.submit(soil_files,base,k) for k in PROPS]
        for t in tasks:t.result()


def patch(paths,rc):
    with rio.open(paths[0]) as src:
        crs=src.crs
        l,b,r,t=bounds(rc,crs)
        d=4*max(src.res)
        nodata=src.nodata
    a,geo=merge(paths,bounds=(l-d,b-d,r+d,t+d),target_aligned_pixels=True,dtype='float32',
                nodata=np.nan,indexes=[1])
    y=a[0]
    if nodata is not None:
        y[y==nodata]=np.nan

    def avg(data):
        out=np.empty((36,36),dtype='float64')
        reproject(data.astype('float64'),out,src_transform=geo,src_crs=crs,src_nodata=np.nan,
                  dst_transform=transform(rc),dst_crs='EPSG:6933',dst_nodata=np.nan,
                  resampling=Resampling.average)
        return out
    return y,avg


def main(base):
    tiles(base)
    for rc in CELLS:
        name='r%03dc%03d'%rc
        values={}
        for prop in PROPS:
            a,avg=patch(sorted((base/prop).rglob('*.tif')),rc)
            v=avg(a)
            values[prop+'_coverage']=avg(np.isfinite(a))
            missing=~np.isfinite(v)
            assert missing.mean()<.03
            if missing.any():
                v = v[tuple(distance_transform_edt(missing,return_distances=False,return_indices=True))]
            values[prop]=v/(100 if prop=='bdod' else 1000)
        z,avg=patch(sorted(base.glob('Copernicus*W'+('099' if rc[1]==218 else '006')+'*.tif')),rc)
        assert np.isfinite(z).all()
        values['elevation']=avg(z)
        values['relief']=np.sqrt(np.maximum(0,avg(z.astype(float)**2)-avg(z)**2))
        a,avg=patch(sorted(base.glob('ESA*W'+('099' if rc[1]==218 else '006')+'*.tif')),rc)
        assert np.isin(a,sum(LAND,[])).all()
        values['cover']=np.stack([avg(np.isin(a,c)) for c in LAND],-1)
        np.testing.assert_allclose(values['cover'].sum(-1),1.,atol=1.e-5)
        assert (values['clay']+values['sand']).max()<=1.001
        assert np.all((values['bdod']>.4)&(values['bdod']<2.4))
        for key,v in values.items():
            print(name,key,round(v.min(),4),round(v.max(),4),flush=True)
            assert np.isfinite(v).all()
        np.savez_compressed(base/(name+'_land.npz'),**values)


if __name__=='__main__':
    main(Path(sys.argv[1]))
