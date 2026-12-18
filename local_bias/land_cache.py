"""Find the SoilGrids source tiles and Copernicus DEM GLO-30 tiles for the held-out parents."""
import sys,math
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET
from base import Path,labels,coords,zone,Transformer
import land_inputs as land
import rasterio as rio
from rasterio.warp import transform_bounds


def soil(base,cells,prop,download=False):
    old=base.parent/'fine_recovery'
    fname=prop+'_0-5cm_mean.vrt'
    prefix=land.SOIL+prop+'/'
    vrt=old/fname
    if not vrt.exists():vrt=land.fetch(prefix+fname,base/fname)
    doc=ET.parse(vrt)
    crs=doc.find('SRS').text
    geo=rio.Affine.from_gdal(*map(float,doc.find('GeoTransform').text.split(',')))
    bounds={c:land.bounds(divmod(c,1000),crs) for c in cells}
    result={c:[] for c in cells}
    for src in doc.findall('.//SourceFilename/..'):
        rect=src.find('DstRect').attrib
        x,y,w,h=(float(rect[k]) for k in ('xOff','yOff','xSize','ySize'))
        l,t=geo*(x,y)
        r,b=geo*(x+w,y+h)
        hits=[c for c,(L,B,R,T) in bounds.items() if L-1250<r and R+1250>l and B-1250<t and T+1250>b]
        if not hits:continue
        name=src.find('SourceFilename').text.lstrip('./')
        assert '..' not in Path(name).parts
        path=old/prop/name
        if not path.exists():path=base/prop/name
        if download:land.fetch(prefix+name,path)
        for c in hits:result[c].append(path)
    return result


def terrain_box(c,buf=10000):
    west,south,east,north=coords(c,buf)
    # Align different buffers to the same 90 m lattice for edge checks.
    return (90*math.floor(west/90),90*math.floor(south/90),90*math.ceil(east/90),90*math.ceil(north/90))


def dsm(base,c):
    l,b,r,t=transform_bounds(32600+zone(c),4326,*terrain_box(c),densify_pts=40)
    names=[]
    for lat in range(math.floor(b-.005),math.ceil(t+.005)):
        for lon in range(math.floor(l-.005),math.ceil(r+.005)):
            key=f'N{lat:02d}_00_'+('E' if lon>=0 else 'W')+f'{abs(lon):03d}'
            fn=f'Copernicus_DSM_COG_10_{key}_00_DEM'
            path=base.parent/'fine_recovery'/(fn+'.tif')
            if not path.exists():path=base/'dem'/(fn+'.tif')
            names.append((f'https://copernicus-dem-30m.s3.amazonaws.com/{fn}/{fn}.tif',path))
    return names


def main(base):
    cells=list(labels(base).cell)
    tasks=dict(x for c in cells for x in dsm(base,c))
    print(len(tasks),'DEM tiles',flush=True)
    with ThreadPoolExecutor(5) as pool:
        jobs=[pool.submit(soil,base,cells,k,True) for k in land.PROPS]
        jobs+=[pool.submit(land.fetch,url,path) for url,path in tasks.items()]
        for j in jobs:j.result()
    print('All land tiles ready',flush=True)


if __name__=='__main__':main(Path(sys.argv[1]))
