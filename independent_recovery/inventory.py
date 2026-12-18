"""Locate networks with shallow observations in several pixels of one M36 cell."""
import sys,re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import numpy as np
from pyproj import Transformer

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
DX=36032.220840584
PROJ=Transformer.from_crs(4326,6933,always_xy=True)
INVERSE=Transformer.from_crs(6933,4326,always_xy=True)


def location(lon,lat):
    x,y=PROJ.transform(lon,lat)
    r=int(np.floor(203-y/DX))+1
    c=int(np.floor(482+x/DX))+1
    i=int(np.floor(((204-r)*DX-y)*36/DX))
    j=int(np.floor((x-(c-483)*DX)*36/DX))
    assert 0<=i<36 and 0<=j<36
    return r*1000+c,i*36+j,(i//9)*4+j//9


def entry(f):
    with f.open('rb') as fp:
        a=fp.readline().split()
        if len(a)<15:return
        fp.seek(max(0,f.stat().st_size-4096))
        b=fp.read().strip().splitlines()[-1].split()
    if not (.0<=float(a[10])<=.1 and 0<float(a[11])<=.101):return
    if b[0]<b'2020/' or a[0]>=b'2025/':return
    lat,lon=map(float,a[7:9])
    cell,pix,tile=location(lon,lat)
    return dict(network=f.parent.parent.name,path=str(f.relative_to(f.parents[2])),
                station=f.parent.name,lat=lat,lon=lon,cell=cell,pixel=pix,tile=tile,
                top=float(a[10]),bottom=float(a[11]),start=a[0].decode(),end=b[0].decode())


def census(base,ism):
    base.mkdir(exist_ok=True,parents=True)
    OUT.mkdir(exist_ok=True)
    path=base/'inventory_private.csv'
    if not path.exists():
        table=[]
        with ThreadPoolExecutor(max_workers=6) as pool:
            for folder in sorted(ism.iterdir()):
                if not folder.is_dir():continue
                paths=[]
                for f in sorted(folder.glob('*/*_sm_*.stm')):
                    k=re.search(r'_sm_([0-9.]+)_([0-9.]+)_',f.name)
                    if k is None or float(k[2])>.101:continue
                    if f.stem.split('_')[-1]<'20200101':continue
                    paths.append(f)
                table.extend(e for e in pool.map(entry,paths) if e is not None)
                print(folder.name,len(paths),len(table),flush=True)
        pd.DataFrame(table).to_csv(path,index=False)
    d=pd.read_csv(path)
    y=d[d.bottom<=.06]
    print('Total shallow',len(d),'up to 6 cm',len(y))
    for x in [y,d]:
        g=x.groupby(['network','cell']).agg(n=('pixel','nunique'),sites=('station','nunique'),
              tiles=('tile','nunique'),lat=('lat','mean'),lon=('lon','mean'),start=('start','min'),
              end=('end','max'),low=('bottom','min'),high=('bottom','max'))
        print(g[g.n>=4].sort_values('n',ascending=False).round(2).head(50).to_string())


if __name__=='__main__':
    census(Path(sys.argv[1]),Path(sys.argv[2]))
