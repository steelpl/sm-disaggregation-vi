"""Reuse frozen primary parents and grid definitions. Data never live in the repository."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
for key in ['pilot','fine_recovery','independent_recovery']:
    sys.path.insert(0,str(HERE.parent/key))
from catalog import extent,TX,DX,INVERSE
from evaluate import labels as original_labels
sys.path.insert(0,str(HERE))  # Prefer the local scoring code over other studies with that filename.
RES=DX/36


def source(base):
    return base.parent/'independent_recovery'


def labels(base):
    return original_labels(source(base))


def years(c):
    yr=2022 if c==TX else 2023
    return [yr-2,yr-1,yr]


def zone(c):
    x,y=extent(c)
    lon,lat=INVERSE.transform(x+DX/2,y-DX/2)
    assert 0<lat<60
    return int((lon+180)//6)+1


def coords(c,extra=0):
    x,y=extent(c)
    proj=Transformer.from_crs(6933,32600+zone(c),always_xy=True)
    if extra:
        p=np.linspace(0,DX,25)
        u,v=proj.transform(np.r_[x+p,x+p,np.full(25,x),np.full(25,x+DX)],
                           np.r_[y-p*0,y-DX-p*0,y-p,y-p])
        return u.min()-extra,v.min()-extra,u.max()+extra,v.max()+extra
    j,i=np.meshgrid(np.arange(36)+.5,np.arange(36)+.5)
    return proj.transform(x+j*RES,y-i*RES)


def publish(df,name):
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT/(name+'.csv'),index=False,float_format='%.11g',lineterminator='\n')
