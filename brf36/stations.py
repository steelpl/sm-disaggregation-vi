"""Private ISMN 5 cm cache on the analysis host."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import sys
import numpy as np
import pandas as pd
from pyproj import Transformer

OUT=Path(__file__).resolve().parent/'results'
DAYS=pd.date_range('2020-01-01','2024-12-31')
HOURS=pd.date_range(DAYS[0],periods=24*len(DAYS),freq='h')
DX=36032.220840584
PROJ=Transformer.from_crs(4326,6933,always_xy=True)
# Fixed list. Earlier records can supply training events even without test data.
NETS='SMOSMANIA REMEDHUS DWD TERENO CW3E RISMA HOBE TWENTE RSMN ARM OZNET TxSON FMI TAHMO FR_Aqui USCRN SCAN SNOTEL'.split()


def grid(lat,lon):
    x,y=PROJ.transform(lon,lat)
    return int(np.floor(203-y/DX))+1,int(np.floor(482+x/DX))+1


def inventory(ism,base):
    rows=[]
    def entry(file):
        with file.open('rb') as f:
            fields=f.readline().split()
            if len(fields)<15:return None
            f.seek(max(0,file.stat().st_size-4096))
            last=f.read().strip().splitlines()[-1].split()
        if not (float(fields[10])<=.051 and .049<=float(fields[11])<=.051):return None
        if last[0]<b'2020/' or fields[0]>=b'2025/':return None
        row,col=grid(*map(float,fields[7:9]))
        if not (1<=row<=406 and 1<=col<=964):return None
        return dict(network=file.parent.parent.name,station=file.parent.name,path=str(file.relative_to(ism)),
                    row=row,col=col,cell=row*1000+col)
    with ThreadPoolExecutor(6) as pool:
        for key in NETS:
            paths=sorted((ism/key).glob('*/*_sm_*_0.05*.stm'))
            rows.extend(x for x in pool.map(entry,paths) if x is not None)
            print('Inventory',key,len(rows),flush=True)
    df=pd.DataFrame(rows).sort_values(['network','station','path']).reset_index(drop=True)
    assert df.path.is_unique
    df.to_csv(base/'inventory_private.csv',index=False)
    print(df.groupby('network').agg(files=('cell','size'),stations=('station','nunique'),cells=('cell','nunique')).to_string())


def cache(ism,base):
    df=pd.read_csv(base/'inventory_private.csv',dtype={'station':str})
    dst=base/'hours'
    dst.mkdir(exist_ok=True)
    def scan(pair):
        j,row=pair
        file=dst/f'{j:05d}.npz'
        if file.exists():
            with np.load(file) as z:
                assert str(z['path'])==row.path
            return
        p=ism/row.path
        # One monotonically ordered UTC series per input file.
        x=pd.read_csv(p,sep=r'\s+',header=None,usecols=[0,1,12,13],dtype={0:str,1:str,13:str},encoding_errors='replace')
        x=x.loc[x[0].between('2020/01/01','2024/12/31')&(x[13]=='G')]
        v=pd.to_numeric(x[12],errors='coerce')
        ok=v.between(0,1)
        ts=pd.to_datetime(x[0][ok]+' '+x[1][ok],format='%Y/%m/%d %H:%M')
        ix=HOURS.get_indexer(ts)
        assert (ix>=0).all() and ts.is_unique,(row.network,j)
        tmp=file.with_suffix('.partial')
        with tmp.open('wb') as out:
            np.savez_compressed(out,ix=ix.astype('i4'),values=v[ok].to_numpy('f4'),path=row.path)
        tmp.replace(file)
    with ThreadPoolExecutor(5) as pool:
        for j,_ in enumerate(pool.map(scan,df.iterrows())):
            if j%50==0:print('Cached',j+1,'/',len(df),flush=True)
    print('All cached',len(df),flush=True)


if __name__=='__main__':
    base,ism=map(Path,sys.argv[1:3])
    base.mkdir(exist_ok=True,parents=True)
    OUT.mkdir(exist_ok=True)
    if not (base/'inventory_private.csv').exists():
        inventory(ism,base)
    cache(ism,base)
