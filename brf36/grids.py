"""Sample the remote M36 product, forcing, scan times and physics at ISMN cells."""
from pathlib import Path
from io import BytesIO
import re
import sys
import numpy as np
import pandas as pd
import h5py
from scipy.io import loadmat
from stations import DAYS, grid

STAMP=DAYS.strftime('%Y%m%d').astype(int).to_numpy()


def h5(path):
    # Bulk reads avoid thousands of small network file requests.
    return h5py.File(BytesIO(path.read_bytes()),'r')


def read_planes(dataset,c,r):
    return np.vstack([dataset[j:j+31][:,c,r] for j in range(0,len(DAYS),31)])


def collect(base,prod):
    cells=np.unique(pd.read_csv(base/'inventory_private.csv').cell)
    r,c=cells//1000-1,cells%1000-1
    meta=loadmat(prod/'grid.mat')
    for i,j in zip(r,c):
        assert grid(meta['lat'][i,j],meta['lon'][i,j])==(i+1,j+1)
    fixed=dict(lat=meta['lat'][r,c],lon=meta['lon'][r,c],phi=meta['phi'][r,c])
    def save(name,**kw):
        np.savez_compressed(base/(name+'_private.npz'),cells=cells,**kw)
    fn=base/'sm_private.npz'
    if not fn.exists():
        with h5(prod/'SM_SMAP_am_PGMN.mat') as f:
            np.testing.assert_array_equal(f['dateYMD'][0],STAMP)
            assert f['scaleFactor'][0,0]==1000
            sm=read_planes(f['sm_all'],c,r)
            flag=read_planes(f['source_flag'],c,r)
            assert np.isin(flag,[0,1,2]).all()
            assert np.array_equal(sm==f['fillValue'][0,0],flag==0)
            sm=np.where(flag>0,sm/1000.,np.nan)
            print('Merged cells',len(cells),'native',np.sum(flag==1),'fills',np.sum(flag==2),flush=True)
        with h5(prod.parent.parent/'AnalysisReady_SM_EASE36'/'scantime_SMAP_am.mat') as f:
            np.testing.assert_array_equal(f['dateYMD'][0],STAMP)
            sec=read_planes(f['scantime_all'],c,r)
            assert np.all((sec[flag==1]>=0)&(sec[flag==1]<86400))
        save('sm',sm=sm,flag=flag,sec=sec,**fixed)
    if not (base/'rain_private.npz').exists():
        data=[]
        for j,date in enumerate(pd.date_range('2019-12-01','2024-12-01',freq='MS')):
            with h5(prod/'forcing'/f'{date:%Y%m}.h5') as f:
                data.append((np.asarray(f['dateYMD']).ravel().astype(int),f['rain'][:][:,c,r]))
            if j%10==0:print('MSWEP',date.date(),flush=True)
        stamp=np.concatenate([a for a,_ in data])
        rain=np.vstack([a for _,a in data])
        np.testing.assert_array_equal(stamp,np.r_[20191231,STAMP])
        print('Rain range',np.nanmin(rain),np.nanmax(rain),flush=True)
        save('rain',precip=rain,stamp=stamp)
    if not (base/'physics_private.npz').exists():
        v=np.full((len(DAYS)+1,len(cells)),np.nan,dtype='f4')
        seen=np.zeros(len(cells),dtype=int)
        for folder in sorted((prod/'SMAP_am').glob('r*_c*')):
            first,last=map(int,re.findall(r'\d+',folder.name))
            s=np.flatnonzero((r>=first-1)&(r<first+63)&(c>=last-1)&(c<last+63))
            if not len(s) or not (folder/'physics.mat').exists():continue
            with h5(folder/'physics.mat') as f:
                field=f['wbm'][:]
                a=field[:,c[s]+1-last,r[s]+1-first]
            assert len(a)==len(DAYS)+1
            use=(np.isfinite(a).sum(0)>1000)
            s=s[use]
            a=a[:,use]
            prev=seen[s]>0
            if prev.any():
                np.testing.assert_allclose(v[:,s[prev]],a[:,prev],atol=1.e-5,rtol=1.e-5)
            v[:,s]=a
            seen[s]+=1
            print(folder.name,'WBM coverage',np.sum(seen>0),flush=True)
        save('physics',wbm=v,seen=seen)
    for key in ['sm','rain','physics']:
        with np.load(base/(key+'_private.npz')) as d:
            np.testing.assert_array_equal(d['cells'],cells)
    print('Complete',len(cells),'cells',flush=True)


if __name__=='__main__':
    collect(Path(sys.argv[1]),Path(sys.argv[2]))
