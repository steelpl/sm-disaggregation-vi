"""Recover each local WBM training series and match ISMN using the AM scan clock."""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import os
import re
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.io import savemat

from archive import DATES, save
from screen import ALL, IX, folders

HERE = Path(__file__).resolve().parent
HOURS = pd.date_range(DATES[0],periods=24*len(DATES),freq='h')


def regional_inputs(b, cells):
    prod = b.parent.parent/'PGMN_Gapfill_EASE36'/'product_training_v1'
    with ZipFile(prod/'PGMN_NC_training_source.zip') as z:
        for name in ['nc_config.m','nc_read_patch.m','nc_fit_wbm.m']:
            current = (HERE.parent.parent/'PGMN'/'nc_training'/name).read_bytes()
            assert current.replace(b'\r',b'') == z.read('nc_training/'+name).replace(b'\r',b'')
    p = {}
    for folder in sorted((prod/'SMAP_am').glob('r*_c*')):
        first,last = map(int,re.findall(r'\d+',folder.name))
        use = [c for c in cells if 0<=c//1000-first<64 and 0<=c%1000-last<64]
        path = folder/'physics.mat'
        if not use or not path.exists():
            continue
        with h5py.File(BytesIO(path.read_bytes())) as f:
            for c in use:
                i,j = c%1000-last,c//1000-first
                if not f['fit/mask'][i,j]:
                    continue
                q = {k:f['fit/'+k][i,j] for k in ['Z','alpha','beta']}
                q['archive'] = f['wbm'][:,i,j]
                if c in p:
                    for key in q:
                        np.testing.assert_allclose(q[key],p[c][key],rtol=0,atol=1.e-7)
                p[c] = q
    assert set(p)==set(cells)
    data = {}
    for folder in folders(b):
        with np.load(folder/'sm_private.npz') as ss, np.load(folder/'rain_private.npz') as rr:
            np.testing.assert_array_equal(ss['cells'],rr['cells'])
            np.testing.assert_array_equal(rr['stamp'],np.r_[20191231,ALL.strftime('%Y%m%d').astype(int)])
            for j,c in enumerate(ss['cells']):
                if c not in p:
                    continue
                sm, flag, sec = [ss[k][:,j] for k in ('sm','flag','sec')]
                phi = float(ss['phi'][j])
                assert (sec[flag==1]>=43200).all() and np.isin(flag[IX],[1,2]).all()
                fill_clock = np.median(sec[(flag==1)&(ALL<='2022-05-31')])
                clock = np.where(flag==1,sec,fill_clock)[IX]
                assert clock.min()>=11*3600 and clock.max()<23*3600
                y = np.r_[np.nan,np.where(flag==1,sm,np.nan)].astype('f4')
                item = dict(y=y,rain=rr['precip'][:,j],phi=phi,parent=sm[IX],flag=flag[IX],sec=clock)
                if c in data:
                    for key in item:
                        np.testing.assert_array_equal(data[c][key],item[key])
                data[c] = item
    assert set(data)==set(cells)
    for cell,item in data.items():
        savemat(b/f'source_{cell}_private.mat',dict(**p[cell],**item,cell=int(cell)),oned_as='column')
    print('Archived physics checked for',len(p),'parents',flush=True)
    return data


def observations(b, meta, data):
    base = Path(os.environ['ISMN_ROOT'])
    def read(row):
        f = base/row.path
        with f.open('rb') as handle:
            v = handle.readline().split()
            assert .049<=float(v[11])<=.051 and float(v[10])<=.051
            np.testing.assert_allclose([float(v[7]),float(v[8])],[row.lat,row.lon],rtol=0,atol=1.e-6)
        a = pd.read_csv(f,sep=r'\s+',header=None,usecols=[0,1,12,13],dtype={0:str,1:str,13:str},
                        encoding_errors='replace')
        a = a[a[0].between('2021/01/01','2024/09/30')&(a[13]=='G')]
        t = pd.to_datetime(a[0]+' '+a[1],format='%Y/%m/%d %H:%M')
        assert t.is_unique
        ix = HOURS.get_indexer(t)
        assert ix.min(initial=0)>=0
        h = np.full(len(HOURS),np.nan)
        x = pd.to_numeric(a[12],errors='coerce')
        h[ix] = x.where(x.between(0,1))
        target = np.arange(len(DATES))*24 + data[row.cell]['sec']/3600.
        u,w = np.floor(target).astype(int),np.ceil(target).astype(int)
        return h[u]+(target-u)*(h[w]-h[u])
    with ThreadPoolExecutor(6) as pool:
        obs = np.stack(list(pool.map(read,meta.itertuples())))
    rows = []
    for c,g in meta.groupby('cell'):
        vals,px,tiles,sites = [],[],[],[]
        for station,q in g.groupby('station'):
            z = obs[q.index]
            n = np.isfinite(z).sum(0)
            vals.append(np.nansum(z,0)/np.where(n>0,n,np.nan))
            px.append(q.pixel.iloc[0])
            tiles.append(q.tile.iloc[0])
            sites.append(station)
        y = np.array(vals).T
        np.savez_compressed(b/f'obs_{c}_private.npz',y=y,pixel=px,tile=tiles,station=np.array(sites,dtype=str),
                            sec=data[c]['sec'],parent=data[c]['parent'],flag=data[c]['flag'],
                            date=DATES.strftime('%Y%m%d').to_numpy(dtype=int))
        rows.append(dict(network=g.network.iloc[0],cell=c,files=len(g),stations=len(vals),
                         min_utc=data[c]['sec'].min()/3600,max_utc=data[c]['sec'].max()/3600,
                         valid_hours_matched=int(np.isfinite(y).sum())))
    save('sampling',rows)
    print('Collocated',len(meta),'files with original morning times',flush=True)


if __name__=='__main__':
    base = Path(sys.argv[1])
    meta = pd.read_csv(base/'inventory_private.csv',dtype={'station':str})
    data = regional_inputs(base,meta.cell.unique())
    observations(base,meta,data)
