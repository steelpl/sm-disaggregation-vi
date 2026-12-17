"""Construct non-overlapping 3x3 SMAP windows and extract lagged MSWEP inputs."""
from pathlib import Path
import sys
import shutil
import h5py
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.sparse import csr_matrix
from pyproj import Transformer

from sites import SITES, OUT
from inputs import DX

DATES = pd.date_range('2020-01-01','2024-12-31')
YMD = DATES.strftime('%Y%m%d').astype(int).values
COVER = {'forest':[1,2,3,4,5], 'shrub':[6,7], 'savanna':[8,9],
         'grass':[10], 'wet':[11], 'crops':[12,14], 'urban':[13],
         'bare':[15,16], 'water':[0]}
SOIL = ['clay','sand','porosity','wilting']
TERRAIN = ['elevation','relief']
FIXED = SOIL+TERRAIN+list(COVER)


def weights(edges, target):
    # Exact separable overlap in equal-area projected metres.
    rows, cols, vals = [], [], []
    for r,(lo,hi) in enumerate(zip(target,target[1:])):
        j = np.where((edges[:-1] < hi) & (edges[1:] > lo))[0]
        w = np.minimum(edges[j+1],hi)-np.maximum(edges[j],lo)
        rows.extend([r]*len(j))
        cols.extend(j)
        vals.extend(w/(hi-lo))
    return csr_matrix((vals,(rows,cols)),shape=(len(target)-1,len(edges)-1))


def constants(resources, base, grid):
    f = next(resources.glob('SMAP_L4_SM_lmc_00000000T000000_Vv8011_001.h5'))
    fields = {}
    with h5py.File(f) as h:
        np.testing.assert_allclose(h['x'][:], (np.arange(3856)+.5-1928)*DX/4, atol=2.,rtol=0)
        np.testing.assert_allclose(h['y'][:], (812-.5-np.arange(1624))*DX/4, atol=2.,rtol=0)
        for name, key in zip(SOIL+['elevation'],['mwrtm_clay','mwrtm_sand','clsm_poros','clsm_wp','cell_elevation']):
            d = h['Land-Model-Constants_Data'][key]
            a = d[:].astype(float)
            a[a==d.attrs['_FillValue']] = np.nan
            print(key, np.nanmin(a), np.nanmax(a), d.attrs.get('units',''))
            fields[name] = a
    # Match the PGMN grid's double-precision porosity screen exactly.
    bad = ~((fields['porosity']>=.30)&(fields['porosity']<=.93))
    for v in fields.values():
        v[bad] = np.nan
    labels = loadmat(base/'cover.mat')['lc']
    assert labels.shape == (3600,7200) and labels.max()==16
    tr = Transformer.from_crs(4326,6933,always_xy=True)
    ex,_ = tr.transform(np.linspace(-180,180,7201),np.zeros(7201))
    _,ey = tr.transform(np.zeros(3601),np.linspace(90,-90,3601))
    wx = weights(ex, (np.arange(965)-482)*DX)
    wy = weights(-ey, (np.arange(407)-203)*DX)
    fixed = {}
    for k,a in fields.items():
        a = a.reshape(406,4,964,4)
        n = np.isfinite(a).sum((1,3))
        avg = np.nansum(a,axis=(1,3))/np.maximum(n,1)
        fixed[k] = np.where(n>=12,avg,np.nan)
        if k=='elevation':
            fixed['relief'] = np.sqrt(np.maximum(0,np.nansum(a*a,axis=(1,3))/np.maximum(n,1)-avg**2))
    valid = np.isfinite(fixed['porosity']) & np.isfinite(grid['phi'])
    np.testing.assert_allclose(fixed['porosity'][valid],grid['phi'][valid],atol=1.e-6)
    for k, classes in COVER.items():
        mask = np.isin(labels,classes).astype('f4')
        fixed[k] = (wx @ (wy @ mask).T).T
    a = np.stack([fixed[k] for k in FIXED],axis=-1)
    np.testing.assert_allclose(a[35:370,:,len(SOIL)+len(TERRAIN):].sum(2),1,atol=1.e-6)
    np.savez_compressed(base/'constants.npz',fixed=a, names=FIXED)
    return a


def extract(base,data,resources,scratch):
    base.mkdir(parents=True,exist_ok=True)
    scratch.mkdir(parents=True,exist_ok=True)
    prod = data/'PGMN_Gapfill_EASE36'/'product_training_v1'
    g = loadmat(prod/'grid.mat')
    if not (base/'constants.npz').exists():
        terrain = constants(resources,base,g)
    else:
        terrain = np.load(base/'constants.npz')['fixed']
    raw = scratch/'native.mat'
    if not raw.exists():
        shutil.copyfile(data/'AnalysisReady_SM_EASE36'/'SM_SMAP_am.mat',raw)
    # Anchor regular blocks at the global upper left. Special sites are separate.
    ii,jj = np.indices((135,321))
    i,j = (3*ii).ravel(),(3*jj).ravel()
    valid = (abs(g['lat'][i+1,j+1]) <= 55)
    i,j = i[valid],j[valid]
    for r,c in SITES.values():
        keep = (abs(i-(r-1))>=3) | (abs(j-(c-1))>=3)
        i,j = i[keep],j[keep]
    i = np.r_[np.array([r-1 for r,c in SITES.values()]),i]
    j = np.r_[np.array([c-1 for r,c in SITES.values()]),j]
    rr = i[:,None]+np.repeat(np.arange(3),3)
    cc = j[:,None]+np.tile(np.arange(3),3)
    fixed = terrain[rr,cc]
    good = np.isfinite(fixed).all((1,2))
    print('Complete environmental data',good.sum(),good[:len(SITES)])
    assert good[:len(SITES)].all()
    rr,cc,fixed = rr[good],cc[good],fixed[good]
    with h5py.File(raw) as h:
        assert np.array_equal(YMD,h['dateYMD'][0]) and h['scaleFactor'][0,0]==1000
        fill = h['fillValue'][0,0]
        sm = np.empty((len(rr),len(DATES),9),dtype='i2')
        for k in range(0,len(DATES),60):
            sl=slice(k,k+60)
            sm[:,sl] = h['sm_all'][sl][:,cc,rr].transpose(1,0,2)
    use = (sm!=fill).all(2)
    n = np.column_stack([use[:,DATES.year==y].sum(1) for y in range(2020,2025)])
    good = n.min(1)>=60
    print('Complete retrieval sample',good.sum(),n[:len(SITES)],flush=True)
    assert good[:len(SITES)].all()
    rr,cc,fixed = rr[good],cc[good],fixed[good]
    sm,use,n = sm[good],use[good],n[good]
    lat,lon = g['lat'][rr[:,4],cc[:,4]],g['lon'][rr[:,4],cc[:,4]]
    phi = g['phi'][rr,cc].astype(float).mean(1)
    assert np.isfinite(phi).all()
    # Disjoint coordinate windows used as spatial folds, not political boundaries.
    region = np.select([lon < -30, lon < 60, lon < 115],
          [np.where(lat>=14,'NA','SA'),np.where(lat>=36,'EU','AF'),np.full(len(rr),'AS')],
          default=np.where(lat<0,'AU','AS'))
    assert list(region[4:9])==list(SITES)[4:9]
    names = list(SITES)+['G'+str(u) for u in range(len(rr)-len(SITES))]
    inventory = pd.DataFrame(dict(name=names,region=region,row=rr[:,0]+1,col=cc[:,0]+1,
        lat=lat,lon=lon,**{f'n{2020+k}':n[:,k] for k in range(5)}))
    inventory.to_csv(base/'inventory.csv',index=False)
    print(inventory.groupby('region').size(),flush=True)
    np.savez(base/'blocks.npz',sm=sm,valid=use,phi=phi,fixed=fixed,ymd=YMD,rr=rr,cc=cc)
    # Forcing cache is the pre-existing area average of daily MSWEP, dated in UTC.
    # Do not read any PGMN-estimated moisture in this experiment.
    rain = np.full((len(rr),len(DATES),9),np.nan,dtype='f4')
    for year in range(2020,2025):
        for month in range(1,13):
            path = prod/'forcing'/f'{year}{month:02d}.h5'
            with h5py.File(path) as h:
                ix = np.searchsorted(YMD,h['dateYMD'][:])
                assert np.array_equal(YMD[ix],h['dateYMD'][:])
                rain[:,ix,:] = h['rain'][:][:,cc,rr].transpose(1,0,2)
        print('Rain',year,flush=True)
    assert np.isfinite(rain[:,:-1]).all() and np.nanmin(rain)>=0
    np.save(base/'rain.npy',rain)
    print('READY',rain.shape,flush=True)


if __name__=='__main__':
    extract(*map(Path,sys.argv[1:]))
