"""Collocate daily precipitation over the Texas parent on equal-area 1 km cells."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from pyproj import Transformer
from rasterio import Affine

from fetch import DATES as RAIN_DATES, url
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'fine_recovery'))
from maps import pool9
from inputs import RES, corner
from prepare import weights, DATES as ARCHIVE_DATES
from mrms import one

PARENT='r101c218'
X,Y=corner(101,218)
I,J=np.indices((36,36))
TILE=((I//9)*4+J//9).ravel()
PRODUCTS=['P0','P1','P2','P3','MRMS9','MSWEP_center']
EVAL=pd.date_range('2022-01-01','2022-12-31')


def average(raw,lon,lat):
    """Input columns from west to east, rows from north to south."""
    tr=Transformer.from_crs(4326,6933,always_xy=True)
    x=tr.transform(lon,np.zeros(len(lon)))[0]
    y=tr.transform(np.zeros(len(lat)),lat[::-1])[1]
    wx=weights(x,X+RES*np.arange(37)).toarray()
    wy=weights(y,Y-RES*np.arange(36,-1,-1)).toarray()[::-1,::-1]
    for w in (wx,wy):
        assert w.min()>=0
        np.testing.assert_allclose(w.sum(1),1.,atol=1.e-9,rtol=0)
    v=wy@raw@wx.T
    return v.reshape(len(raw),-1)


def mswep(base):
    # Restore the original 0.1-degree values from the previous centre-sampled archive.
    a=np.load(base.parent/'spatial_transfer'/(PARENT+'_aux.npz'))
    t=ARCHIVE_DATES.get_indexer(RAIN_DATES)
    assert t.min()>=0
    centre=a['rain'][t].astype(float)
    xy=Transformer.from_crs(6933,4326,always_xy=True)
    lon,lat=xy.transform(X+(J+.5)*RES,Y-(I+.5)*RES)
    ii,jj=np.floor((90-lat)*10).astype(int),np.floor((180+lon)*10).astype(int)
    rows,ir=np.unique(ii[:,0],return_index=True)
    cols,ic=np.unique(jj[0,:],return_index=True)
    assert (np.diff(rows)==1).all() and (np.diff(cols)==1).all()
    native=centre[:,ir,:][:,:,ic]
    np.testing.assert_array_equal(native[:,ii-rows.min(),jj-cols.min()],centre)
    x=-180+(cols.min()+np.arange(len(cols)+1))/10
    y=90-(rows.min()+np.arange(len(rows)+1))/10
    print('Native MSWEP window',native.shape,x[[0,-1]],y[[0,-1]])
    return average(native,x,y),centre.reshape(len(centre),-1)


def chelsa(base):
    files=pd.read_csv(base/'chelsa_inventory.csv')
    assert files.source.tolist()==[url(d) for d in RAIN_DATES]
    stack=[]
    for d in RAIN_DATES:
        with np.load(base/'chelsa'/f'{d:%Y%m%d}.npz') as src:
            assert str(src['date'])==str(d.date()) and str(src['source'])==url(d)
            g=Affine(*src['transform'])
            if not stack:first=g
            assert first.almost_equals(g,precision=1.e-8) and g.b==g.d==0
            stack.append(src['raw'].astype(float)*float(src['scale']))
    data=np.stack(stack)
    lon=g.c+np.arange(data.shape[2]+1)*g.a
    lat=g.f+np.arange(data.shape[1]+1)*g.e
    print('Native CHELSA window',data.shape,lon[[0,-1]],lat[[0,-1]])
    return average(data,lon,lat)


def rain(base):
    # The MRMS archive is indexed by the END of the 24-hour interval at 00 UTC.
    prev=np.load(base.parent/'fine_recovery'/'mrms.npz')
    ends=pd.to_datetime(prev['end'].astype(str),format='%Y%m%d')
    np.testing.assert_array_equal(ends,RAIN_DATES[:-1]+pd.Timedelta(days=1))
    folder=base/'mrms'
    folder.mkdir(exist_ok=True)
    last=one(RAIN_DATES[-1]+pd.Timedelta(days=1),folder)
    p2=np.concatenate([prev['rain'].astype(float),last[None,:,:]]).reshape(len(RAIN_DATES),-1)
    p0,centre=mswep(base)
    p1=chelsa(base)
    fields=dict(P0=p0,P1=p1,P2=p2,P3=pool9(p1,TILE),MRMS9=pool9(p2,TILE),
                MSWEP_center=centre)
    for name,f in fields.items():
        assert f.shape==(len(RAIN_DATES),1296) and np.isfinite(f).all()
        assert f.min()>=0 and f.max()<1000
        print(name,round(f.mean(),4),round(f.max(),4),flush=True)
    for fine,coarse in [('P1','P3'),('P2','MRMS9')]:
        for k in range(16):
            take=TILE==k
            np.testing.assert_allclose(fields[fine][:,take].mean(1),fields[coarse][:,take].mean(1),
                                       atol=1.e-10,rtol=0)
    np.savez_compressed(base/'rain_1km.npz',days=RAIN_DATES.strftime('%Y%m%d').astype(int).values,**fields)
    return fields


def load_rain(base):
    with np.load(base/'rain_1km.npz') as f:
        np.testing.assert_array_equal(f['days'],RAIN_DATES.strftime('%Y%m%d').astype(int).values)
        return {k:f[k] for k in PRODUCTS}


if __name__=='__main__':
    rain(Path(sys.argv[1]))
