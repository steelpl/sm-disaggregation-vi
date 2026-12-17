"""Subset the Spanish PTI-grid Iberia (v1) from the public THREDDS catalogue."""
from pathlib import Path
import sys
import requests
import numpy as np
import pandas as pd
from scipy.io import netcdf_file
from pyproj import Transformer
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'spatial_transfer'))
from prepare import weights
from inputs import corner, RES

URL = ('https://thredds.climate.ifca.es/thredds/ncss/grid/pti-clima/files/OBSERVATIONS/'
       'PTI-grid/Iberia/day/pr_PTI-grid_Iberia_day.nc')
QUERY = dict(var='pr',north=41.69,south=40.79,east=-5.15,west=-5.7,
             time_start='2022-11-29T00:00:00Z',time_end='2024-12-31T23:00:00Z',accept='netcdf')


def main(base):
    path = base/'pr_PTI_grid.nc'
    if not path.exists():
        res=requests.get(URL,params=QUERY,timeout=150)
        res.raise_for_status()
        assert res.content.startswith(b'CDF')
        path.write_bytes(res.content)
    with netcdf_file(path,'r',mmap=False) as ds:
        v=ds.variables
        assert ds.version==b'1.0' and v['time'].units.startswith(b'days since 1970-01-01')
        assert v['pr'].units==b'mm day-1' and v['pr'].dimensions==('time','latitude','longitude')
        p=v['pr'][:].astype(float)
        lat,lon=v['latitude'][:].copy(),v['longitude'][:].copy()
        dates=pd.to_datetime(v['time'][:].astype(float),unit='D')
        print(dates[[0,-1]],lat[[0,-1]],lon[[0,-1]],p.shape,np.nanmin(p),np.nanmax(p))
    dates=dates.normalize()
    # THREDDS can return one more time slice at the right boundary.
    keep=dates<=pd.Timestamp('2024-12-31')
    dates,p=dates[keep],p[keep]
    assert (dates==pd.date_range('2022-11-29','2024-12-31')).all()
    if lat[0]>lat[-1]:
        lat,p=lat[::-1],p[:,::-1,:]
    assert np.isfinite(p).all() and p.min()>=0 and p.max()<1500

    def edges(coords):
        np.testing.assert_allclose(np.diff(coords),.025,atol=1e-8)
        return np.r_[coords-.0125,coords[-1]+.0125]

    tr=Transformer.from_crs(4326,6933,always_xy=True)
    x=tr.transform(edges(lon),np.zeros(len(lon)+1))[0]
    y=tr.transform(np.zeros(len(lat)+1),edges(lat))[1]
    for r in (69,70):
        x0,y0=corner(r,468)
        wx=weights(x,x0+RES*np.arange(37)).toarray()
        wy=weights(y,y0-RES*np.arange(36,-1,-1)).toarray()[::-1]
        for w in (wx,wy):
            np.testing.assert_allclose(w.sum(1),1.)
        rain=wy@p@wx.T
        # A date is eligible only the following morning. Test another day's lag separately.
        end=dates+pd.Timedelta(days=1)
        np.savez_compressed(base/f'pti_r{r:03d}c468.npz',end=end.strftime('%Y%m%d').astype(int).values,
                            rain=rain.astype('f4'))
        print(r,rain.shape,rain.min(),rain.max(),rain.mean())


if __name__=='__main__':
    main(Path(sys.argv[1]))
