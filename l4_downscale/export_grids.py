"""Georeference the three comparison fields, keeping every raster on the remote data drive."""
import sys
import rasterio as rio
from rasterio.transform import from_origin
from shared import sample,calendar,Path,np,write
from study import extent,DX


def main(b):
    records = []
    for s in sample(b).itertuples():
        c = s.cell
        x,y = extent(c)
        dates = calendar(s.year)[31:]
        transform = from_origin(x,y,DX/36,DX/36)
        target = np.load(b/f'parents_{c}.npz')
        good = target['good']
        for model in ['common','multi_rain','multi_rate']:
            path = b/'geotiff'/model/f'{c}_{s.year}_AM.tif'
            path.parent.mkdir(exist_ok=True,parents=True)
            with np.load(b/f'grids_{c}.npz') as z:
                source = z[model].reshape(len(dates),36,36)
            field = np.where(np.isfinite(source),source,-9999.).astype('float32')
            with rio.open(path,'w',driver='GTiff',width=36,height=36,count=len(dates),
                          crs='EPSG:6933',transform=transform,dtype='float32',nodata=-9999.,
                          compress='DEFLATE',predictor=3) as ds:
                ds.write(field)
                ds.update_tags(model=model,units='m3/m3',grid='EASE2 36 km divided by 36',
                               parent='AM SMAP L3 with PGMN fills')
                for j,day in enumerate(dates,1):
                    ds.set_band_description(j,day.date().isoformat())
                    ds.update_tags(j,source=int(target['flag'][j-1]),valid=int(good[j-1]))
            with rio.open(path) as ds:
                assert ds.crs.to_epsg()==6933 and ds.transform.almost_equals(transform)
                assert ds.descriptions==tuple(dates.strftime('%Y-%m-%d'))
                decoded = ds.read(masked=True).filled(np.nan).astype(float)
                np.testing.assert_allclose(decoded,source,atol=2e-8,rtol=0,equal_nan=True)
                err = abs(decoded[good].mean((1,2))-target['m'][good]).max()
                assert err<2.e-8
            records.append(dict(site=s.site,year=s.year,method=model,bands=len(dates),
                                valid_days=good.sum(),spacing_m=DX/36,float32_closure=err))
        print(s.site,'three rasters verified')
    write(records,'rasters')


if __name__=='__main__':
    main(Path(sys.argv[1]))
