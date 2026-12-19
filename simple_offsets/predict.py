"""One static map and a daily mean. Never read ISMN or meteorological predictors."""
import sys
import rasterio as rio
from rasterio.warp import reproject, Resampling
from panel import Path, np, DAYS, DX, extent, panel, project, save, summer, eligible
from retention import NAME, check

METHODS = ['offset','ratio']


def predict(m, f, phi):
    """All pixels have the same area. Shift and cap only where necessary."""
    deviation = f - f.mean()
    for scale in (np.ones(len(m)), m/f.mean()):
        x = m[:, None] + scale[:, None]*deviation
        hit = (x.min(1) < 0) | (x.max(1) > phi)
        for i in np.where(hit)[0]:
            x[i] = project(x[i], m[i], phi)
        yield x, hit


def transform(c):
    return rio.transform.from_origin(*extent(c), DX/36, DX/36)


def field(d, c):
    z = np.full((36, 36), np.nan)
    reproject(rio.band(d,1), z, dst_crs='EPSG:6933', dst_transform=transform(c),
              dst_nodata=np.nan, src_nodata=d.nodata, resampling=Resampling.average)
    z = z.ravel()/1000.
    mask = np.isfinite(z)
    assert mask.any() and z[mask].min() > 0 and z[mask].max() < 1
    z[~mask] = z[mask].mean()
    return z, mask


def export(b, s, name, x, ix):
    p = b/f'{s.cell}_{s.year}_{name}.tif'
    with rio.open(p,'w', driver='GTiff', dtype='float32', crs='EPSG:6933',
                  transform=transform(s.cell), width=36, height=36, count=len(x),
                  interleave='band', nodata=-9999., compress='deflate', predictor=3) as ds:
        ds.write(np.where(np.isfinite(x),x,-9999.).reshape(-1,36,36).astype('float32'))
        ds.descriptions = tuple(DAYS[ix].strftime('%Y-%m-%d'))
        ds.update_tags(method=name, units='m3/m3', layer=NAME, parent='PGMN gap-filled SMAP L3 AM')


def main(b):
    records = []
    sources = {}
    with rio.open(check(b/NAME)) as d:
        assert d.tags()['Mapped_units']=='10-3cm3cm-3'
        for s in panel(b):
            key = 'brf36' if s.role=='extension' else 'independent_recovery/subset'
            if key not in sources:
                with np.load(b.parent/key/'sm_private.npz') as f:
                    sources[key] = {k:f[k] for k in ['cells','sm','flag','phi']}
            src = sources[key]
            j, = np.where(src['cells']==s.cell)[0]
            ix = summer(s.year)
            m, flag, phi = src['sm'][ix,j], src['flag'][ix,j], float(src['phi'][j])
            keep = eligible(m,phi,flag)
            f, mask = field(d,s.cell)
            out = dict(m=m, ix=ix, phi=phi, keep=keep, flag=flag, f=f, mask=mask)
            for method, (z,hit) in zip(METHODS, predict(m[keep], f, phi), strict=True):
                err = np.abs(z.mean(1)-m[keep]).max()
                assert err < 1.e-12 and z.min() >= 0 and z.max() <= phi
                x = np.full((len(ix),len(f)), np.nan)
                x[keep] = z
                out[method] = x
                export(b,s,method,x,ix)
                records.append(dict(group=s.role,site=s.site,method=method,valid_days=keep.sum(),
                                    native=((flag==1)&keep).sum(),filled=((flag==2)&keep).sum(),
                                    map_pixels=mask.sum(),map_sd=f.std(),bounded_days=hit.sum(),
                                    mean_error=err,output_min=z.min(),output_max=z.max()))
            np.savez_compressed(b/f'grids_{s.cell}.npz', **out)
            print(s.site, mask.sum(), keep.sum(), flush=True)
    save(records, 'grids')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
