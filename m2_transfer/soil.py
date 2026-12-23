"""Transfer the M2 proxy unchanged. Identify cells where it is undefined."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import rasterio as rio
from scipy.io import loadmat

from archive import save
from screen import corner, DX

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'simple_offsets'))
from retention import NAME, check
from rasterio.warp import reproject, Resampling


def main(b):
    rows = []
    meta = pd.read_csv(b/'inventory_private.csv')
    with rio.open(check(b.parent/'simple_offsets'/NAME)) as src:
        assert src.tags()['Mapped_units']=='10-3cm3cm-3'
        for c,g in meta.groupby('cell'):
            v = loadmat(b/f'source_{c}_private.mat',simplify_cells=True)
            phi = float(v['phi'])
            expected = rio.transform.from_origin(*corner(c),DX/36,DX/36)
            out = np.full((36,36),np.nan)
            reproject(rio.band(src,1),out,dst_crs='EPSG:6933',dst_transform=expected,
                      dst_nodata=np.nan,src_nodata=src.nodata,resampling=Resampling.average)
            f = out.ravel()/1000.
            mask = np.isfinite(f)
            old = b.parent/'simple_offsets'/f'grids_{c}.npz'
            if old.exists():
                with np.load(old) as legacy:
                    np.testing.assert_array_equal(mask,legacy['mask'])
                    np.testing.assert_allclose(f[mask],legacy['f'][mask],atol=1.e-12,rtol=0)
            d = phi-f
            status = 'complete'
            if not mask.all():
                status = 'supplement' if mask.mean()>=.99 and mask[g.pixel].all() else 'incomplete_map'
                f[~mask] = f[mask].mean()
                d = phi-f
            if d.min()<=0:
                status = 'nonpositive_deficit'
            if status in ('complete','supplement'):
                z = float(v['Z'])*d.mean()/d
                assert abs(1/np.mean(1/z)-v['Z'])<1.e-10
                np.savez_compressed(b/f'depth_{c}_private.npz',retention=f,depth=z,mask=mask)
            else:
                z = np.full(1296,np.nan)
            rows.append(dict(network=g.network.iloc[0],cell=c,status=status,
                             mapped=int(mask.sum()),phi=phi,Z=v['Z'],F_min=f.min(),F_mean=f.mean(),
                             F_max=f.max(),nonpositive_deficit=int((d<=0).sum()),
                             z_min=z.min(),z_median=np.median(z),z_max=z.max()))
    save('depth',rows)
    print(pd.DataFrame(rows).status.value_counts())


if __name__=='__main__':
    main(Path(sys.argv[1]))
