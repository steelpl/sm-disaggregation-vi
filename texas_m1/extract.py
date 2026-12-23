"""Read the archived M36 physics and its native training inputs at r101c218."""
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.io import savemat

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'


def extract(base):
    base.mkdir(parents=True, exist_ok=True)
    pg = base.parent.parent/'PGMN_Gapfill_EASE36'/'product_training_v1'
    with ZipFile(pg/'PGMN_NC_training_source.zip') as z:
        for name in ['nc_config.m', 'nc_read_patch.m', 'nc_fit_wbm.m']:
            current = (HERE.parent.parent/'PGMN'/'nc_training'/name).read_bytes()
            assert current.replace(b'\r', b'') == z.read('nc_training/'+name).replace(b'\r', b'')
    # HDF5 dimensions in the MATLAB archive are [time, column, row].
    patches = []
    for first in (49, 97):
        path = pg/'SMAP_am'/f'r{first:03}_c193'/'physics.mat'
        row, col = 101-first, 218-193
        with h5py.File(BytesIO(path.read_bytes())) as f:
            assert f['fit/mask'][col, row] == 1
            p = {k: f['fit/'+k][col, row] for k in ('Z', 'alpha', 'beta')}
            p['archive'] = f['wbm'][:, col, row]
            patches.append(p)
    for k, v in patches[0].items():
        np.testing.assert_allclose(v, patches[1][k], atol=1.e-7, rtol=0)
    old = base.parent/'brf36'
    with np.load(old/'sm_private.npz') as sm, np.load(old/'rain_private.npz') as pr:
        assert np.array_equal(sm['cells'], pr['cells'])
        j = np.flatnonzero(sm['cells'] == 101218).item()
        source, sec, flag = (sm[k][:, j] for k in ('sm', 'sec', 'flag'))
        phi = sm['phi'][j]
        rain = pr['precip'][:, j]
        dates = pd.date_range('2019-12-31', '2024-12-31')
        assert np.array_equal(pr['stamp'], dates.strftime('%Y%m%d').astype(int))
        # All native observations here map to the following UTC midnight.
        assert np.all(sec[flag == 1] >= 43200)
        y = np.r_[np.nan, np.where(flag == 1, source, np.nan)].astype('f4')
        assert len(y) == len(rain) == len(p['archive'])
    savemat(base/'source_private.mat', dict(y=y, rain=rain, phi=phi, depth=p['Z'],
            alpha=p['alpha'], beta=p['beta'], archive=p['archive']), oned_as='column')
    print('Overlapping patches checked', p['Z'], p['alpha'], p['beta'], phi)


if __name__ == '__main__':
    extract(Path(sys.argv[1]))