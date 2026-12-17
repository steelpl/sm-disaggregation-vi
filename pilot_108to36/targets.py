"""Pool 3 by 3 native EASE2 cells. Export only the parent to the original solver."""
from pathlib import Path
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.io import loadmat, savemat

from acquire import BLOCKS
from inputs import DX, FC, corner

DAYS = pd.date_range('2022-01-01', '2024-12-31')
SPLIT = int((DAYS.year < 2024).sum())
RESULTS = Path(__file__).resolve().parent / 'results'


def extract(base, data):
    base.mkdir(exist_ok=True, parents=True)
    RESULTS.mkdir(exist_ok=True)
    prod = data / 'PGMN_Gapfill_EASE36' / 'product_training_v1'
    native = data / 'AnalysisReady_SM_EASE36' / 'SM_SMAP_am.mat'
    grid = loadmat(prod / 'grid.mat')
    report = []
    with h5py.File(prod / 'SM_SMAP_am_PGMN.mat') as pg, h5py.File(native) as raw:
        ymd = pg['dateYMD'][0].astype(int)
        assert np.array_equal(ymd, raw['dateYMD'][0])
        assert pg['scaleFactor'][0, 0] == raw['scaleFactor'][0, 0] == 1000
        k = int(np.searchsorted(ymd, 20220101))
        dates = ymd[k:k+len(DAYS)]
        assert np.array_equal(dates, DAYS.strftime('%Y%m%d').astype(int))
        for name, (r, c) in BLOCKS.items():
            folder = base / name
            folder.mkdir(exist_ok=True)
            x0, y0 = corner(r, c)
            sl = np.s_[k:k+len(DAYS), c-1:c+2, r-1:r+2]
            sec = np.s_[r-1:r+2, c-1:c+2]
            enc, flag, obs = [v[sl].transpose(0, 2, 1).reshape(len(DAYS), 9)
                              for v in (pg['sm_all'], pg['source_flag'], raw['sm_all'])]
            assert np.isin(flag, [1, 2]).all(), 'incomplete block'
            assert np.array_equal(obs != raw['fillValue'][0, 0], flag == 1)
            assert np.array_equal(enc[flag == 1], obs[flag == 1])
            lat, lon, phi = (grid[a][sec] for a in ('lat', 'lon', 'phi'))
            ii, jj = np.indices((3, 3))
            np.testing.assert_allclose(FC.transform(lon, lat),
                (x0 + DX*(jj+.5), y0 - DX*(ii+.5)), atol=.05, rtol=0)
            truth = enc.astype(float)/1000
            parent = truth.mean(1)
            bound = float(phi.mean())
            assert truth.min() >= 0 and (parent < bound).all() and np.isfinite(truth).all()
            savemat(folder / 'parent.mat', dict(sm=parent, phi=bound, nfit=float(SPLIT),
                    ymd=dates, x0=x0, y0=y0, dx=DX), oned_as='column')
            np.savez_compressed(folder / 'reference.npz', sm=truth, flag=flag,
                                lat=lat, lon=lon, theta=phi, ymd=dates)
            n = (flag == 1).sum(1)
            for yr in (2022, 2023, 2024):
                z = n[DAYS.year == yr]
                report.append(dict(block=name, row=r, col=c, year=yr, days=len(z),
                              all_native=(z == 9).sum(), mixed=((z < 9) & (z > 0)).sum(),
                              all_filled=(z == 0).sum(), native_pixels=z.sum(),
                              porosity=bound))
            print(name, 'complete. Parent range', parent.min(), parent.max(),
                  'native days 2024', (n[SPLIT:] == 9).sum(), flush=True)
    pd.DataFrame(report).to_csv(RESULTS / 'support.csv', index=False, float_format='%.6f')


if __name__ == '__main__':
    extract(Path(sys.argv[1]), Path(sys.argv[2]))
