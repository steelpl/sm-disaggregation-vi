"""Read PGMN SMAP and raw ISMN data. No ISMN values enter the MATLAB fit."""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.io import loadmat, savemat

from fetch_hls import AREAS

# One-based indices in the global 406 x 964 SMAP EASE2 grid.
CELLS = {'TxSON': [(101, 218)], 'REMEDHUS': [(69, 468), (70, 468)]}
DX = 36032.220840584
N = 36
RES = DX / N
FC = Transformer.from_crs(4326, 6933, always_xy=True)


def corner(row, col):
    return (col-483)*DX, (204-row)*DX


def cell_path(root, row, col):
    return root / f'r{row:03d}c{col:03d}'


def extract(folder, data, area, row, col):
    a, b, _, _ = AREAS[area]
    days = pd.date_range(f'{a}-01-01', f'{b}-12-31', freq='D')
    cutoff = np.searchsorted(days.year, b)
    prod = data / 'PGMN_Gapfill_EASE36' / 'product_training_v1'
    original = data / 'AnalysisReady_SM_EASE36'
    grid = loadmat(prod/'grid.mat')
    x0, y0 = corner(row, col)
    ix = col-1, row-1
    lat, lon, phi = (grid[k][row-1, col-1] for k in ('lat', 'lon', 'phi'))
    np.testing.assert_allclose(FC.transform(lon, lat), (x0+DX/2, y0-DX/2),
                               atol=0.05, rtol=0)
    with (h5py.File(prod/'SM_SMAP_am_PGMN.mat') as pg,
          h5py.File(original/'SM_SMAP_am.mat') as raw,
          h5py.File(original/'scantime_SMAP_am.mat') as st):
        ymd = pg['dateYMD'][0].astype(int)
        assert np.array_equal(ymd, raw['dateYMD'][0])
        assert np.array_equal(ymd, st['dateYMD'][0])
        start = int(np.searchsorted(ymd, a*10000+101))
        sl = slice(start, start+len(days)), *ix
        stamps = ymd[sl[0]]
        assert np.array_equal(stamps, days.strftime('%Y%m%d').astype(int))
        enc, flag, obs, sec = (pg['sm_all'][sl], pg['source_flag'][sl],
                               raw['sm_all'][sl], st['scantime_all'][sl])
        assert pg['sm_all'].shape[1:] == (964, 406)
        assert pg['scaleFactor'][0, 0] == raw['scaleFactor'][0, 0] == 1000
        assert np.isin(flag, [0, 1, 2]).all()
        assert np.array_equal(enc == pg['fillValue'][0, 0], flag == 0)
        assert np.array_equal(obs != raw['fillValue'][0, 0], flag == 1)
        assert np.array_equal(enc[flag == 1], obs[flag == 1])
        sm = np.where(flag > 0, enc / 1000., np.nan)
        assert 0 < np.nanmin(sm) <= np.nanmax(sm) < phi < 1
        assert ((sec[flag == 1] >= 0) & (sec[flag == 1] < 86400)).all()
        # The original scan file has no timestamps on PGMN-only days.
        proxy = np.median(sec[:cutoff][flag[:cutoff] == 1])
        sec = np.where(flag == 1, sec, proxy)
    folder.mkdir(parents=True, exist_ok=True)
    savemat(folder/'coarse.mat', dict(sm=sm, flag=flag, ymd=stamps,
            nfit=float(cutoff), phi=float(phi), seconds=sec, resolution=RES,
            x0=x0, y0=y0, row=row, col=col), oned_as='column')
    print(area, row, col, 'phi, proxy UTC seconds', float(phi), proxy,
          'flags by period', [np.bincount(s, minlength=3).tolist()
                              for s in (flag[:cutoff], flag[cutoff:])], flush=True)


def read_network(root, area, ismn):
    """Keep G-flagged hours at the two times bracketing each AM target."""
    folders = {rc: cell_path(root/area, *rc) for rc in CELLS[area]}
    targets = {}
    for rc, path in folders.items():
        inp = loadmat(path/'coarse.mat', squeeze_me=True)
        sl = slice(int(inp['nfit']), None)
        date = pd.to_datetime(inp['ymd'][sl].astype(str), format='%Y%m%d')
        targets[rc] = date + pd.to_timedelta(inp['seconds'][sl], unit='s')
    obs = {rc: [] for rc in folders}
    inventory = []
    paths = sorted((ismn/area).glob('*/*_sm_*_0.050000_*.stm'))
    assert paths, f'Check the ISMN directory for {area}'
    for path in paths:
        with path.open(encoding='utf-8') as f:
            h = f.readline().split()
            assert h[4] == area and float(h[10]) in (0., .05) and float(h[11]) == .05
            station, lat, lon = h[6], float(h[7]), float(h[8])
            x, y = FC.transform(lon, lat)
            rc = (int(np.floor(203-y/DX))+1, int(np.floor(482+x/DX))+1)
            meta = dict(station=station, latitude=lat, longitude=lon,
                        row=rc[0], col=rc[1], file=path.name)
            inventory.append(meta)
            if rc not in folders:
                meta['reason'] = 'outside parent cells'
                continue
            x0, y0 = corner(*rc)
            i, j = int((y0-y)/RES), int((x-x0)/RES)
            assert 0 <= i < N and 0 <= j < N
            target = targets[rc]
            year = str(target[0].year)
            f.seek(0)
            hours = {}
            for line in f:
                if not line.startswith(year) or ' G ' not in line:
                    continue
                fields = line.split()
                if fields[13] != 'G':
                    continue
                assert fields[6] == station and fields[1].endswith(':00')
                assert (float(fields[7]), float(fields[8])) == (lat, lon)
                key = fields[0]+' '+fields[1]
                value = float(fields[12])
                if 0 <= value <= 1:
                    assert key not in hours
                    hours[key] = value
        def sample(idx):
            return np.array([hours.get(t, np.nan) for t in idx.strftime('%Y/%m/%d %H:%M')])
        lo, hi = target.floor('h'), target.ceil('h')
        w = np.asarray((target-lo)/pd.Timedelta('1h'))
        values = sample(lo)*(1-w) + sample(hi)*w
        good = int(np.isfinite(values).sum())
        meta.update(n_good=good, i=i, j=j, reason='matched' if good else 'no good hours')
        if good:
            obs[rc].append(pd.DataFrame(dict(date=target.normalize(), station=station,
                i=i, j=j, target_utc=target, observed=values)).dropna())
    pd.DataFrame(inventory).to_csv(root/area/'inventory_private.csv', index=False)
    for rc, records in obs.items():
        table = pd.concat(records, ignore_index=True)
        assert not table.duplicated(['station', 'date']).any()
        table.to_csv(folders[rc]/'ismn_private.csv', index=False)
        print(area, rc, 'stations, 1 km cells, station-days', table.station.nunique(),
              len(table[['i', 'j']].drop_duplicates()), len(table),
              table.date.min(), table.date.max(), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('base', type=Path)
    ap.add_argument('data_mat', type=Path)
    ap.add_argument('ismn', type=Path)
    args = ap.parse_args()
    for area, cells in CELLS.items():
        for row, col in cells:
            extract(cell_path(args.base/area, row, col), args.data_mat, area, row, col)
        read_network(args.base, area, args.ismn)


if __name__ == '__main__':
    main()
