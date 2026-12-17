"""Aggregate HLS-VI by pixel centre and make daily, split-safe NDVI fields."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio
from rasterio.windows import Window
from scipy.io import loadmat, savemat

from inputs import CELLS, N, RES, corner, cell_path


def file_path(root, scene, key):
    return root / 'hls' / getattr(scene, key).rsplit('/', 1)[1]


def route(folder, scenes, row, col):
    """Use one tile per fine cell, choosing the largest margin to tile edges."""
    x0, y0 = corner(row, col)
    rr, cc = np.indices((N, N))
    epsgs = set(32600+int(t[1:3]) for t in scenes.tile.unique())
    assert len(epsgs) == 1
    epsg, = epsgs
    fwd = Transformer.from_crs(6933, epsg, always_xy=True)
    inv = Transformer.from_crs(epsg, 6933, always_xy=True)
    u, v = fwd.transform(x0+RES*(cc+.5), y0-RES*(rr+.5))
    tiles = {}
    margins = []
    for s in scenes.drop_duplicates('tile').itertuples():
        with rasterio.open(file_path(folder, s, 'NDVI')) as ds:
            assert ds.res == (30., 30.) and ds.transform.b == ds.transform.d == 0
            assert np.isclose(ds.crs.to_dict()['zone'], epsg % 100)
            left, bottom, right, top = ds.bounds
            margins.append(np.minimum.reduce([u-left, right-u, v-bottom, top-v]))
            tiles[s.tile] = ds.transform
    assert np.min(np.max(margins, axis=0)) > 1000, 'partial coverage at tile edge'
    owner = np.argmax(margins, axis=0)
    routes = {}
    for k, (tile, affine) in enumerate(tiles.items()):
        keep = owner == k
        if not keep.any():
            continue
        jj, ii = ~affine * (u[keep], v[keep])
        c0, c1 = int(jj.min())-35, int(jj.max())+36
        r0, r1 = int(ii.min())-35, int(ii.max())+36
        window = Window(c0, r0, c1-c0, r1-r0)
        c, r = np.meshgrid(np.arange(c0, c1)+.5, np.arange(r0, r1)+.5)
        x, y = inv.transform(*(affine * (c, r)))
        j = np.floor((x-x0)/RES).astype(int)
        i = np.floor((y0-y)/RES).astype(int)
        here = (i >= 0) & (i < N) & (j >= 0) & (j < N)
        here[here] &= keep[i[here], j[here]]
        ind = (i[here]*N+j[here]).ravel()
        count = np.bincount(ind, minlength=N*N)
        assert np.all((count[keep.ravel()] > 1060) & (count[keep.ravel()] < 1160))
        routes[tile] = affine, window, here, ind, count
    return routes


def aggregate(folder, s, routes):
    affine, window, here, ind, count = routes[s.tile]
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR'):
        with (rasterio.open(file_path(folder, s, 'NDVI')) as d,
              rasterio.open(file_path(folder, s, 'Fmask')) as q):
            assert d.transform == q.transform == affine and d.crs == q.crs
            assert d.scales[0] == 1e-4 and d.offsets[0] == 0 and q.nodata == 255
            nd = d.read(1, window=window)[here]
            mask = q.read(1, window=window)[here]
            valid = ((nd != d.nodata) & (nd >= -10000) & (nd <= 10000)
                     & ((mask & 63) == 0) & ((mask >> 6) < 3))
    n = np.bincount(ind[valid], minlength=N*N)
    total = np.bincount(ind[valid], nd[valid], minlength=N*N)
    use = (n > 0) & (n >= 0.5*count) & (total > 0)
    vi = np.full(N*N, np.nan)
    vi[use] = total[use]*1e-4/n[use]
    return vi, n


def interpolate(acq, values, nfit, nday):
    vi = np.empty((nday, N*N), dtype='f4')
    age = np.empty_like(vi, dtype='i2')
    gaps = np.zeros((2, N*N), dtype='i2')
    for p in range(N*N):
        good = np.isfinite(values[:, p])
        # Exclude pixels that never have sufficient clear land in calibration.
        # A test-year shortfall alone cannot change the calibration mask.
        if (good & (acq < nfit)).sum() < 4:
            vi[:, p] = np.nan
            age[:, p] = -1
            gaps[:, p] = [(good & (acq < nfit)).sum(), (good & (acq >= nfit)).sum()]
            continue
        # No test-year VI is allowed in calibration or warm-up.
        for ix, (left, right) in enumerate(((0, nfit), (nfit, nday))):
            use = good & (acq < right)
            times, vals = acq[use], values[use, p]
            gaps[ix, p] = (times >= left).sum()
            if gaps[ix, p] < 4:
                raise ValueError(f'Insufficient VI observations at pixel {p}, split {ix}')
            t = np.arange(left, right)
            vi[left:right, p] = np.interp(t, times, vals)
            age[left:right, p] = np.abs(t[:, None]-times).min(axis=1)
    land = gaps[0] >= 4
    assert land.any() and np.isnan(vi[:, ~land]).all()
    assert np.isfinite(vi[:, land]).all() and np.nanmin(vi) > 0 and np.nanmax(vi) <= 1
    return vi, age, gaps


def cube(a):
    return a.reshape(-1, N, N).transpose(1, 2, 0)


def build(root, area, row, col):
    folder = root / area
    cell = cell_path(folder, row, col)
    d = loadmat(cell/'coarse.mat', squeeze_me=True)
    days = pd.to_datetime(d['ymd'].astype(str), format='%Y%m%d')
    scenes = pd.read_csv(folder/'scenes.csv', parse_dates=['date'])
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR'):
        routes = route(folder, scenes, row, col)
    scenes = scenes[scenes.tile.isin(routes)].sort_values(['date', 'tile'])
    print(cell.name, 'scenes', len(scenes), 'tile pixels',
          {t: int((r[-1] > 0).sum()) for t, r in routes.items()}, flush=True)
    with ThreadPoolExecutor(3) as pool:
        jobs = [pool.submit(aggregate, folder, s, routes) for s in scenes.itertuples()]
        values, valid = map(np.stack, zip(*(job.result() for job in jobs)))
    acq = days.get_indexer(scenes.date)
    assert (acq >= 0).all()
    # Different tiles observed the same day have disjoint pixel ownership.
    scene_stats = scenes[['scene', 'date', 'cloud']].copy()
    scene_stats['n_valid_1km'] = np.isfinite(values).sum(axis=1)
    scene_stats.to_csv(cell/'scene_coverage.csv', index=False)
    vi, age, support = interpolate(acq, values, int(d['nfit']), len(days))
    savemat(cell/'vi.mat', dict(vi=cube(vi), nearest_days=cube(age),
            support=cube(support), dates=d['ymd'], acq=acq+1,
            sampled=cube(values.astype('f4')), n_clear=cube(valid.astype('i2'))))
    print(cell.name, 'observations min/median/max (fit, test)',
          np.percentile(support[:, support[0] >= 4], [0, 50, 100], axis=1).T.tolist(),
          'nearest days median/p95/max (test)',
          np.percentile(age[int(d['nfit']):, support[0] >= 4], [50, 95, 100]).tolist(), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('base', type=Path)
    parser.add_argument('area', choices=CELLS)
    a = parser.parse_args()
    for rc in CELLS[a.area]:
        build(a.base, a.area, *rc)
