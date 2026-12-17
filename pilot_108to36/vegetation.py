"""Prepare daily 36-km HLS NDVI with fixed 1-km land support per child cell."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import time

import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio
from rasterio.windows import Window
from scipy.io import savemat

from acquire import BLOCKS, locate, scenes
from targets import DAYS, SPLIT, RESULTS
from inputs import N, RES, corner

TILES = {
    'TX_E': ['T14RMU', 'T14RMV', 'T14RNU', 'T14RNV'],
    'TX_W': ['T14RLU', 'T14RLV', 'T14RMU', 'T14RMV'],
    'ES_W': ['T30TTL', 'T30TTM', 'T30TUL', 'T30TUM'],
    'ES_E': ['T30TUK', 'T30TUL', 'T30TUM'],
}
SIDE = N*3


def utm_code(ds, zone):
    # HLS also encodes southern latitudes as negative northings with a zero
    # false northing. Some WGS84 WKT variants have no explicit EPSG code.
    params = ds.crs.to_dict()
    assert params['proj']=='utm' and int(params['zone'])==zone
    assert params.get('datum',params.get('ellps'))=='WGS84' and params['units']=='m'
    return (32700 if params.get('south',False) else 32600)+zone


def layout(base, name, records, *, cells=BLOCKS, tile_lists=TILES, resolve=locate):
    """Resolve tile overlaps once, independent of dates and observed moisture."""
    x0, y0 = corner(*cells[name])
    tiles = tile_lists[name]
    zone = int(tiles[0][1:3])
    first = next(s for s in records if s['tile']==tiles[0])
    with rasterio.open(resolve(base, first, 'NDVI')) as ds:
        crs = utm_code(ds, zone)
    project = Transformer.from_crs(6933, crs, always_xy=True)
    reverse = Transformer.from_crs(crs, 6933, always_xy=True)
    ii, jj = np.indices((SIDE, SIDE))
    u, v = project.transform(x0+(jj+.5)*RES, y0-(ii+.5)*RES)
    transforms, margins = {}, []
    for tile in tiles:
        row = next(s for s in records if s['tile'] == tile)
        with rasterio.open(resolve(base, row, 'NDVI')) as ds:
            assert ds.res == (30., 30.) and utm_code(ds, zone)==crs
            assert ds.width == ds.height == 3660
            l, b, r, t = ds.bounds
            margins.append(np.minimum.reduce((u-l, r-u, v-b, t-v)))
            transforms[tile] = ds.transform
    assert np.max(margins, axis=0).min() > 800, 'partial 1 km footprint'
    assignment = np.argmax(margins, axis=0)
    for k, tile in enumerate(tiles):
        own = assignment == k
        if not own.any():
            continue
        affine = transforms[tile]
        j, i = ~affine * (u[own], v[own])
        c0, c1 = max(0, int(j.min())-35), min(3660, int(j.max())+36)
        r0, r1 = max(0, int(i.min())-35), min(3660, int(i.max())+36)
        window = Window(c0, r0, c1-c0, r1-r0)
        index = np.full((r1-r0, c1-c0), -1, dtype='i4')
        local = np.full_like(assignment, -1)
        local[own] = np.arange(own.sum())
        # Transform 30 m centres in strips to bound working memory.
        for offset in range(r0, r1, 192):
            c, r = np.meshgrid(np.arange(c0, c1)+.5, np.arange(offset, min(offset+192, r1))+.5)
            x, y = reverse.transform(*(affine * (c, r)))
            jj = np.floor((x-x0)/RES).astype(int)
            ii = np.floor((y0-y)/RES).astype(int)
            ok = (ii >= 0) & (ii < SIDE) & (jj >= 0) & (jj < SIDE)
            part = index[offset-r0:offset-r0+len(r)]
            part[ok] = local[ii[ok], jj[ok]]
        here = index >= 0
        ids = index[here]
        totals = np.bincount(ids, minlength=own.sum())
        assert np.all((totals > 1050) & (totals < 1170)), (tile, totals.min(), totals.max())
        yield tile, own, (window, affine, here, ids, totals)


def sample(base, row, route, *, resolve=locate):
    window, affine, here, ids, totals = route
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR'):
        with (rasterio.open(resolve(base, row, 'NDVI')) as d,
              rasterio.open(resolve(base, row, 'Fmask')) as q):
            assert d.transform == q.transform == affine and d.crs == q.crs
            assert d.scales[0] == .0001 and d.offsets[0] == 0 and q.nodata == 255
            nd = d.read(1, window=window)[here]
            mask = q.read(1, window=window)[here]
            clear = ((nd != d.nodata) & (nd >= -10000) & (nd <= 10000)
                     & ((mask & 63) == 0) & ((mask >> 6) < 3))
    ix = ids[clear]
    number = np.bincount(ix, minlength=len(totals))
    total = np.bincount(ix, nd[clear], minlength=len(totals))
    keep = (2*number >= totals) & (total > 0)
    values = np.full(len(totals), np.nan, dtype='f4')
    values[keep] = .0001 * total[keep]/number[keep]
    return values


def daily(acq, values):
    """Linear interpolation on actual acquisition dates. No test VI in fit."""
    assert (np.diff(acq) > 0).all() and acq.min() >= 0
    result = np.full((len(DAYS), values.shape[1]), np.nan, dtype='f4')
    age = np.full(result.shape, -1, dtype='i2')
    valid = np.isfinite(values)
    counts = np.stack([valid[acq < SPLIT].sum(0), valid[acq >= SPLIT].sum(0)])
    for p in np.where(counts[0] >= 4)[0]:
        for start, stop in [(0, SPLIT), (SPLIT, len(DAYS))]:
            use = valid[:, p] & (acq < stop)
            t = acq[use]
            days = np.arange(start, stop)
            result[start:stop, p] = np.interp(days, t, values[use, p])
            age[start:stop, p] = np.abs(days[:, None]-t).min(1)
    return result, age, counts


def build(base, name, rows):
    folder = base / name
    folder.mkdir(exist_ok=True)
    vi = np.full((len(DAYS), SIDE, SIDE), np.nan, dtype='f4')
    age = np.full(vi.shape, -1, dtype='i2')
    support = np.zeros((2, SIDE, SIDE), dtype='i2')
    for tile, own, route in layout(base, name, rows):
        selected = sorted((r for r in rows if r['tile'] == tile), key=lambda x: x['date'])
        print(name, tile, 'pixels', own.sum(), 'acquisitions', len(selected), flush=True)
        with ThreadPoolExecutor(3) as pool:
            values = np.stack(list(pool.map(lambda row: sample(base, row, route), selected)))
        acq = DAYS.get_indexer(pd.to_datetime([r['date'] for r in selected]))
        vi[:, own], age[:, own], support[:, own] = daily(acq, values)
    land = support[0] >= 4
    assert np.isfinite(vi[:, land]).all() and np.nanmin(vi) > 0 and np.nanmax(vi) <= 1
    assert np.isnan(vi[:, ~land]).all()
    mean = np.empty((3, 3, len(DAYS)), dtype='f4')
    info = []
    for i, j in np.ndindex(3, 3):
        sl = np.s_[i*N:(i+1)*N, j*N:(j+1)*N]
        use = land[sl]
        assert use.mean() >= .7, (name, i, j, use.mean())
        mean[i, j] = vi[:, sl[0], sl[1]][:, use].mean(1, dtype='f8')
        a = age[SPLIT:, sl[0], sl[1]][:, use]
        n = support[1][sl][use]
        info.append(dict(block=name, row=BLOCKS[name][0]+i, col=BLOCKS[name][1]+j,
                    land_fraction=use.mean(), median_acq_2024=np.median(n),
                    below4_2024=(n < 4).sum(), no_acq_2024=(n == 0).sum(),
                    median_age=np.median(a), p95_age=np.percentile(a, 95),
                    max_age=a.max()))
    df = pd.DataFrame(info)
    df.to_csv(folder / 'hls_support.csv', index=False, float_format='%.6f')
    np.savez_compressed(folder / 'hls_1km.npz', vi=vi, age=age, support=support)
    savemat(folder / 'vegetation.mat', dict(vi=mean, ymd=DAYS.strftime('%Y%m%d').astype(int).values))
    print('ready', name, 'land min', df.land_fraction.min(), 'test age p95 max',
          df.p95_age.max(), 'no observations', df.no_acq_2024.sum(), flush=True)


def main(base, wait, resume):
    rows = scenes(base)
    remaining = [b for b in TILES if not (resume and (base/b/'vegetation.mat').exists())]
    while remaining:
        ready = next((b for b in remaining if all(locate(base, r, key).exists()
                     for r in rows if r['tile'] in TILES[b] for key in ('NDVI', 'Fmask'))), None)
        if ready is None:
            if not wait:
                raise FileNotFoundError('Missing scenes for ' + ', '.join(remaining))
            time.sleep(15)
            continue
        build(base, ready, rows)
        remaining.remove(ready)
    pd.concat([pd.read_csv(base/b/'hls_support.csv') for b in BLOCKS]).to_csv(
        RESULTS / 'hls_support.csv', index=False)
    pd.DataFrame(rows)[['region','scene','date','tile','cloud']].to_csv(
        RESULTS / 'acquisitions.csv', index=False)
    print('All four blocks ready', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('base', type=Path)
    parser.add_argument('--wait', action='store_true', help='Allow concurrent acquisition')
    parser.add_argument('--resume', action='store_true', help='Reuse completed blocks')
    args = parser.parse_args()
    main(args.base, args.wait, args.resume)
