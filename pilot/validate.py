"""Paired validation, physical checks and export. ISMN records stay private."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin
from scipy.io import loadmat

from inputs import CELLS, N, RES, cell_path

METHODS = ('coarse', 'fine', 'rawFine', 'proportional', 'smoothed')


def geotiff(path, d, dates):
    arr = np.moveaxis(d['fine'], -1, 0)
    transform = from_origin(d['x0'], d['y0'], RES, RES)
    with rasterio.open(path, 'w', driver='GTiff', compress='deflate', predictor=3,
                       width=N, height=N, count=len(dates), crs='EPSG:6933',
                       transform=transform, nodata=np.nan, dtype='float32') as out:
        out.write(arr)
        out.update_tags(units='m3/m3', pass_name='AM', grid='EASE2 nested 36x36')
        for b, date in enumerate(dates, 1):
            out.set_band_description(b, date.strftime('%Y-%m-%d'))
            out.update_tags(b, source_flag=str(d['source'][b-1]))
    with rasterio.open(path) as out:
        assert out.crs.to_epsg() == 6933 and out.transform.almost_equals(transform)
        assert np.array_equal(out.read(), arr, equal_nan=True)
        assert list(out.descriptions) == list(dates.strftime('%Y-%m-%d'))


def check_cell(root, area, rc):
    cell = cell_path(root/area, *rc)
    d = loadmat(cell/'daily_1km.mat', simplify_cells=True)
    meta = loadmat(cell/'coarse.mat', simplify_cells=True)
    v = loadmat(cell/'vi.mat', simplify_cells=True)
    split = int(meta['nfit'])
    dates = pd.to_datetime(d['dates'].astype(str), format='%Y%m%d')
    assert np.array_equal(d['dates'], meta['ymd'][split:])
    assert np.array_equal(d['source'], meta['flag'][split:])
    assert np.array_equal(d['coarse'], meta['sm'][split:], equal_nan=True)
    assert d['epsg'] == 6933 and np.isclose(d['resolution'], RES)
    assert d['opts']['deltaVIIndex'] == 'corrected'
    assert d['fine'].shape == (N, N, len(dates))
    valid = d['source'] > 0
    land = d['land'].astype(bool)
    assert np.array_equal(land, v['support'][:, :, 0] >= 4)
    assert np.isnan(d['fine'][~land]).all()
    assert np.isfinite(d['fine'][land][:, valid]).all()
    assert np.isnan(d['fine'][:, :, ~valid]).all()
    assert np.nanmin(d['fine']) >= 0 and np.nanmax(d['fine']) <= np.float32(meta['phi'])
    dif = d['fine'][land].mean(axis=0, dtype=float)-d['coarse']
    assert np.nanmax(abs(dif)) <= 1e-4
    bad = (d['rawFine'] < 0) | (d['rawFine'] > meta['phi'])
    assert np.array_equal(bad.any(axis=(0, 1)), d['repaired'].astype(bool))
    assert np.array_equal(d['fine'][:, :, ~bad.any(axis=(0, 1))],
                          d['rawFine'][:, :, ~bad.any(axis=(0, 1))], equal_nan=True)
    geotiff(cell/'daily_1km.tif', d, dates)
    pairs = pd.read_csv(cell/'ismn_private.csv', parse_dates=['date'])
    t = dates.get_indexer(pairs.date)
    assert (t >= 0).all()
    i, j = pairs.i.to_numpy(), pairs.j.to_numpy()
    assert land[i, j].all(), 'An ISMN station fell outside supported land'
    pairs['parent'] = cell.name
    pairs['network'] = area
    pairs['flag'] = d['source'][t]
    pairs['coarse'] = d['coarse'][t]
    pairs['nearest_days'] = v['nearest_days'][i, j, t+split]
    for key in METHODS[1:-1]:
        pairs[key] = d[key][i, j, t].astype(float)
    alt = loadmat(cell/'smooth_1km.mat', simplify_cells=True)
    assert np.array_equal(d['dates'], alt['dates'])
    assert np.array_equal(d['source'], alt['source'])
    assert np.array_equal(land, alt['land'].astype(bool))
    assert np.allclose(d['coarse'], alt['fine'][land].mean(axis=0, dtype=float),
                       rtol=0, atol=1e-4, equal_nan=True)
    pairs['smoothed'] = alt['fine'][i, j, t].astype(float)
    pairs = pairs[pairs.flag > 0].copy()
    assert np.isfinite(pairs[list(METHODS)+['observed']].to_numpy()).all()
    pairs.to_csv(cell/'matches_private.csv', index=False)
    par = d['par']
    dist = v['nearest_days'][land][:, split:]
    summary = dict(network=area, parent=cell.name, fit_start=int(meta['ymd'][0]),
                   fit_end=int(meta['ymd'][split-1]), test_year=dates[0].year,
                   smap_days=int((d['source'] == 1).sum()), pgmn_days=int((d['source'] == 2).sum()),
                   missing=int((~valid).sum()), phi=meta['phi'], preset=d['preset'],
                   smooth_k=int(alt['par']['k']), smooth_alpha=alt['par']['alpha'],
                   smooth_L=alt['par']['L'], smooth_fit_R2=alt['par']['R2'],
                   alpha=par['alpha'], k=int(par['k']), L=par['L'], I=par['I'], fit_R2=par['R2'],
                   fallback_days=int(d['fallback'].sum()), raw_min=np.nanmin(d['rawFine']),
                   raw_max=np.nanmax(d['rawFine']), land_pixels=int(land.sum()), negative=int((d['rawFine'] < 0).sum()),
                   above_phi=int((d['rawFine'] > meta['phi']).sum()),
                   repaired_days=int(d['repaired'].sum()), max_abs_closure=np.nanmax(abs(dif)),
                   median_HLS_count=float(np.median(v['support'][:, :, 1][land])),
                   nearest_days_p95=np.percentile(dist, 95), nearest_days_max=dist.max(),
                   matches_changed=int((abs(pairs.fine-pairs.rawFine) > 1e-4).sum()))
    print('audit', summary, flush=True)
    return pairs, summary


def score(x, y):
    # x is the station target. Centre the error, with population divisor n.
    e = y-x
    r = np.corrcoef(x, y)[0, 1] if np.ptp(x) and np.ptp(y) else np.nan
    return dict(r=r, bias=e.mean(), rmse=np.sqrt(np.mean(e**2)), ubrmse=e.std())


def temporal(pairs):
    daily = []
    cuts = dict(all=pairs, SMAP=pairs[pairs.flag == 1], PGMN=pairs[pairs.flag == 2],
                HLS_within_16d=pairs[pairs.nearest_days <= 16])
    if pairs.network.iloc[0] == 'TxSON':
        cuts['after_May'] = pairs[pairs.date >= '2022-06-01']
    for subset, g in cuts.items():
        for station, q in g.groupby('station'):
            if len(q) < 30:
                continue
            assert q.date.is_unique
            for key in METHODS:
                daily.append(dict(network=q.network.iloc[0], parent=q.parent.iloc[0],
                                  station=station, subset=subset, n=len(q), method=key,
                                  **score(q.observed.to_numpy(), q[key].to_numpy())))
    return pd.DataFrame(daily)


def summarize(s):
    rows = []
    for (net, subset), g in s.groupby(['network', 'subset'], sort=False):
        base = g[g.method == 'coarse'].set_index('station').sort_index()
        for key in METHODS:
            q = g[g.method == key].set_index('station').sort_index()
            assert q.n.equals(base.n)
            r = dict(network=net, subset=subset, method=key,
                     stations=len(q), pairs=int(q.n.sum()))
            for metric in ['r', 'ubrmse', 'rmse', 'bias']:
                delta = q[metric]-base[metric]
                r['median_'+metric] = q[metric].median()
                r['median_delta_'+metric] = delta.median()
                if metric != 'bias':
                    r['better_'+metric] = int(((delta > 0) if metric == 'r' else (delta < 0)).sum())
            rows.append(r)
    return pd.DataFrame(rows)


def spatial(pairs):
    # One vote per distinct fine pixel. Remove the daily mean over the same
    # observed pixels from both series. A uniform parent predicts zero contrast.
    rows = []
    for (net, parent, date), g in pairs.groupby(['network', 'parent', 'date']):
        q = g.groupby(['i', 'j'])[['observed', *METHODS]].mean()
        if len(q) < 3:
            continue
        obs = q.observed.to_numpy()
        x = obs-obs.mean()
        for key in METHODS:
            y = q[key].to_numpy()
            y = np.zeros_like(x) if key == 'coarse' else y-y.mean()
            s = score(x, y)
            rows.append(dict(network=net, parent=parent, date=date, method=key,
                             flag=int(g.flag.iloc[0]), n=len(x), r=s['r'], mse=np.mean((y-x)**2),
                             obs_var=np.mean(x**2), pred_var=np.mean(y**2)))
    days = pd.DataFrame(rows)
    stats = []
    for (net, parent, key), g in days.groupby(['network', 'parent', 'method']):
        for label, h in [('all', g), ('SMAP', g[g.flag == 1]), ('PGMN', g[g.flag == 2])]:
            if h.empty:
                continue
            stats.append(dict(network=net, parent=parent, subset=label, method=key,
                days=len(h), median_pixels=h.n.median(), n_r=h.r.count(),
                median_spatial_r=h.r.median() if h.r.count() else np.nan,
                rms_observed_contrast=np.sqrt(h.obs_var.mean()),
                rms_predicted_contrast=np.sqrt(h.pred_var.mean()),
                spatial_rmse=np.sqrt(h.mse.mean()),
                spatial_skill=1-h.mse.mean()/h.obs_var.mean(),
                days_better=int((h.mse < h.obs_var - 1e-14).sum())))
    return days, pd.DataFrame(stats)


def validate(base, areas, out):
    out.mkdir(exist_ok=True, parents=True)
    cells, tar, station = [], [], []
    for area in areas:
        frames = []
        for rc in CELLS[area]:
            g, info = check_cell(base, area, rc)
            cells.append(info)
            frames.append(g)
        matches = pd.concat(frames, ignore_index=True)
        assert not matches.duplicated(['station', 'date']).any()
        tar.append(matches)
        station.append(temporal(matches))
    st = pd.concat(station, ignore_index=True)
    st.to_csv(base/'scores_private.csv', index=False)
    summary = summarize(st)
    day, space = spatial(pd.concat(tar, ignore_index=True))
    day.to_csv(base/'spatial_private.csv', index=False)
    for name, table in [('cells', pd.DataFrame(cells)), ('temporal', summary), ('spatial', space)]:
        table.to_csv(out/f'{name}.csv', index=False, float_format='%.9g')
    print(summary[summary.subset == 'all'].to_string(index=False))
    print(space[space.subset == 'all'].to_string(index=False))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('base', type=Path)
    ap.add_argument('--area', choices=CELLS)
    args = ap.parse_args()
    dest = args.base/'preview' if args.area else Path(__file__).parent/'results'
    validate(args.base, [args.area] if args.area else list(CELLS), dest)
