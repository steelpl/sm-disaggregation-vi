"""Test transfer of the forward NDVI relationship across space and time."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.io import loadmat

from inputs import CELLS, cell_path
from validate import score

OUT = Path(__file__).parent/'results'


def sample_file(path, times, station):
    """Replicate the pilot G-flag and UTC sampling, including warm-up days."""
    hours = {}
    years = tuple(str(x) for x in times.year.unique())
    with path.open(encoding='utf-8') as f:
        for line in f:
            if not line.startswith(years) or ' G ' not in line:
                continue
            b = line.split()
            assert b[6] == station and b[1].endswith(':00') and float(b[11]) == .05
            if b[13] == 'G' and 0 <= float(b[12]) <= 1:
                key = b[0]+' '+b[1]
                assert key not in hours
                hours[key] = float(b[12])

    def get(t):
        return np.array([hours.get(k, np.nan) for k in t.strftime('%Y/%m/%d %H:%M')])
    low = times.floor('h')
    w = np.asarray((times-low)/pd.Timedelta('1h'))
    return (1-w)*get(low)+w*get(times.ceil('h'))


def history(folder, ismn, c, n, k):
    # Only the input to the diagnostic needs earlier ISMN observations.
    # Match every original test pair before computing historical averages.
    area = folder.parent.name
    inv = pd.read_csv(folder.parent/'inventory_private.csv')
    q = pd.read_csv(folder/'matches_private.csv', parse_dates=['date'])
    inv = inv[inv.station.isin(q.station)].sort_values('station')
    assert inv.station.is_unique and len(inv) == q.station.nunique()
    paths = {f.name: f for f in (ismn/area).glob('*/*_sm_*_0.050000_*.stm')}
    dates = pd.to_datetime(c['ymd'][n-k:].astype(str), format='%Y%m%d')
    times = dates + pd.to_timedelta(c['seconds'][n-k:], unit='s')
    a = np.stack([sample_file(paths[r.file], times, r.station) for r in inv.itertuples()])
    paired = q.pivot(index='station', columns='date', values='observed')
    ref = paired.reindex(index=inv.station, columns=dates[k:])
    np.testing.assert_allclose(a[:, k:], ref.to_numpy(), rtol=0, atol=1e-10, equal_nan=True)
    i, j = inv.i.to_numpy(int), inv.j.to_numpy(int)
    np.savez_compressed(folder/'forward_history_private.npz', obs=a, i=i, j=j, k=k)
    return a, i, j


def roll(a, w):
    return np.array([np.convolve(x, w, mode='valid') for x in a])


def forward_stats(x, y):
    e = score(x, y)
    return dict(r=e['r'], r2_predictive=1-np.mean((x-y)**2)/np.var(x),
                obs_sd=np.std(x), model_sd=np.std(y), rmse=e['rmse'])


def contrasts(obs, model, ok, ids):
    # Mean of stations sharing a fine pixel, then one vote per pixel per day.
    valid_px = np.unique(ids)
    A, B = [], []
    for pixel in valid_px:
        idx = ids == pixel
        good = ok[idx]
        m = good.sum(axis=0)
        for target, v in [(A, obs), (B, model)]:
            sums = np.where(good, v[idx], 0).sum(axis=0)
            target.append(sums / np.where(m > 0, m, np.nan))
    A, B = np.stack(A), np.stack(B)
    count = np.isfinite(A).sum(axis=0)
    use = count >= 3
    if not use.any():
        return dict(days=0)
    A, B = A[:, use], B[:, use]
    X = A-np.nanmean(A, axis=0)
    Y = B-np.nanmean(B, axis=0)
    x2 = np.nanmean(X**2, axis=0)
    y2 = np.nanmean(Y**2, axis=0)
    xy = np.nanmean(X*Y, axis=0)
    nonzero = (x2 > 1e-20) & (y2 > 1e-20)
    mse = np.nanmean((X-Y)**2, axis=0)
    return dict(days=int(use.sum()), median_pixels=float(np.median(count[use])),
                median_r=np.median(xy[nonzero]/np.sqrt(x2[nonzero]*y2[nonzero])) if nonzero.any() else np.nan,
                spatial_r=xy.mean()/np.sqrt(x2.mean()*y2.mean()) if y2.mean() > 1e-20 else np.nan,
                obs_rms=np.sqrt(x2.mean()), model_rms=np.sqrt(y2.mean()),
                skill=1-mse.mean()/x2.mean(), rmse=np.sqrt(mse.mean()))


def run(root, ismn):
    parent_rows, space_rows, horizons = [], [], []
    for area in CELLS:
        for rc in CELLS[area]:
            folder = cell_path(root/area, *rc)
            c = loadmat(folder/'coarse.mat', simplify_cells=True)
            d = loadmat(folder/'daily_1km.mat', simplify_cells=True)
            v = loadmat(folder/'vi.mat', simplify_cells=True)['vi'].astype(float)
            keys = dict(network=area, parent=folder.name)
            p = d['par']
            k, n = int(p['k']), int(c['nfit'])
            w = p['alpha']**np.arange(k)
            W = w.sum()
            w = w/W
            assert np.isfinite(c['sm'][n-k:]).all()
            np.testing.assert_allclose(d['nd'], np.nanmean(v, axis=(0, 1)), atol=1e-7)
            truth = np.convolve(c['sm'][n-k:], w, mode='valid')
            model = p['L']*d['nd'][n-1:]+p['I']
            for signal, x, y in [('level', truth[1:], model[1:]),
                                 ('day_change', np.diff(truth), np.diff(model)),
                                 ('day_change_after_Jan', np.diff(truth)[31:], np.diff(model)[31:])]:
                parent_rows.append(dict(**keys, signal=signal, days=len(x), k=k, alpha=p['alpha'],
                                        slope=p['L'], gain=p['L']*W, **forward_stats(x, y)))
            if ismn is None:
                f = np.load(folder/'forward_history_private.npz')
                assert f['k'] == k
                a, i, j = f['obs'], f['i'], f['j']
            else:
                a, i, j = history(folder, ismn, c, n, k)
            den = roll(np.isfinite(a).astype(float), w)
            coverage = roll(np.isfinite(a).astype(float), np.ones(k)/k)
            weighted = roll(np.nan_to_num(a), w) / np.where(den > 0, den, np.nan)
            fit = p['L']*v[i, j, n-1:]+p['I']
            for threshold in (.80, .90, 1.):
                # Require both adjacent windows and the entering and leaving days.
                enough = (den >= threshold-1e-12) & (coverage >= threshold-1e-12)
                ok = (enough[:, 1:] & enough[:, :-1] & np.isfinite(a[:, k:])
                      & np.isfinite(a[:, :-k]))
                for signal, x, y in [('level', weighted[:, 1:], fit[:, 1:]),
                                     ('day_change', np.diff(weighted), np.diff(fit))]:
                    space_rows.append(dict(**keys, coverage=threshold, signal=signal,
                                           **contrasts(x, y, ok, 36*i+j)))
            # Compare horizons on common date and pixel support, away from
            # the split. Each interval compares two weighted levels.
            steps = (1, 7, 16, 30)
            t = np.arange(max(steps)+1, len(truth))
            valid = (den >= .90-1e-12) & (coverage >= .90-1e-12)
            common = valid[:, t] & np.isfinite(a[:, k-1+t])
            for step in steps:
                common &= valid[:, t-step] & np.isfinite(a[:, k-1+t-step])
            for step in steps:
                sp = contrasts(weighted[:, t]-weighted[:, t-step], fit[:, t]-fit[:, t-step],
                               common, 36*i+j)
                pt = forward_stats(truth[t]-truth[t-step], model[t]-model[t-step])
                horizons.append(dict(**keys, lag_days=step, parent_r=pt['r'],
                                     parent_r2=pt['r2_predictive'], **sp))
            print(folder.name, 'history verified', a.shape, flush=True)
    for name, rows in [('forward_parent', parent_rows), ('forward_spatial', space_rows),
                       ('forward_horizons', horizons)]:
        frame = pd.DataFrame(rows)
        print(frame.round(6).to_string(index=False))
        frame.to_csv(OUT/(name+'.csv'), index=False, float_format='%.9g')


if __name__ == '__main__':
    run(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else None)
