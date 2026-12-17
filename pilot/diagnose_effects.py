"""Compare diagnostic replays on identical station-days. Do not tune on these data."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.io import loadmat
from inputs import CELLS, cell_path
from validate import score
from diagnose_transfer import contrasts, OUT

RUNS = ['replay', 'half', 'tenth', 'unit_weight', 'zero', 'bridge', 'flat_history', 'mean21']
METHODS = ['coarse', *RUNS, 'proportional', 'smoothed', 'avg3', 'avg9']


def extract(folder):
    source = loadmat(folder/'daily_1km.mat', simplify_cells=True)
    cases = loadmat(folder/'driver_replays.mat', simplify_cells=True)
    np.testing.assert_array_equal(cases['dates'], source['dates'])
    matched = pd.read_csv(folder/'matches_private.csv', parse_dates=['date'])
    dates = pd.to_datetime(source['dates'].astype(str), format='%Y%m%d')
    t = dates.get_indexer(matched.date)
    assert np.all(t >= 0)
    i, j = matched.i.to_numpy(), matched.j.to_numpy()
    bad = {}
    for key in RUNS:
        grid = cases[key]
        assert np.array_equal(np.isfinite(grid), np.isfinite(source['fine']))
        means = np.nanmean(grid, axis=(0, 1), dtype=float)
        np.testing.assert_allclose(means, source['coarse'], rtol=0, atol=1e-4)
        matched[key] = grid[i, j, t].astype(float)
        bad[key] = cases[key+'_bad']
    np.testing.assert_allclose(matched.replay, matched.fine, atol=1e-7, rtol=0)
    for factor in (3, 9):
        n = 36//factor
        field = source['fine'].reshape(n, factor, n, factor, -1)
        avg = np.nanmean(field, axis=(1, 3), dtype=float)
        matched['avg'+str(factor)] = avg[i//factor, j//factor, t]
    assert np.isfinite(matched[METHODS].to_numpy()).all()
    return matched, bad


def station_stats(frame, method):
    rows = []
    for key, q in frame.groupby('station'):
        if len(q) < 30:
            continue
        obs = q.observed.to_numpy()
        parent, model = q.coarse.to_numpy(), q[method].to_numpy()
        a, b = score(obs, parent), score(obs, model)
        adj = model-parent
        tar = obs-parent
        cov = np.mean((adj-adj.mean())*(tar-tar.mean()))
        diff = b['ubrmse']**2 - a['ubrmse']**2
        np.testing.assert_allclose(diff, np.var(adj)-2*cov, rtol=0, atol=1e-12)
        rows.append(dict(station=key, pairs=len(q), method=method,
                         parent_ubmse=a['ubrmse']**2, change=diff,
                         variance=adj.var(), covariance=cov, **b))
    return pd.DataFrame(rows)


def main(root):
    pilot = pd.read_csv(OUT/'temporal.csv')
    network, cells, private = [], [], []
    for area, rcs in CELLS.items():
        frames = []
        for rc in rcs:
            folder = cell_path(root/area, *rc)
            frame, bad = extract(folder)
            frames.append(frame)
            for key in METHODS:
                if key in ('avg3', 'avg9'):
                    continue  # these are coarser supports
                by_date = frame.pivot(index='station', columns='date',
                                      values=['observed', key])
                obs, model = by_date['observed'], by_date[key]
                st = frame.drop_duplicates('station').set_index('station').loc[obs.index]
                ok = np.isfinite(obs.to_numpy())
                s = contrasts(obs.to_numpy(), model.to_numpy(), ok, (36*st.i+st.j).to_numpy())
                cells.append(dict(network=area, parent=folder.name, method=key,
                                  bad_before_projection=bad.get(key, np.nan), **s))
        all_rows = pd.concat(frames, ignore_index=True)
        assert not all_rows.duplicated(['station', 'date']).any()
        for label, frame in [('all', all_rows), ('SMAP', all_rows[all_rows.flag == 1]),
                             ('PGMN', all_rows[all_rows.flag == 2]),
                             ('after_Jan', all_rows[all_rows.date.dt.month > 1])]:
            for key in METHODS:
                stats = station_stats(frame, key)
                private.append(stats.assign(network=area, subset=label))
                var, cov = stats.variance.mean(), stats.covariance.mean()
                opt = np.clip(cov/var, 0, 1) if var > 0 else np.nan
                floor = stats.parent_ubmse.mean()+opt*opt*var-2*opt*cov
                row = dict(network=area, subset=label, method=key,
                           stations=len(stats), pairs=int(stats.pairs.sum()),
                           median_r=stats.r.median(), median_ubrmse=stats.ubrmse.median(),
                           median_rmse=stats.rmse.median(), better_ubrmse=int((stats.change < 0).sum()),
                           mean_delta_ubmse=stats.change.mean(), mean_parent_ubmse=stats.parent_ubmse.mean(),
                           hindsight_multiplier=opt, hindsight_mean_ubmse=floor)
                if label != 'after_Jan' and key in ('coarse', 'replay', 'proportional', 'smoothed'):
                    name = 'fine' if key == 'replay' else key
                    old = pilot[(pilot.network == area) & (pilot.subset == label) & (pilot.method == name)].iloc[0]
                    for col in ('stations', 'pairs', 'median_r', 'median_ubrmse', 'median_rmse', 'better_ubrmse'):
                        np.testing.assert_allclose(row[col], old[col], atol=1e-7, rtol=0)
                network.append(row)
    scores = pd.DataFrame(network)
    space = pd.DataFrame(cells)
    scores['excess_removed_pct'] = np.nan
    for _, group in scores.groupby(['network', 'subset']):
        ref = group.loc[group.method == 'replay', 'mean_delta_ubmse'].item()
        scores.loc[group.index, 'excess_removed_pct'] = 100*(1-group.mean_delta_ubmse/ref)
    old = pd.read_csv(OUT/'spatial.csv')
    for row in space[space.method == 'replay'].itertuples():
        ref = old[(old.parent == row.parent) & (old.subset == 'all') & (old.method == 'fine')].iloc[0]
        np.testing.assert_allclose(row.rmse, ref.spatial_rmse, rtol=0, atol=1e-7)
    pd.concat(private).to_csv(root/'driver_station_private.csv', index=False)
    scores.to_csv(OUT/'driver_temporal.csv', index=False, float_format='%.10g')
    space.to_csv(OUT/'driver_spatial.csv', index=False, float_format='%.10g')
    print(scores[scores.subset == 'all'].round(7).to_string(index=False))
    print(space.pivot(index='method', columns='parent', values='rmse').round(6))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
