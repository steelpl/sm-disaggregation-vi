"""Construct the daily test panel without estimating offsets on test mornings."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0, str(HERE.parent/'scale_support'))
from analysis import cohort
from observations import YEARS, calendar
from partitions import evaluate, groups, signed, KEYS


def panel(base, kind='main'):
    frame = pd.read_csv(base.parent/'scale_support'/f'{kind}_private.csv')
    return frame.loc[frame.latest].copy()


def history(x, y):
    valid = np.isfinite(x[:, :y])
    common = valid.all(0)
    keep = (valid.sum(2).min(0) >= 60) & (common.sum(1) >= 30)
    assert keep[-1]
    return common & keep[:, None]


def offsets(x, mask):
    years = np.flatnonzero(mask.any(1))
    return np.stack([x[:, j, mask[j]].mean(1) for j in years], axis=1)


def get_data(base, row, matched=False):
    archive = base.parent/'scale_support'
    y = int(row.year - YEARS[0])
    assert YEARS[y] == row.year
    with np.load(archive/'parents'/f'{row.network}_{row.cell}.npz') as f:
        points, px, values = f['points'], f['px'], f['v']
    i, j, days = cohort(px, values, y, row.km, row.i, row.j)
    idx = np.r_[i, j]
    x = values[idx]
    assert (len(i), len(j)) == (row.n1, row.n2)
    if matched:
        return x, days, y, points[idx]
    with np.load(archive/'means'/f'{row.key}_{row.year}.npz') as f:
        assert np.array_equal(points[i], f['points_i'])
        assert np.array_equal(points[j], f['points_j'])
        assert np.array_equal(days, f['days']) and len(days) == row.days
        assert np.array_equal(calendar(row.cell)[y-1:y+1, days], f['dates'])
        summers = x[:, y-1:y+1][:, :, days].mean(2)
        np.testing.assert_allclose(summers, np.vstack([f['summer_i'], f['summer_j']]),
                                   rtol=0, atol=1.e-12)
    return x, days, y, points[idx]


def record(row):
    return {k: getattr(row, k) for k in ('key', 'network', 'cell', 'km', 'i', 'j',
                                        'year', 'n1', 'n2', 'days', 'partitions', 'local9')}


def seasonal(summer_means, n):
    return evaluate(summer_means[:n], summer_means[n:])


def cell_groups(x, n):
    return (*groups(x[:n], anchor=True), *groups(x[n:]))


def archive_series(base, row, x, days, y, points, mask, ref):
    source = base.parent/'scale_support'/'means'/f'{row.key}_{row.year}.npz'
    with np.load(source) as f:
        blocks = {k: f[k] for k in ('left_a', 'left_b', 'right_a', 'right_b')}
        station_means = np.array([ref[np.isin(points, part)].mean(0) for part in blocks.values()])
        mu = station_means.mean(1).reshape(2, 2, 1)
        raw = f['means'][:, :, 1, :]
        np.savez_compressed(base/'series'/source.name, points=points, days=days, **blocks,
                            test_utc=f['dates'][1], reference_mask=mask,
                            reference_years=YEARS[:y][mask.any(1)], reference_by_point=ref,
                            group_baseline=mu, group_raw=raw, group_anomaly=raw-mu)
