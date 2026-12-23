"""Direct M1 simulation on 1,296 equal-area cells with a daily mean constraint."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
DATES = pd.date_range('2021-01-01', '2022-11-07')
EVAL = DATES[DATES.year == 2022]
SCALES = (36, 9, 3, 1)
LO = .02


def save(name, rows):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/(name+'.csv'), index=False, float_format='%.11g')


def parameters(base):
    a = loadmat(base/'loss_private.mat', simplify_cells=True)
    params = {k: float(a[k]) for k in ['Z','alpha','beta','phi','p1','p2','slope','intercept']}
    assert a['maxErr'] < 2.e-6 and params['Z'] > 0
    save('physics', [dict(**params, segments=a['nSeg'], intervals=a['nLimb'],
                          parent_replay_max_abs_error=a['maxErr'])])
    return params


def inputs(base):
    with np.load(base.parent/'wbm_update'/'Texas_input.npz') as f:
        parent, flag = f['m'], f['flag']
        stamp = DATES.strftime('%Y%m%d').astype(int).to_numpy()
        np.testing.assert_array_equal(f['date'], stamp)
        with np.load(base.parent/'texas_drydown'/'mrms11.npz') as a:
            np.testing.assert_array_equal(a['date'], stamp)
            eleven = a['rain'].reshape(len(DATES), -1).astype(float)
            np.testing.assert_array_equal(eleven, f['rain'])
            rebuilt = a['rebuilt']
    with np.load(base.parent/'texas_chelsa'/'rain_1km.npz') as a:
        dates = pd.to_datetime(a['days'].astype(str), format='%Y%m%d') + pd.Timedelta(days=1)
        ix = dates.get_indexer(DATES)
        assert min(ix) >= 0
        zero = a['P2'][ix].astype(float)
    with np.load(base.parent/'brf36'/'sm_private.npz') as a:
        j = np.flatnonzero(a['cells'] == 101218).item()
        ix = (DATES-pd.Timestamp('2020-01-01')).days
        np.testing.assert_allclose(parent, a['sm'][ix, j], rtol=0, atol=1.e-12)
        np.testing.assert_array_equal(flag, a['flag'][ix, j])
    assert np.isin(flag, [1, 2]).all()
    return parent, flag, {11: eleven, 0: zero}, rebuilt


def aggregate(rain, k):
    x = rain.reshape(-1, 36//k, k, 36//k, k)
    pooled = x.mean((2, 4), keepdims=True)
    return np.broadcast_to(pooled, x.shape).reshape(-1, 1296).copy()


def losses(x, p):
    # Include the high-moisture extrapolation used by the production fit.
    l, u = p['p1'], p['p2']
    m, c = p['slope'], p['intercept']
    return np.where(x < l, (x-LO)*(m*l+c)/(l-LO),
                    np.where(x >= u, m*u+c+p['alpha']*(x-u), m*x+c))


def project(x, target, upper):
    assert LO <= target <= upper
    shift = target-x.mean()
    if x.min()+shift >= LO and x.max()+shift <= upper:
        return x+shift, shift
    a, b = LO-x.max(), upper-x.min()
    for _ in range(54):
        shift = (a+b)/2
        if np.clip(x+shift, LO, upper).mean() < target:
            a = shift
        else:
            b = shift
    return np.clip(x+shift, LO, upper), shift


def simulate(parent, rain, p):
    assert rain.shape == (len(parent), 1296) and np.isfinite(rain).all() and rain.min() >= 0
    states, prior = np.empty_like(rain), np.empty_like(rain)
    shift = np.zeros(len(parent))
    states[0] = prior[0] = parent[0]
    for t in range(1, len(parent)):
        x = states[t-1]
        prior[t] = np.clip(x+rain[t]/p['Z']-losses(x, p), LO, p['phi'])
        states[t], shift[t] = project(prior[t], parent[t], p['phi'])
    return states, prior, shift


def main(base):
    p = parameters(base)
    parent, flag, forcing, rebuilt = inputs(base)
    rows = []
    for utc, rain in forcing.items():
        maps = dict(parent=parent, flag=flag, utc=utc, date=DATES.to_numpy(), rain=rain,
                    rebuilt=rebuilt if utc else np.zeros(len(rain), bool))
        for k in SCALES:
            field = aggregate(rain, k)
            x, prior, shift = simulate(parent, field, p)
            err = np.abs(x.mean(1)-parent).max()
            water = np.abs(field.mean(1)-rain.mean(1)).max()
            assert err < 1.e-12 and water < 1.e-10 and x.min() >= LO and x.max() <= p['phi']
            if k == 36:
                assert np.max(np.abs(x-parent[:, None])) < 1.e-12
            if k >= 9:
                assert np.max(np.abs(x-aggregate(x, 9))) < 1.e-12
            maps.update({f'm{k}': x, f'prior{k}': prior, f'shift{k}': shift})
            rows.append(dict(utc=utc, rain_km=k, dates=len(x), cells=x.shape[1],
                             max_mean_error=err, max_rain_mean_error_mm=water,
                             min_sm=x.min(), max_sm=x.max(),
                             mean_abs_adjustment=np.abs(x[1:]-prior[1:]).mean(),
                             prior_clipped_fraction=np.mean((prior[1:]==LO)|(prior[1:]==p['phi'])),
                             mean_spatial_sd=x[365:].std(1).mean(),
                             rain_mm_test=field[365:].mean(1).sum(),
                             rebuilt_test=int(maps['rebuilt'][365:].sum())))
        np.savez_compressed(base/f'fields{utc:02}_private.npz', **maps)
        print('Finished UTC', utc, flush=True)
    save('conservation', rows)


if __name__ == '__main__':
    main(Path(sys.argv[1]))