"""Texas M2. Vary only the static depth in P / Z. No station input."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0, str(HERE.parent/'texas_m1'))
import balance as m1

KM = (9, 1)
HOURS = (11, 0)
TESTS = ('z', 'half', 'reverse', 'tile')
MAIN = ['m36', 'm9', 'z9', 'm1', 'z1']
EXTRA = [tag+str(k) for k in KM for tag in TESTS if tag != 'z']


def save(name, rows):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/f'{name}.csv', index=False, float_format='%.11g')


def physics(prev):
    a = loadmat(prev/'loss_private.mat', simplify_cells=True)
    p = {k: float(a[k]) for k in ('Z','alpha','beta','phi','p1','p2','slope','intercept')}
    assert p['Z'] == 200 and a['maxErr'] < 2.e-6
    return p


def depths(base, p):
    import rasterio
    sys.path.insert(0, str(HERE.parent/'simple_offsets'))
    import predict
    src = base.parent/'simple_offsets'
    with rasterio.open(predict.check(src/predict.NAME)) as ds:
        assert ds.tags()['Mapped_units'] == '10-3cm3cm-3'
        water, valid = predict.field(ds, 101218)
    assert valid.all() and water.shape == (1296,) and np.all(water < p['phi'])
    with np.load(src/'grids_101218.npz') as grid:
        np.testing.assert_allclose(water, grid['f'], rtol=0, atol=1.e-12)
    deficit = p['phi'] - water
    g = deficit / deficit.mean()
    gains = dict(z=g, half=(1+g)/2, reverse=2-g, tile=m1.aggregate(g, 9)[0])
    assert tuple(gains) == TESTS
    maps, rows = {}, []
    for key, gain in gains.items():
        assert gain.min() > 0 and abs(gain.mean()-1) < 1.e-12
        v = p['Z']/gain
        maps[key] = v
        rows.append(dict(variant=key, cells=len(v), F_min=water.min(), F_mean=water.mean(),
                         F_max=water.max(), mean_deficit=deficit.mean(), depth_min=v.min(),
                         depth_p05=np.quantile(v,.05), depth_median=np.median(v),
                         depth_p95=np.quantile(v,.95), depth_max=v.max(), depth_mean=v.mean(),
                         harmonic_mean=1/np.mean(1/v), gain_sd=gain.std()))
    np.savez_compressed(base/'depth_private.npz', retention=water, **maps)
    save('depth', rows)
    print('Depth check', rows[0], flush=True)
    return maps


def main(base):
    base.mkdir(exist_ok=True, parents=True)
    prev = base.parent/'texas_m1'
    p = physics(prev)
    depth = depths(base, p)
    parent, flag, forcing, rebuilt = m1.inputs(prev)
    rows = []
    for h in HOURS:
        rain = forcing[h]
        fields = dict(date=m1.DATES.to_numpy(), parent=parent, flag=flag)
        with np.load(prev/f'fields{h:02}_private.npz') as run:
            for key in fields:
                np.testing.assert_array_equal(fields[key], run[key])
            np.testing.assert_array_equal(run['rain'], rain)
            if h == 11:
                np.testing.assert_array_equal(run['rebuilt'], rebuilt)
            for k in KM:
                field = m1.aggregate(rain, k)
                replay, before, shift = m1.simulate(parent, field, p)
                diff = max(np.max(abs(replay-run[f'm{k}'])),
                           np.max(abs(before-run[f'prior{k}'])),
                           np.max(abs(shift-run[f'shift{k}'])))
                water = np.max(abs(field.mean(1)-rain.mean(1)))
                assert diff < 1.e-12 and water < 1.e-10
                for key, z in depth.items():
                    name = key+str(k)
                    x, prior, adjust = m1.simulate(parent, field, {**p, 'Z': z})
                    err = np.max(abs(x.mean(1)-parent))
                    assert err < 1.e-12 and x.min() >= m1.LO and x.max() <= p['phi']
                    fields[name] = x
                    if key == 'z':
                        fields[f'prior{k}'], fields[f'shift{k}'] = prior, adjust
                    if key == 'tile' and k == 9:
                        assert np.max(abs(x-m1.aggregate(x,9))) < 1.e-12
                    inc = (field[365:]/z - field[365:]/p['Z']).mean(1)
                    rows.append(dict(utc=h, method=name, rain_km=k, days=len(x), cells=x.shape[1],
                                     max_m1_replay_error=diff, max_mean_error=err,
                                     max_rain_mean_error_mm=water, min_sm=x.min(), max_sm=x.max(),
                                     prior_clipped_fraction=np.mean((prior[1:]==m1.LO) |
                                                                    (prior[1:]==p['phi'])),
                                     mean_abs_correction=np.mean(abs(x[1:]-prior[1:])),
                                     mean_spatial_sd=x[365:].std(1).mean(),
                                     mean_abs_rain_term_change=np.mean(abs(inc)),
                                     max_abs_rain_term_change=np.max(abs(inc))))
        np.savez_compressed(base/f'fields{h:02}_private.npz', **fields)
        print('Finished', h, 'UTC', flush=True)
    save('conservation', rows)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
