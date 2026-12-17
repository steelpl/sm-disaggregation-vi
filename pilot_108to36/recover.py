"""Predict held-out daily maps. Fine targets after 2023 are read only by score.py."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.io import loadmat

from acquire import BLOCKS
from targets import DAYS, SPLIT, RESULTS

PENALTY = .25
METHODS = ('uniform', 'original', 'proportional', 'spatial', 'static_vi',
           'one_slope', 'nearby', 'coarse_only', 'local_history')


def contrast(a):
    return a - a.mean(axis=1, keepdims=True)


def flatten(a):
    assert a.shape[:2] == (3, 3)
    return a.transpose(2, 0, 1).reshape(-1, 9).astype(float)


def inputs(folder):
    parent = loadmat(folder / 'parent.mat', simplify_cells=True)
    optical = loadmat(folder / 'vegetation.mat', simplify_cells=True)
    ymd = DAYS.strftime('%Y%m%d').astype(int)
    assert np.array_equal(ymd, parent['ymd']) and np.array_equal(ymd, optical['ymd'])
    assert parent['nfit'] == SPLIT
    return dict(parent=parent['sm'], phi=float(parent['phi']), vi=flatten(optical['vi']))


def native_training(folder):
    with np.load(folder / 'reference.npz') as f:
        assert f['ymd'][SPLIT-1] == 20231231
        use = (f['flag'][:SPLIT] == 1).all(1)
        return use, contrast(f['sm'][:SPLIT][use])


def features(vi, variant='spatial'):
    x = contrast(vi)
    z = np.broadcast_to(x[:SPLIT].mean(0), x.shape)
    if variant == 'static_vi':
        return z[..., None]
    if variant == 'one_slope':
        return x[..., None]
    return np.stack((z, x-z), axis=-1)


def fit(donors, variant='spatial'):
    """Average within-block second moments before the ridge penalty."""
    grams, rhs = [], []
    for vi, use, target in donors:
        X = features(vi[:SPLIT], variant)[use]
        assert X.shape[:2] == target.shape
        X = X.reshape(-1, X.shape[-1])
        y = target.ravel()
        grams.append(X.T @ X / len(y))
        rhs.append(X.T @ y / len(y))
    gram = np.mean(grams, axis=0)
    assert np.all(np.diag(gram) > 0)
    return np.linalg.solve(gram + PENALTY*np.diag(np.diag(gram)), np.mean(rhs, axis=0))


def project(maps, parent, upper):
    """Least-squares projection on a bounded, constant-mean set."""
    assert np.isfinite(maps).all() and ((parent > 0) & (parent < upper)).all()
    lo, hi = -maps.max(axis=1), upper - maps.min(axis=1)
    for _ in range(54):
        mid = (lo + hi)/2
        result = np.clip(maps + mid[:, None], 0., upper)
        less = result.mean(axis=1) < parent
        lo = np.where(less, mid, lo)
        hi = np.where(less, hi, mid)
    np.testing.assert_allclose(result.mean(1), parent, atol=1.e-12, rtol=0)
    return result


def spatial_predictions(name, data, training):
    # Only 108 km SM and HLS are needed in the target block.
    region = name[:2]
    far = [b for b in BLOCKS if b[:2] != region]
    near = [b for b in BLOCKS if b[:2] == region and b != name]
    assert len(far) == 2 and len(near) == 1
    estimates, coefficients = {}, []
    for method in ('spatial', 'static_vi', 'one_slope', 'nearby', 'coarse_only'):
        if method == 'coarse_only':
            # Use two coarse locations as the spatial calibration pair.
            names = [name] + near
            coarse_vi = np.column_stack([data[b]['vi'][:SPLIT].mean(1) for b in names])
            coarse_sm = np.column_stack([data[b]['parent'][:SPLIT] for b in names])
            donors = [(coarse_vi, np.ones(SPLIT, bool), contrast(coarse_sm))]
        else:
            names = near if method == 'nearby' else far
            assert name not in names
            donors = [(data[b]['vi'][:SPLIT], *training[b]) for b in names]
        beta = fit(donors, method)
        v = features(data[name]['vi'], method)[SPLIT:]
        estimates[method] = data[name]['parent'][SPLIT:, None] + v @ beta
        coefficients.append(dict(block=name, method=method, donors='+'.join(names),
                            fit_parent_days=sum(int(use.sum()) for _, use, _ in donors),
                            single=beta[0] if method == 'one_slope' else np.nan,
                            persistent=beta[0] if method != 'one_slope' else np.nan,
                            variable=beta[1] if len(beta) > 1 else np.nan))
    return estimates, coefficients


def run(base):
    data = {b: inputs(base / b) for b in BLOCKS}
    train = {b: native_training(base / b) for b in BLOCKS}
    params, coefs, checks = [], [], []
    for name, d in data.items():
        folder = base / name
        out = loadmat(folder / 'original.mat', simplify_cells=True)
        assert np.array_equal(out['dates'], DAYS[SPLIT:].strftime('%Y%m%d').astype(int))
        params.append(dict(block=name, preset=out['preset'], gain=out['gain'],
                      fallback_days=out['fallback'].sum(),
                      **{k: out['par'][k] for k in ('alpha', 'k', 'L', 'I', 'R2')}))
        parent = d['parent'][SPLIT:]
        raw, coeff = spatial_predictions(name, data, train)
        coefs.extend(coeff)
        raw['uniform'] = np.tile(parent[:, None], (1, 9))
        raw['original'] = flatten(out['original'])
        raw['proportional'] = flatten(out['proportional'])
        raw['local_history'] = parent[:, None] + train[name][1].mean(axis=0)
        expected = parent[:, None]*d['vi'][SPLIT:]/d['vi'][SPLIT:].mean(1, keepdims=True)
        np.testing.assert_allclose(expected, raw['proportional'], atol=2.e-7, rtol=1.e-6)
        maps = {}
        for method in METHODS:
            a = raw[method]
            assert a.shape == (len(parent), 9)
            projected = project(a, parent, d['phi']) if method != 'uniform' else a
            maps[method] = projected
            checks.append(dict(block=name, method=method, pre_min=a.min(), pre_max=a.max(),
                          raw_outside=((a < 0) | (a > d['phi'])).sum(),
                          raw_max_error=abs(a.mean(1)-parent).max(),
                          max_mean_error=abs(projected.mean(1)-parent).max(),
                          lower=projected.min(), upper=projected.max(), phi=d['phi']))
        np.savez_compressed(folder / 'predictions.npz', **maps, ymd=out['dates'])
        print(name, 'saved', len(maps), 'methods', flush=True)
    for key, rows in [('inversion', params), ('slopes', coefs), ('checks', checks)]:
        pd.DataFrame(rows).to_csv(RESULTS / (key+'.csv'), index=False, float_format='%.9g')


if __name__ == '__main__':
    run(Path(sys.argv[1]))
