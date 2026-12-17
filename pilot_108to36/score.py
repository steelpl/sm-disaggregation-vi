"""Score paired recovery of spatial contrasts on held-out dates and regions."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from acquire import BLOCKS
from targets import DAYS, SPLIT, RESULTS
from recover import METHODS, contrast, inputs

SUBSETS = ('native', 'mixed', 'filled', 'all', 'native_fresh')
NBOOT = 5000


def read(base):
    records = {}
    for name in BLOCKS:
        d = inputs(base/name)
        with (np.load(base/name/'reference.npz') as f,
              np.load(base/name/'predictions.npz') as pred):
            assert np.array_equal(f['ymd'][SPLIT:], pred['ymd'])
            truth = f['sm'][SPLIT:]
            flag = f['flag'][SPLIT:]
            np.testing.assert_allclose(truth.mean(1), d['parent'][SPLIT:], atol=1e-12, rtol=0)
            maps = {m: pred[m] for m in METHODS}
        for m, a in maps.items():
            assert np.isfinite(a).all() and a.shape == truth.shape
            assert a.min() >= 0 and a.max() <= d['phi']
            np.testing.assert_allclose(a.mean(1), truth.mean(1), atol=1e-12, rtol=0)
        n = (flag == 1).sum(axis=1)
        use = dict(native=n == 9, mixed=(n > 0) & (n < 9), filled=n == 0,
                   all=np.ones(len(n), dtype=bool))
        assert np.all(np.sum([use['native'], use['mixed'], use['filled']], axis=0) == 1)
        # Sensitivity to the age of the optical data. Require median distance
        # <= 16 days in every one of the nine children on the observed day.
        with np.load(base / name / 'hls_1km.npz') as hls:
            age = hls['age'][SPLIT:].reshape(-1,3,36,3,36).astype(float)
        age[age < 0] = np.nan
        recent = (np.nanmedian(age, axis=(2,4)) <= 16).all(axis=(1,2))
        use['native_fresh'] = use['native'] & recent
        assert use['native_fresh'].sum() >= 30
        records[name] = dict(truth=truth, use=use, maps=maps, vi=d['vi'][SPLIT:])
    return records


def correlation(a, b, axis):
    x, y = [q-q.mean(axis=axis, keepdims=True) for q in (a,b)]
    scale = np.sqrt(np.sum(x*x, axis=axis)*np.sum(y*y, axis=axis))
    return np.divide(np.sum(x*y, axis=axis), scale,
                     out=np.full(scale.shape, np.nan), where=scale > 1e-16)


def median(x):
    return np.nanmedian(x) if np.isfinite(x).any() else np.nan


def evaluate(records):
    details = {}
    for name, r in records.items():
        for subset, use in r['use'].items():
            y = r['truth'][use]
            target = contrast(y)
            for method in METHODS:
                a = r['maps'][method][use]
                pred = contrast(a)
                e = a-y
                np.testing.assert_allclose(e, pred-target, atol=1e-12, rtol=0)
                # For equal-area, mean-conserving maps, this is an exact partition.
                fixed = np.mean(e.mean(0)**2)
                varying = np.mean(e.var(0))
                mse = np.mean(e**2)
                np.testing.assert_allclose(mse, fixed+varying, atol=1e-14)
                details[name, subset, method] = dict(
                    days=len(y), mse=mse, fixed=fixed, varying=varying,
                    power=np.mean(pred**2), cross=np.mean(pred*target),
                    pattern_r=correlation(a, y, 1), temporal_r=correlation(a, y, 0),
                    ub=e.std(0), bias=e.mean(0), rmse=np.sqrt(np.mean(e**2, axis=0)),
                    daily_mse=np.mean(e**2, axis=1))
    return details


def summarise(details):
    groups = dict(ALL=list(BLOCKS), TX=['TX_W','TX_E'], ES=['ES_W','ES_E'])
    groups.update({name: [name] for name in BLOCKS})
    rows = []
    for group, members in groups.items():
        for subset in SUBSETS:
            def avg(key, method):
                return np.mean([details[b, subset, method][key] for b in members])

            def cat(key, method):
                return np.concatenate([details[b, subset, method][key] for b in members])

            baseline = avg('mse', 'uniform')
            original = avg('mse', 'original')
            base_ub = cat('ub', 'uniform')
            for m in METHODS:
                mse = avg('mse', m)
                ub = cat('ub', m)
                power = avg('power', m)
                cross = avg('cross', m)
                assert abs(mse - (baseline + power - 2*cross)) < 1.e-12
                rows.append(dict(group=group, subset=subset, method=m,
                    block_days=sum(details[b, subset, m]['days'] for b in members),
                    cells=len(ub), spatial_rmse=np.sqrt(mse), skill=1-mse/baseline,
                    rmse_reduction_vs_original=1-np.sqrt(mse/original),
                    pattern_r=median(cat('pattern_r', m)), temporal_r=median(cat('temporal_r', m)),
                    median_ubrmse=np.median(ub), median_delta_ub=np.median(ub-base_ub),
                    n_ub_better=int((ub < base_ub-1e-12).sum()),
                    n_ub_equal=int((abs(ub-base_ub) <= 1e-12).sum()),
                    n_rmse_better=int((cat('rmse', m) < cat('rmse','uniform')-1e-12).sum()),
                    fixed_mse=avg('fixed',m), variable_mse=avg('varying',m),
                    variable_skill=1-avg('varying',m)/avg('varying','uniform'),
                    contrast_rms_ratio=np.sqrt(power/baseline),
                    contrast_cosine=(cross/np.sqrt(baseline*power) if power > 1.e-24 else np.nan),
                    pass_both=(mse < baseline-1e-14 and np.median(ub) <= np.median(base_ub)+1e-12)))
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS/'scores.csv', index=False, float_format='%.9g')
    print(table[(table.group == 'ALL') & (table.subset == 'native')][
          ['method','block_days','spatial_rmse','skill','pattern_r','median_ubrmse',
           'n_ub_better','variable_skill','pass_both']].round(6).to_string(index=False))
    print(table[(table.method == 'spatial') & (table.subset == 'native')][
          ['group','skill','rmse_reduction_vs_original','median_ubrmse',
           'median_delta_ub','contrast_rms_ratio','contrast_cosine']].round(5).to_string(index=False))
    return table


def resample(records, details):
    """Keep the same dates for all methods and blocks. No refit of the models."""
    rng = np.random.default_rng(20261217)
    ndays = len(DAYS)-SPLIT
    # Integer counts let the same calendar draws be reused across all paired tests.
    samples = np.arange(ndays)[None, :]
    starts = rng.integers(ndays, size=(NBOOT, int(np.ceil(ndays/30))))
    boot = ((starts[:, :, None] + np.arange(30)) % ndays).reshape(NBOOT, -1)[:, :ndays]
    weights = np.zeros((NBOOT+1, ndays), dtype=float)
    np.add.at(weights, (np.arange(NBOOT+1)[:, None], np.vstack([samples, boot])), 1.)
    full, temporal = {}, {}
    for name, r in records.items():
        w = weights[:, r['use']['native']]
        assert (w.sum(1) > 0).all()
        w = w / w.sum(1, keepdims=True)
        for m in METHODS:
            full[name, m] = w @ details[name, 'native', m]['daily_mse']
            err = (r['maps'][m]-r['truth'])[r['use']['native']]
            temporal[name, m] = np.sqrt(np.maximum(w @ (err**2) - (w @ err)**2, 0.))
    groups = dict(ALL=list(BLOCKS), TX=['TX_W','TX_E'], ES=['ES_W','ES_E'])
    groups.update({'omit_'+b:[a for a in BLOCKS if a != b] for b in BLOCKS})
    rows = []
    for group, members in groups.items():
        def mse(m):
            return np.mean([full[n, m] for n in members], axis=0)
        def median_ub(m):
            return np.median(np.column_stack([temporal[n, m] for n in members]), axis=1)
        base_ub = median_ub('uniform')
        spatial_rmse = np.sqrt(mse('spatial'))
        spatial_ub = median_ub('spatial')
        for m in METHODS:
            relative = 1-mse(m)/mse('uniform')
            delta = np.sqrt(mse(m))-np.sqrt(mse('uniform'))
            change = 1-np.sqrt(mse(m)/mse('original'))
            model_ub = median_ub(m)
            delta_ub = model_ub - base_ub
            row = dict(group=group, method=m)
            for key, a in [('skill', relative), ('delta_rmse', delta), ('delta_median_ub', delta_ub),
                           ('rmse_reduction_vs_original', change),
                           ('rmse_reduction_vs_uniform', 1-np.sqrt(mse(m)/mse('uniform'))),
                           ('rmse_minus_spatial', np.sqrt(mse(m))-spatial_rmse),
                           ('ub_minus_spatial', model_ub-spatial_ub)]:
                row[key] = a[0]
                row[key+'_lo'], row[key+'_hi'] = np.percentile(a[1:], [2.5,97.5])
            rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS/'uncertainty.csv', index=False, float_format='%.9g')
    print(table[table.method == 'spatial'].round(5).to_string(index=False))


def main(base):
    records = read(base)
    details = evaluate(records)
    table = summarise(details)
    resample(records, details)
    fail = table[table.subset == 'native'].spatial_rmse.isna()
    assert not fail.any()


if __name__ == '__main__':
    main(Path(sys.argv[1]))
