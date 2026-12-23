"""Exploratory diagnostics. No parameter from this script feeds a simulation."""
from scoring import (pd, np, sys, Path, EVAL, MODELS, spatial, series, save, skill)
from scipy.io import loadmat


def moments(d, name):
    v, c, w = d[name+'_power'].mean(), d[name+'_cov'].mean(), d.signal.mean()
    if v < 1.e-18:
        return dict(rms_prediction=np.sqrt(v), rms_obs=np.sqrt(w))
    # Diagnostic only. Minimise the same-sample quadratic over a single multiplier.
    a = max(c/v, 0.)
    return dict(rms_prediction=np.sqrt(v), rms_obs=np.sqrt(w), r=c/np.sqrt(w*v),
                r_break_even=.5*np.sqrt(v/w), fixed_gain=(2*c-v)/w,
                best_multiplier=a, max_rescaled_gain=(2*a*c-a*a*v)/w)


def main(base):
    z = loadmat(base/'loss_private.mat', simplify_cells=True)['Z']
    rows, omitted = [], []
    for hour in [11, 0]:
        cases, weather = series(base, hour)
        with np.load(base/f'fields{hour:02}_private.npz') as f:
            rain = f['rain'][365:]
        variability = rain.reshape(-1, 4, 9, 4, 9).var((2, 4)).mean((1, 2))
        for metric, q in cases.items():
            methods = MODELS.copy()
            if metric == 'change':
                # How much does rain alone locate differential wetting?
                q['pulse'] = rain[EVAL.get_indexer(q.date), q.px.values]/z
                methods.append('pulse')
            for scale in ['parent36', 'within9']:
                d, _ = spatial(q, methods, scale)
                for subset, subset_mask in [('all', weather.rain >= 0),
                                            ('wet', weather.rain > 5), ('dry', weather.rain <= .5)]:
                    g = d[d.index.isin(weather.index[subset_mask])]
                    for method in (['m1','pulse'] if metric == 'change' else ['m1']):
                        rows.append(dict(utc=hour, scale=scale, metric=metric, subset=subset,
                                         method=method, days=len(g), **moments(g, method)))
                if scale != 'within9':
                    continue
                for n in [1, 3, 5, 10]:
                    for extra in [0, 3]:
                        top = np.argsort(variability)[-n:]
                        drop = np.unique((top[:, None]+np.arange(1+extra)).ravel())
                        g = d[~d.index.isin(EVAL[drop[drop<len(EVAL)]])]
                        omitted.append(dict(utc=hour, metric=metric, largest=n, following=extra,
                                            days=len(g), **skill(g, 'm1','m9')))
    save('diagnostics', rows)
    save('storms', omitted)


if __name__ == '__main__':
    main(Path(sys.argv[1]))