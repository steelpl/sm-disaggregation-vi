"""Check the mean-constrained trajectories and scores with separate calculations."""
from scipy.io import loadmat
from balance import Path, sys, np, pd, EVAL, SCALES, OUT, save


def fields(base, hour):
    p = loadmat(base/'loss_private.mat', simplify_cells=True)
    lo, hi = .02, p['phi']
    nodes = [lo, p['p1'], p['p2'], hi]
    a, b = np.asarray(nodes[1:3])*p['slope']+p['intercept']
    rates = [0., a, b, b + p['alpha']*(hi-p['p2'])]
    rr, cc = np.indices((36, 36))
    error = 0.
    with np.load(base/f'fields{hour:02}_private.npz') as f:
        rain, target = f['rain'], f['parent']
        for k in SCALES:
            groups = (rr//k*(36//k)+cc//k).ravel()
            coarse = np.stack([np.bincount(groups, weights=v)[groups]/(k*k) for v in rain])
            state = f[f'm{k}']
            np.testing.assert_array_equal(state[0], np.full(1296, target[0]))
            # Distinct rainfall aggregation and piecewise linear interpolation.
            x = state[:-1]
            trial = np.clip(x + coarse[1:]/p['Z'] - np.interp(x, nodes, rates), lo, hi)
            # A feasible field with a common shift on the interior and the
            # corresponding clipped endpoints is the unique projection.
            sol = state[1:]
            interior = (sol > lo) & (sol < hi)
            assert interior.any(1).all()
            adjust = np.where(interior, sol-trial, 0.).sum(1)/interior.sum(1)
            computed = np.clip(trial+adjust[:,None], lo, hi)
            error = max(error, np.max(abs(computed-sol)),
                        np.max(abs(trial-f[f'prior{k}'][1:])),
                        np.max(abs(state.mean(1)-target)))
    assert error < 1.e-12
    return error


def spatial(base, hour):
    estimates = pd.read_csv(OUT/'spatial.csv')
    with np.load(base.parent/'texas_drydown'/'series_private.npz') as obs:
        y, pixels, tiles = obs['y'], obs['pixel'], obs['tile']
    with np.load(base/f'fields{hour:02}_private.npz') as f:
        model = np.stack([f[f'm{k}'][:,pixels] for k in SCALES], axis=-1)
        parent = f['parent']
    # Build an independent time-by-site-by-method cube.
    arr = np.concatenate([y[:,:,None], model], axis=-1)
    offset = arr[:311].mean(axis=0)
    ok = np.isfinite(y[:311])
    offset[:,0] = (np.nansum(y[:311]-parent[:311,None],axis=0) /
                   np.maximum(ok.sum(axis=0),1) + parent[:311].mean())
    offset[ok.sum(0) < 60, 0] = np.nan
    cases = {'level': arr[365:], 'change': np.diff(arr[365:], axis=0),
             'anomaly': arr[365:]-offset}
    maxerr = 0.
    for metric, case in cases.items():
        levels = {'parent36': [], 'within9': []}
        for rows in case:
            valid = np.isfinite(rows[:,0])
            ids, inv = np.unique(pixels[valid], return_inverse=True)
            group = np.zeros((len(ids), rows.shape[1]))
            np.add.at(group, inv, rows[valid])
            group /= np.bincount(inv)[:,None]
            error = group[:,1:]-group[:,[0]]
            levels['parent36'].append(error.var(axis=0))
            units = ids//36//9*4+ids%36//9
            tiles_mse = [error[units == tile].var(axis=0)
                         for tile in np.unique(tiles) if (units == tile).sum() >= 2]
            assert len(tiles_mse)
            levels['within9'].append(np.mean(tiles_mse, axis=0))
        for key, seq in levels.items():
            day = pd.read_csv(base/f'loss_{hour:02}_{metric}_{key}_private.csv')
            model_names = [f'm{k}' for k in SCALES]
            maxerr = max(maxerr, np.max(abs(np.array(seq)-day[model_names].values)))
            ref = estimates[(estimates.metric==metric)&(estimates.scale==key)&
                            (estimates.utc==hour)&(estimates.subset=='all')].set_index('method')
            np.testing.assert_allclose(np.sqrt(np.mean(seq, axis=0)), ref.loc[model_names,'rmse'],
                                       rtol=0, atol=1.e-11)
    assert maxerr < 1.e-12
    return maxerr


if __name__ == '__main__':
    base = Path(sys.argv[1])
    rows = [dict(utc=h, max_balance_error=fields(base,h), max_daily_mse_error=spatial(base,h),
                 maps_checked=len(SCALES)*676, updates_checked=len(SCALES)*675*1296)
            for h in [11,0]]
    save('audit', rows)
    print(rows)