"""Independent array checks of every M2 map and matched daily MSE."""
from scipy.io import loadmat
from simulate import Path, sys, np, pd, HOURS, KM, MAIN, EXTRA, OUT, save


def depth_check(base, p):
    with np.load(base.parent/'simple_offsets'/'grids_101218.npz') as f:
        d = p['phi']-f['f'].reshape(36,36)
        assert f['mask'].all()
    maps = {}
    with np.load(base/'depth_private.npz') as z:
        for tag in ['z','half','reverse','tile']:
            local = d.copy()
            if tag == 'half':
                local = .5*(d+d.mean())
            if tag == 'reverse':
                local = 2*d.mean()-d
            if tag == 'tile':
                for r in range(0,36,9):
                    for c in range(0,36,9):
                        local[r:r+9,c:c+9] = d[r:r+9,c:c+9].mean()
            maps[tag] = p['Z']*d.mean()/local.ravel()
            np.testing.assert_allclose(maps[tag], z[tag], rtol=0, atol=1.e-11)
    return maps


def fields(base, hour):
    prev = base.parent/'texas_m1'
    p = loadmat(prev/'loss_private.mat', simplify_cells=True)
    depths = depth_check(base,p)
    lo, hi = .02, p['phi']
    nodes = [lo, p['p1'], p['p2'], hi]
    a, b = np.asarray(nodes[1:3])*p['slope']+p['intercept']
    rates = [0., a, b, b+p['alpha']*(hi-p['p2'])]
    rr, cc = np.indices((36,36))
    error = 0.
    with np.load(prev/f'fields{hour:02}_private.npz') as f:
        rain, target = f['rain'], f['parent']
    with np.load(base/f'fields{hour:02}_private.npz') as f:
        for k in KM:
            groups = (rr//k*(36//k)+cc//k).ravel()
            coarse = np.stack([np.bincount(groups, weights=v)[groups]/(k*k) for v in rain])
            for tag, z in depths.items():
                state = f[tag+str(k)]
                np.testing.assert_array_equal(state[0], np.full(1296,target[0]))
                x = state[:-1]
                trial = np.clip(x+coarse[1:]/z-np.interp(x,nodes,rates), lo, hi)
                sol = state[1:]
                interior = (sol>lo)&(sol<hi)
                assert interior.any(1).all()
                adjust = np.where(interior, sol-trial, 0.).sum(1)/interior.sum(1)
                computed = np.clip(trial+adjust[:,None], lo, hi)
                error = max(error, np.max(abs(computed-sol)), np.max(abs(state.mean(1)-target)))
                if tag=='z':
                    error = max(error, np.max(abs(trial-f[f'prior{k}'][1:])),
                                np.max(abs(adjust-f[f'shift{k}'][1:])))
    assert error < 1.e-12
    return error


def spatial(base, hour):
    with np.load(base.parent/'texas_drydown'/'series_private.npz') as obs:
        y, pixels, tiles = obs['y'], obs['pixel'], obs['tile']
    names = MAIN+EXTRA+['d9','d1']
    prev = base.parent/'texas_m1'
    with np.load(prev/f'fields{hour:02}_private.npz') as a, \
            np.load(base/f'fields{hour:02}_private.npz') as b:
        v = {key:(a if key.startswith('m') else b)[key][:,pixels] for key in MAIN+EXTRA}
        for k in KM:
            v[f'd{k}'] = v[f'z{k}']-v[f'm{k}']
        model = np.stack([v[key] for key in names], axis=-1)
        parent = a['parent']
    arr = np.concatenate([y[:,:,None], model], axis=-1)
    offset = arr[:311].mean(axis=0)
    ok = np.isfinite(y[:311])
    offset[:,0] = (np.nansum(y[:311]-parent[:311,None],axis=0) /
                   np.maximum(ok.sum(axis=0),1)+parent[:311].mean())
    offset[ok.sum(0) < 60, 0] = np.nan
    cases = {'level':arr[365:], 'change':np.diff(arr[365:],axis=0), 'anomaly':arr[365:]-offset}
    maxerr = 0.
    scores = pd.read_csv(OUT/'paired.csv')
    for metric, case in cases.items():
        levels = {'parent36':[], 'within9':[]}
        for rows in case:
            valid = np.isfinite(rows[:,0])
            ids, inv = np.unique(pixels[valid], return_inverse=True)
            group = np.zeros((len(ids), rows.shape[1]))
            np.add.at(group, inv, rows[valid])
            group /= np.bincount(inv)[:,None]
            error = group[:,1:]-group[:,[0]]
            levels['parent36'].append(error.var(axis=0))
            units = ids//36//9*4+ids%36//9
            by_tile = [error[units==tile].var(axis=0) for tile in np.unique(tiles)
                       if (units==tile).sum() >= 2]
            assert len(by_tile)
            levels['within9'].append(np.mean(by_tile,axis=0))
        for key, seq in levels.items():
            day = pd.read_csv(base/f'loss_{hour:02}_{metric}_{key}_private.csv')
            maxerr = max(maxerr, np.max(abs(np.array(seq)-day[names].values)))
            infer = scores[(scores.utc==hour)&(scores.metric==metric)&(scores.scale==key)&
                           (scores.subset=='all')&(scores.block==30)]
            assert len(infer)==5
            mse = dict(zip(names, np.mean(seq,axis=0)))
            for row in infer.itertuples():
                assert abs(1-mse[row.method]/mse[row.reference]-row.skill) < 1.e-10
    assert maxerr < 1.e-12
    return maxerr


if __name__ == '__main__':
    base = Path(sys.argv[1])
    rows = [dict(utc=h, max_balance_error=fields(base,h), max_daily_mse_error=spatial(base,h),
                 maps_checked=8*676, updates_checked=8*675*1296) for h in HOURS]
    save('audit', rows)
    print(rows)
