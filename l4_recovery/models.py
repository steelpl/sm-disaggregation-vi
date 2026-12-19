"""Run the frozen WBM branches and the prespecified spatial decompositions."""
import sys
from scipy.io import loadmat
from study import (Path, np, sites, source, inputs, forward, project, output, SPIN, TEST,
                   expand, block, down, tile)
from calibration import calibration
from gains import estimate

STREAMS = ['L4mean','PGMN']
FROZEN = {'joint':'combined','replay':'separate','land':'land','soil':'soil','soil_vi':'soil_vi'}


def bound(x,m,phi):
    """Common bounded projection applied at the spatial resolution of x."""
    y = x+(m-x.mean(axis=1))[:,None]
    for t in np.flatnonzero((y.min(axis=1)<0)|(y.max(axis=1)>phi)):
        y[t] = project(x[t],m[t],phi)
    return y


def nested(out9,detail,phi):
    """Keep the 9 km solution exactly when adding vegetation detail at 1 km."""
    p = expand(out9)+detail
    if np.nanmin(p)<0 or np.nanmax(p)>phi:
        for j in range(16):
            mask = tile(np.arange(1296))==j
            p[:,mask] = bound(p[:,mask],out9[:,j],phi)
    np.testing.assert_allclose(down(p),out9,atol=1e-12,rtol=0)
    return p


def original(b,s):
    vi = loadmat(b/f'vi_output_{s.cell}.mat',squeeze_me=True)
    alpha,k,slope,intercept,r2 = vi['fit']
    row = dict(site=s.site,preset=vi['preset'],alpha=alpha,k=int(k),slope=slope,
               intercept=intercept,fit_R2=r2,fallback_L4=vi['fallback'][:,0].sum(),
               fallback_PGMN=vi['fallback'][:,1].sum(),raw_outside=int(vi['outside']),
               raw_closure=vi['raw_error'])
    return {k:vi[k].transpose(3,2,0,1).reshape(2,122,16)
            for k in ['original','proportional']},row


def reconstruct(b,s,cross,checks,gain):
    c = s.cell
    g = inputs(source(b),c)
    assert g['days'][:len(SPIN)].equals(SPIN)
    phi = g['phi']
    with np.load(b.parent/'local_bias'/f'bias_{c}.npz') as f:
        bias = {k:f[k] for k in set(FROZEN.values()) | {'vi'}}
    soil = down(bias['soil'])
    veg = down(bias['vi'])
    veg1 = bias['vi']-expand(veg)
    np.testing.assert_allclose(down(veg1),0,atol=1e-14)
    contrast18 = block(soil)+veg-block(veg)
    vi,fit = original(b,s)
    means = np.stack((np.load(b/f'mean_2024_{c}.npy'),g['m'][:len(SPIN)]))
    mask = np.isfinite(means)&(means>=0)&(means<=phi)
    testgood = mask[:,31:].all(0)
    rain = (g['common']-g['static'])[:len(SPIN)]
    test = down(rain[31:])
    lag = np.load(source(b)/f'obs_{c}_private.npz')['seconds'][g['ix'][31:153]]
    hh = 7.5 if c%1000>400 else 13.5
    for i,name in enumerate(STREAMS):
        h = dict(g,m=means[i],good=mask[i])
        m = np.where(mask[i,31:],means[i,31:],np.nan)
        base = forward(h,g['common'][:len(SPIN)])[31:]
        common = down(base)
        maps = dict(uniform=np.broadcast_to(m[:,None],common.shape).copy(),common=common,
                    static=down(forward(h,g['static'][:len(SPIN)])[31:]),
                    rain=down(forward(h,rain)[31:]))
        for key in vi:
            maps[key] = bound(vi[key][i],m,phi)
        # Reproduce the earlier experiment on its native 1 km grid before aggregating.
        for key,sourcekey in FROZEN.items():
            maps[key] = down(bound(base+bias[sourcekey],m,phi))
        if name == 'PGMN':
            with np.load(b.parent/'local_bias'/f'maps_{c}.npz') as prev:
                np.testing.assert_array_equal(prev['good'],mask[i,31:])
                for key,sourcekey in dict(FROZEN,common='common').items():
                    np.testing.assert_allclose(maps[key],down(prev[sourcekey]),rtol=0,
                                               atol=1e-12,equal_nan=True)
        # Reserve VI for the within-9 km allocation. Enforce each 9 km target separately.
        maps['split'] = bound(common+soil,m,phi)
        fine = nested(maps['split'],veg1,phi)
        np.savez_compressed(b/f'fine_{name}_{c}.npz',field=fine)
        maps['split18'] = bound(common+contrast18,m,phi)
        maps['no_shared'] = bound(maps['rain']+soil,m,phi)
        for key,x in cross.items():
            maps[key] = bound(m[:,None]+x+(0 if key=='history' else test),m,phi)
        maps['history_rain'] = bound(m[:,None]+cross['history']+test,m,phi)
        # Post hoc amplitude diagnostic, using only donors' earlier L4 labels.
        stat = gain['static']*down(g['static'][0])
        maps['gain_static'] = bound(m[:,None]+stat+test,m,phi)
        maps['gain_both'] = bound(m[:,None]+stat+gain['rain']*(test-gain['offset']),m,phi)
        for key,p in maps.items():
            ok = mask[i,31:]
            assert p.shape == (len(TEST),16)
            assert np.isfinite(p).all(1).tolist()==ok.tolist()
            err = np.max(abs(p[ok].mean(1)-m[ok]))
            assert err<1e-12 and np.min(p[ok])>=0 and np.max(p[ok])<=phi
            checks.append(dict(site=s.site,stream=name,method=key,valid=ok.sum(),
                           paired=testgood.sum(),max_closure=err,min_moisture=p[ok].min(),
                           max_moisture=p[ok].max(),max_over_phi=(p[ok]-phi).max()))
        np.savez_compressed(b/f'pred_{name}_{c}.npz',**maps,valid=testgood,m=m,
                  flag=g['flag'][31:153],lag=np.abs(lag/3600-hh),ix=g['ix'][31:153])
    return fit


def main(b):
    table = sites(b)
    cross = calibration(b,table)
    gains = estimate(b,table)
    checks, fits = [],[]
    for s in table.itertuples():
        fits.append(reconstruct(b,s,cross[s.cell],checks,gains[s.cell]))
        print(s.site,'done')
    output(checks,'conservation')
    output(fits,'inversion')


if __name__=='__main__':
    main(Path(sys.argv[1]))
