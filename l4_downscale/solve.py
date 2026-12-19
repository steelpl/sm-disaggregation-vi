"""Nested 36 to 9 to 1 km reconstruction. No evaluation-year child or station values enter."""
import sys
from scipy.io import loadmat
from shared import (Path,np,pd,TX,GROUP,ORDER,calendar,sample,source,inputs,forward,
                    project,down,expand,write)
from dynamics import terms

# The first group is available even at the earlier Texas site.
CORE = ['uniform','original','common','transfer','previous_year','past_only','one_rain',
        'multi_rain','multi_rate','one_rate','monthly','no_rain','no_memory','no_history',
        'half_history','joint_vi','quarter_rate']
PRIOR = ['joint','separated','past_vi']
NESTED = CORE[4:]+['past_vi']


def detail(x):
    return x-expand(down(x))


def constrain(y,target,phi):
    """Add the mean shift separately in each group. Reproject rows hitting a bound."""
    z = y+(target-y.mean(axis=1))[:,None]
    bad = (z.min(1)<0)|(z.max(1)>phi)
    for k in np.flatnonzero(bad):
        z[k] = project(y[k],target[k],phi)
    return z


def multi(g,history,rain,rate=None,bias=None,feedback=True):
    """Carry the corrected dynamic residual, never re-add yesterday's static offset."""
    phi = g['phi']
    m = g['m'][:153]
    good = g['good'][:153]
    w = g['w'][:153]
    spatial = np.broadcast_to(history,(153,16))
    coarse = constrain(w[:,None]+spatial+down(rain),np.where(good,m,np.nan),phi)
    q = detail(rain)
    y = np.full_like(rain,np.nan)
    r = np.zeros(1296)
    fixed = q if bias is None else q+detail(bias)
    for t in range(len(y)):
        if not good[t]:
            r.fill(0.)
            continue
        if rate is not None:
            a,i = rate
            r = a[t]*r+i[t] if feedback else i[t].copy()
        candidate = w[t]+expand(spatial[t])+fixed[t]+r
        y[t,ORDER] = constrain(candidate[ORDER],coarse[t],phi)
        if rate is not None:
            r = y[t]-expand(coarse[t])-fixed[t]
    np.testing.assert_allclose(down(y),coarse,atol=1.e-12,rtol=0,equal_nan=True)
    return y[31:],coarse[31:]


def l4_inputs(b,s):
    dates = calendar(s.year)
    z = np.load(b/f'past_{s.cell}.npz')
    np.testing.assert_array_equal(z['years'],np.arange(s.year-3,s.year))
    a = z['contrasts']
    seasonal = a.mean((0,1))
    latest = a[-1].mean(0)
    # Use the June pattern during May spin-up, no target-year climatology.
    monthly = np.stack([a[:,dates[31:].month==m].mean((0,1)) for m in range(6,10)])
    return seasonal,latest,monthly[np.maximum(0,dates.month-6)]


def original(b,s,g):
    v = loadmat(b/f'original_{s.cell}.mat',simplify_cells=True)
    raw = v['raw'].transpose(2,0,1).reshape(122,1296)
    valid = g['good'][31:153]
    m = np.where(valid,g['m'][31:153],np.nan)
    pred = constrain(raw,m,g['phi'])
    alpha,k,slope,intercept,r2 = v['fit']
    info = dict(site=s.site,alpha=alpha,k=int(k),slope=slope,intercept=intercept,
         R2=r2,preset=v['preset'],violations=int(v['outside']),raw_closure=float(v['closure']))
    return pred,info


def run(b,s,checks):
    c = s.cell
    g = inputs(source(b),c)
    assert g['days'][:153].equals(calendar(s.year))
    t = slice(31,153)
    good = g['good'][t]
    m = g['m'][t]
    y = {'uniform':np.broadcast_to(np.where(good,m,np.nan)[:,None],(122,1296)).copy()}
    y['original'],fit = original(b,s,g)
    y['common'] = forward(g,g['common'])[t]
    from reconstruct import transferred
    y['transfer'] = forward(g,transferred(source(b),c,g))[t]
    past,one,month = l4_inputs(b,s)
    static = down(g['static'][0])
    q = (g['common']-g['static'])[:153]
    zero = np.zeros_like(q)
    x = np.load(b/f'vegetation_{c}.npz')['x']
    # Retain only the contrast within each tile before applying the frozen rate function.
    local = detail(x.transpose(0,2,1)).transpose(0,2,1)
    with np.load(b.parent/'wbm_vi'/'parameters_private.npz') as f:
        pars = {k:f[k] for k in ['rate','joint']}
    w = g['w'][:153]
    _,a,i = terms(local,w,pars['rate'],'rate')
    rate = (a,i)
    _,a2,i2 = terms(local,w,.25*pars['rate'],'rate')
    bias,aa,ii = terms(local,w,pars['joint'],'joint')
    targets = {}
    def add(key,*args,**kwargs):
        y[key],targets[key] = multi(g,*args,**kwargs)
    add('previous_year',one,zero)
    add('past_only',past,zero)
    add('one_rain',one,q)
    add('multi_rain',past,q)
    add('multi_rate',past,q,rate)
    add('one_rate',one,q,rate)
    add('monthly',month,q,rate)
    add('no_rain',past,zero,rate)
    add('no_memory',past,q,rate,feedback=False)
    add('no_history',static,q,rate)
    add('half_history',.5*(past+static),q,rate)
    add('joint_vi',past,q,(aa,ii),bias)
    add('quarter_rate',past,q,(a2,i2))
    if c!=TX:
        lb = b.parent/'local_bias'
        with np.load(lb/f'maps_{c}.npz') as old:
            np.testing.assert_allclose(old['common'],y['common'],rtol=0,atol=1e-12,equal_nan=True)
            y['joint'] = old['combined']
        y['separated'] = np.load(b.parent/'l4_recovery'/f'fine_PGMN_{c}.npz')['field']
        offset = np.load(lb/f'bias_{c}.npz')['vi']
        add('past_vi',past,q,None,offset)
    assert list(y)==CORE+([] if c==TX else PRIOR)
    for key in ['multi_rate','no_memory','joint_vi','quarter_rate']+(['past_vi'] if c!=TX else []):
        np.testing.assert_allclose(targets[key],targets['multi_rain'],rtol=0,atol=1e-12,equal_nan=True)
    for key,grid in y.items():
        assert grid.shape==(122,1296)
        assert np.isfinite(grid[good]).all() and np.isnan(grid[~good]).all()
        u = grid[good]
        err = np.max(abs(u.mean(1)-m[good]))
        err9 = np.max(abs(down(u)-targets[key][good])) if key in targets else np.nan
        assert err<1.e-12 and 0<=u.min() and u.max()<=g['phi']
        checks.append(dict(site=s.site,year=s.year,method=key,valid_days=good.sum(),
            closure36=err,closure9=err9,lower=u.min(),upper=u.max(),porosity=g['phi'],
            at_bound=np.sum((u==0)|(u==g['phi'])),fine_sd=np.sqrt(np.mean(detail(u)**2))))
    np.savez(b/f'grids_{c}.npz',**y)
    np.savez_compressed(b/f'parents_{c}.npz',**targets,m=m,good=good,flag=g['flag'][t],
        ix=g['ix'][t],w=w[31:],loss=-np.log(g['a'][t]),rate=-np.log(a[31:]))
    print(s.site,len(y),good.sum(),flush=True)
    return fit


if __name__=='__main__':
    b = Path(sys.argv[1])
    checks = []
    fits = [run(b,s,checks) for s in sample(b).itertuples()]
    write(checks,'conservation')
    write(fits,'inversion')
