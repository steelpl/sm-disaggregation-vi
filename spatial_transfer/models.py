"""Regional spatial regressions and conservative map reconstruction."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from sites import OUT, SITES, OLD, NEW
from prepare import FIXED, SOIL, TERRAIN, DATES, YMD

REGIONS = ('NA','SA','EU','AF','AS','AU')
RIDGE = .25
STATIC = {'soil':SOIL,'terrain':TERRAIN,'cover':FIXED[len(SOIL+TERRAIN):],
          'soil_elev':SOIL+['elevation'],'static':FIXED}
LAGS = ['p1','p23','p47']


def data(base):
    d = pd.read_csv(base/'inventory.csv',keep_default_na=False)
    f = dict(np.load(base/'blocks.npz'))
    assert np.array_equal(YMD,f['ymd'])
    assert d.name.iloc[:len(SITES)].tolist()==list(SITES)
    assert set(d.region)==set(REGIONS)
    f['table'] = d
    f['rain'] = np.load(base/'rain.npy')[:,:-1]
    f['sm'] = f['sm'].astype(float)/1000
    f['sm'][~f['valid']] = np.nan
    return f


def centered(y):
    return y-y.mean(axis=-1,keepdims=True)


def rain_features(p):
    """p is [days minus one, pixels]. All windows end before the target UTC day."""
    p = np.asarray(p,dtype=float)
    s = np.vstack([np.zeros(p.shape[1]),p.cumsum(axis=0)])
    q = np.full((len(p)+1,p.shape[1],3),np.nan)
    for k,(lo,hi) in enumerate([(1,1),(2,3),(4,7)]):
        rain = s[8-lo:len(s)+1-lo]-s[7-hi:len(s)-hi]
        q[7:,:,k] = centered(np.log1p(np.maximum(0,rain)))
    return q


def moments(x,y):
    x = x.reshape(-1,x.shape[-1])
    y = y.ravel()
    return (x.T@x)/len(y),(x.T@y)/len(y)


def fit(gram,rhs):
    d = np.diag(gram)
    active = d > 1.e-14
    a = gram+RIDGE*np.diag(d)
    beta = np.zeros(len(rhs))
    beta[active] = np.linalg.solve(a[np.ix_(active,active)],rhs[active])
    return beta


def coordinates(d):
    a,b = np.radians(d.lat.values),np.radians(d.lon.values)
    return np.stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)],1)


def fixed_contrasts(fixed):
    return fixed-fixed.mean(axis=-2,keepdims=True)


def calibrate(base,d,year):
    # Only the background lattice can supply training moments.
    table = d['table']
    bg = np.arange(len(table)) >= len(SITES)
    stop = int((DATES.year<year).sum())
    fixed = fixed_contrasts(d['fixed'])
    n,k = len(table), len(FIXED)
    gram = np.zeros((n,k,k))
    rhs = np.zeros((n,k))
    rg = np.zeros((n,3,3))
    rb = np.zeros((n,3))
    for i in np.where(bg)[0]:
        use = d['valid'][i,:stop].copy()
        use[:7] = False
        y = centered(d['sm'][i,:stop][use])
        x = rain_features(d['rain'][i,:stop-1])[use]
        gram[i],rhs[i] = moments(fixed[i],y.mean(0))
        rg[i],rb[i] = moments(x-x.mean(0),y-y.mean(0))
    xyz = coordinates(table)
    rows, models = [], {}
    for reg in REGIONS:
        held = table.region.values==reg
        dist = cKDTree(xyz[held]).query(xyz)[0]
        km = 2*6371*np.arcsin(np.minimum(1,dist/2))
        train = bg & ~held & (km>=500)
        assert not (train & held).any() and not train[:len(SITES)].any()
        w = np.zeros(n)
        for other in REGIONS:
            if other == reg:
                continue
            sel = train & (table.region.values==other)
            assert sel.any()
            w[sel] = 1/sel.sum()
        w /= w.sum()
        def avg(a):
            return np.tensordot(w,a,axes=1)
        m = {}
        for name,fields in STATIC.items():
            j = [FIXED.index(v) for v in fields]
            m[name] = fit(avg(gram)[np.ix_(j,j)],avg(rhs)[j])
        m['rain'] = fit(avg(rg),avg(rb))
        for key,beta in m.items():
            for variable,b in zip(LAGS if key=='rain' else STATIC[key],beta):
                rows.append(dict(test_start=year,holdout=reg,train_blocks=int(train.sum()),
                            nearest_km=km[train].min(),component=key,field=variable,coefficient=b))
        models[reg] = m
    pd.DataFrame(rows).to_csv(OUT/f'coefficients_{year}.csv',index=False,float_format='%.10g')
    np.savez(base/f'models_{year}.npz',**{r+'_'+k:v for r,m in models.items() for k,v in m.items()})
    return models


def model(base,region,year):
    with np.load(base/f'models_{year}.npz') as f:
        return {k:f[region+'_'+k] for k in [*STATIC,'rain']}


def predict_parts(m,fixed,p,days,year=2023):
    z = fixed_contrasts(fixed)
    out = {}
    for name,cols in STATIC.items():
        out[name] = z[:,[FIXED.index(k) for k in cols]] @ m[name]
    v = rain_features(p)
    v -= v[7:int((DATES.year<year).sum())].mean(0)
    out['rain'] = v[days] @ m['rain']
    out['lag30'] = v[days-30] @ m['rain']
    return out


def constrain(pred,mean,phi):
    # If the measured mean exceeds proxy porosity, preserve it without adding contrasts.
    x = np.broadcast_to(pred,(len(mean),pred.shape[-1])).copy()
    x = centered(x)
    flat = mean>=phi
    x[flat] = 0.
    bad = ((x.min(1)<-mean)|(x.max(1)>phi-mean)) & ~flat
    if bad.any():
        # Project only maps that need a correction.
        y = x[bad]+mean[bad,None]
        lo,hi = -y.max(axis=1),phi-y.min(axis=1)
        for _ in range(45):
            mid = (lo+hi)/2
            u = np.clip(y+mid[:,None],0.,phi)
            low = u.mean(1)<mean[bad]
            lo[low],hi[~low] = mid[low],mid[~low]
        x[bad] = u-mean[bad,None]
    assert np.isfinite(x).all() and abs(x.mean(1)).max()<1.e-11
    assert x.shape[0]==len(mean)
    assert (x.min(1)>=-mean-1.e-11).all() and (x.max(1)<=np.maximum(phi-mean,0)+1.e-11).all()
    return x


def slope(base,d,names,yr):
    # Each donor has equal weight, retaining only native full 3 by 3 maps.
    grams,rhs=[],[]
    for b in names:
        site = 'SA' if b=='SA21' else b
        i = list(SITES).index(site)
        sel = np.flatnonzero(DATES.year==yr)
        ok = d['valid'][i,sel]
        v = np.load(base/'optical'/(b+'.npz'))
        np.testing.assert_array_equal(v['ymd'],YMD[sel])
        x = centered(v['ndvi'][ok])
        y = centered(d['sm'][i,sel[ok]])
        g,r = moments(x[...,None],y)
        grams.append(g)
        rhs.append(r)
    return float(fit(np.mean(grams,axis=0),np.mean(rhs,axis=0))[0])
