"""Resample entire 36 km cells, preserving years, stations and storms."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

N = 5000
SEED = 20261223


def draws(n):
    rng = np.random.default_rng(SEED)
    return np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1/n),size=N)])


def limits(x,parents):
    z = x[1:][np.isfinite(x[1:])]
    if parents<4 or len(z)<N*.8:
        return np.nan,np.nan
    return tuple(np.quantile(z,[.025,.975]))


def divide(a,b):
    return np.divide(a,b,out=np.full_like(a,np.nan,dtype=float),where=b>1.e-18)


def corr(df,x,y,groups=None):
    """Pooled Spearman or correlation of ranks centred inside each group."""
    g = df.dropna(subset=[x,y]).copy()
    if groups:
        g = g[g.groupby(groups)[x].transform('size')>=2].copy()
    n = g.cell.nunique()
    result = dict(n=len(g),parents=n,rho=np.nan,lo=np.nan,hi=np.nan)
    if n<1 or len(g)<3:
        return result
    _,ix = np.unique(g.cell,return_inverse=True)
    w = draws(n)[:,ix]
    if groups:
        z = g.groupby(groups)[[x,y]].rank(pct=True)
        z -= z.groupby([g[k] for k in groups]).transform('mean')
        a,b = z[x].to_numpy(),z[y].to_numpy()
        r = divide(w@(a*b),np.sqrt((w@(a*a))*(w@(b*b))))
    else:
        def centered(k):
            v = g[k].to_numpy()
            # Ranks recomputed under bootstrap multiplicity including ties.
            return w@(.5*np.sign(v[None,:]-v[:,None]))
        a,b = centered(x),centered(y)
        r = divide((w*a*b).sum(1),np.sqrt((w*a*a).sum(1)*(w*b*b).sum(1)))
        if np.isfinite(r[0]):
            check = np.corrcoef(rankdata(g[x]),rankdata(g[y]))[0,1]
            assert abs(check-r[0])<1.e-10
    lo,hi = limits(r,n)
    result.update(rho=r[0],lo=lo,hi=hi)
    return result


def compare(loss,model,ref):
    """Arithmetic mean over parents. Bootstrap the ratio of mean losses."""
    m = loss.groupby('cell')[[model,ref]].mean()
    n = len(m)
    assert n and np.isfinite(m.values).all()
    w = draws(n)
    a,b = (w@m.to_numpy()).T/n
    skill = 1-divide(a,b)
    lo,hi = limits(skill,n)
    return dict(model=model,reference=ref,parents=n,better=int((m[model]<m[ref]-1.e-14).sum()),
                rmse=np.sqrt(a[0]),reference_rmse=np.sqrt(b[0]),skill=skill[0],lo=lo,hi=hi)
