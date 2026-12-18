"""A local relative drying rate, an additive offset and a conservative state update."""
import numpy as np
from scipy.optimize import least_squares

NAMES=['persistent','smooth','last','joint','bias','rate']
B=.04
K=.50
Y=.05
LAMBDA=.25


def design(x,method):
    if method=='last':return np.stack([x[...,0],x[...,1]+x[...,2]],axis=-1)
    if method=='persistent':return x[...,:1]
    if method=='smooth':return x[...,:2]
    return x


def terms(x,w,pars,method):
    v=design(x,method)
    n=v.shape[-1]
    b=B*(v@pars[:n]) if method!='rate' else np.zeros(v.shape[:2])
    ell=K*(v@pars[-n:]) if method!='bias' else np.zeros_like(b)
    # Relative k stays between 1/3 and 3. Net wetting days carry the anomaly.
    mult=np.exp(np.log(3.)*np.tanh(ell/np.log(3.)))
    loss=np.maximum(0.,-np.diff(np.log(w),prepend=np.log(w[0])))
    a0=np.exp(-loss)
    k=loss[:,None]*mult
    a=np.exp(-k)
    innovation=(a-a0[:,None])*np.r_[w[0],w[:-1]][:,None]
    return b,a,innovation


def fit(x,w,y,method,reg=LAMBDA):
    """Calibrate the free WBM trajectories on earlier Texas spatial contrasts."""
    assert len(x)==len(w)==len(y)==365 and x.shape[:2]==y.shape
    valid=np.isfinite(y)
    count=valid.sum(1)
    days=count>=4
    assert days.sum()>=300
    valid=valid&days[:,None]
    count=np.maximum(count,1)
    norm=np.sqrt(count[:,None]*days.sum())*Y
    n=design(x,method).shape[-1]*(1 if method in ('bias','rate') else 2)
    def objective(par):
        b,a,i=terms(x,w,par,method)
        # Vectorised equivalent of r[t] = a[t] * r[t-1] + i[t].
        retain=np.cumprod(a,axis=0)
        assert retain.min()>1.e-80
        r=retain*np.cumsum(i/retain,axis=0)
        e=(b+r-y)
        err=e-np.nansum(e,axis=1)[:,None]/count[:,None]
        return np.r_[(err/norm)[valid],np.sqrt(reg)*par]
    solution=least_squares(objective,np.zeros(n),ftol=1.e-8,gtol=1.e-8,max_nfev=80)
    assert solution.success
    return solution.x


def project(v,m,phi):
    """Least-squares shift, enforcing 0 <= moisture <= porosity and mean m."""
    u=v+(m-v.mean())
    if u.min()>=0. and u.max()<=phi:return u
    low,high=-v.max(),phi-v.min()
    for _ in range(46):
        mid=(high+low)*.5
        if np.clip(v+mid,0,phi).mean()<m:low=mid
        else:high=mid
    return np.clip(v+(low+high)*.5,0,phi)


def simulate(x,w,m,phi,pars,method,mode='feedback'):
    b,a,i=terms(x,w,pars,method)
    out=np.empty_like(b)
    r=np.zeros(x.shape[1])
    for t in range(len(x)):
        if mode=='reset':r.fill(0.)
        r=a[t]*r+i[t]
        before=w[t]+b[t]+r
        out[t]=project(before,m[t],phi)
        if mode=='feedback':
            r=out[t]-m[t]-b[t]
    np.testing.assert_allclose(out.mean(1),m,atol=1.e-12,rtol=0)
    assert out.min()>=0 and out.max()<=phi
    return out
