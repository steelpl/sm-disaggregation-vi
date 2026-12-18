"""Offset, decay rate and wetting response. All arrays here stay on the analysis host."""
import numpy as np
from scipy.optimize import least_squares
from scipy.signal import lfilter
from drivers import centre,TILES
from dynamics import project

OFFSET=.025
RATE=.5
WET=.012
PENALTY=.25
SCALE=.05
BOUND=np.log(3.)
# six offset terms, four rate terms, one rain term
STATIC=slice(0,6)
DYNAMIC=slice(6,10)
FIXED=['full','vi_split','no_land','no_pet','no_trend','no_rain','rain9','no_rate',
       'offset','no_bias','earlier_rain','soil9','shrink']
# Update only after committing a whole block of forecasts. Never refit wetting in the loop.
RUNS={'mean':('native','both',30,PENALTY),'mean_b':('native','bias',30,PENALTY),
      'mean_k':('native','rate',30,PENALTY),'mean_all':('merged','both',30,PENALTY),
      'mean14':('native','both',14,PENALTY),'mean60':('native','both',60,PENALTY),
      'mean_weak':('native','both',30,.05),
      'nearby':('neighbors','both',30,PENALTY),'nearby_b':('neighbors','bias',30,PENALTY),
      'nearby_k':('neighbors','rate',30,PENALTY),'nearby14':('neighbors','both',14,PENALTY),
      'nearby60':('neighbors','both',60,PENALTY)}
METHODS=FIXED+list(RUNS)


def aggregate(v):
    """Replace the final pixel axis by 9 km means and return it on the 1 km grid."""
    a=v.reshape(*v.shape[:-1],4,9,4,9)
    return np.broadcast_to(a.mean((-1,-3),keepdims=True),a.shape).reshape(v.shape)


def make_driver(d,key):
    # Spatially centred rain pulse with a three-day e-folding time.
    rain=d['alt'] if key=='earlier_rain' else d['rain']
    if key=='rain9':rain=aggregate(rain)
    impulse=centre(np.log1p(rain))
    pulse=lfilter([1.],[1.,-np.exp(-1/3)],impulse,axis=0)
    z=d['z'] if key!='soil9' else aggregate(d['z'].T).T
    return dict(z=OFFSET*z,x=RATE*d['x'],q=WET*pulse,w=d['w'],a0=np.exp(-d['k0']),
                k0=d['k0'],m=d['m'],phi=float(d['phi']),flag=d['flag'])


def allowed(key):
    mask=np.ones(11,bool)
    if key in ('vi_split','no_land'):mask[1:6]=False
    if key in ('vi_split','no_pet'):mask[9]=False
    if key=='no_trend':mask[8]=False
    if key in ('vi_split','no_rain','offset'):mask[10]=False
    if key in ('no_rate','offset'):mask[DYNAMIC]=False
    if key=='no_bias':mask[STATIC]=False
    return mask


def calibrate(g,pixels,y,key):
    """Same training years, sampled-pixel loss and prior for every ablation."""
    assert len(y)==365 and len(pixels)==y.shape[1]
    ok=np.isfinite(y)
    n=ok.sum(1)
    days=n>=4
    assert days.sum()>=300
    take=ok&days[:,None]
    denom=np.sqrt(np.maximum(n,1)[:,None]*days.sum())*SCALE
    z=g['z'][pixels]
    x=g['x'][:365,pixels,:]
    w=g['w'][:365]
    prev=np.r_[w[0],w[:-1]][:,None]
    q=g['q'][:365,pixels]
    mask=allowed(key)
    penalty=1. if key=='shrink' else PENALTY
    def expand(free):
        p=np.zeros(11)
        p[mask]=free
        return p
    def residual(free):
        p=expand(free)
        ell=x@p[DYNAMIC]
        k=g['k0'][:365,None]*np.exp(BOUND*np.tanh(ell/BOUND))
        a=np.exp(-k)
        retain=np.cumprod(a,axis=0)
        deviation=retain*np.cumsum((a-g['a0'][:365,None])*prev/retain,axis=0)
        pred=z@p[STATIC]+q*p[10]+deviation
        e=pred-y
        centred=e-np.nansum(e,1)[:,None]/np.maximum(1,n)[:,None]
        return np.r_[(centred/denom)[take],np.sqrt(penalty)*free]
    lower=np.full(mask.sum(),-2.)
    if mask[10]:lower[-1]=0.
    guess=np.zeros(mask.sum())
    if mask[10]:guess[-1]=.1
    sol=least_squares(residual,guess,bounds=(lower,2.),ftol=1.e-8,gtol=1.e-8,max_nfev=100)
    assert sol.success
    return expand(sol.x)


def step(g,t,theta,p,jac=None):
    """Propagate a corrected grid and the optional derivative of its next forecast."""
    w=g['w']
    z=g['z']
    b=z@p[STATIC]+g.get('reference',0.)
    x=g['x'][t]
    h=np.tanh(x@p[DYNAMIC]/BOUND)
    k=g['k0'][t]*np.exp(BOUND*h)
    a=np.exp(-k)
    q=g['q'][t]*p[10]
    if t==0:
        raw=w[0]+b+q
        if jac is not None:prior=np.column_stack([z,np.zeros_like(x)])
    else:
        v=theta-g['m'][t-1]-b-g['q'][t-1]*p[10]
        raw=w[t]+b+q+a*v+(a-g['a0'][t])*w[t-1]
        if jac is not None:
            prior=a[:,None]*jac
            prior[:,STATIC]+=(1.-a[:,None])*z
            prior[:,DYNAMIC]-=(a*k*(1-h*h)*(v+w[t-1]))[:,None]*x
    pred=project(raw,g['m'][t],g['phi'])
    if jac is None:return pred,k,None,None,raw.mean()
    free=(pred>0.)&(pred<g['phi'])
    assert free.any()
    # Differentiating the bounded projection keeps every column mean zero.
    after=prior.copy()
    after[~free]=0.
    if free.all():after-=prior.mean(0)
    else:after[free]-=prior[free].mean(0)
    return pred,k,after,prior.mean(0),raw.mean()


def fit_update(p,p0,A,r,which,penalty):
    """Damped Gauss-Newton update around the fixed training prior."""
    use={'both':slice(0,10),'bias':STATIC,'rate':DYNAMIC}[which]
    v=p.copy()
    J=A[:,use]
    matrix=J.T@J+penalty*np.eye(J.shape[1])
    delta=np.linalg.solve(matrix,J.T@r-penalty*(p[use]-p0[use]))
    v[use]=np.clip(p[use]+.5*delta,-2.,2.)
    return v


def loop(g,p0,start,config=None,observations=None,return_fields=False,first_only=False):
    """A block ending at t updates predictions from t+1, conditional on the last map."""
    p=p0.copy()
    theta=None
    m=g['m']
    n=len(m)
    out=np.zeros((n-start,1296))
    rate=np.empty_like(out) if return_fields else None
    bias=np.empty_like(out) if return_fields else None
    audit=[]
    jac=None
    if config:
        source,which,block,penalty=config
        assert (observations is not None)==(source=='neighbors')
        if observations is not None:pixels,y=observations
        assert source in ('native','merged','neighbors')
    for t in range(n):
        i=t-start
        if config and i>=0 and i%block==0:
            jac=np.zeros((1296,10))
            rows=[]
            errors=[]
            sizes=[]
        theta,k,jac,mean_grad,prior=step(g,t,theta,p,jac)
        if i<0:continue
        out[i]=theta
        if return_fields:
            rate[i]=k
            bias[i]=g['z']@p[STATIC]+g.get('reference',0.)
        if not config:continue
        if source=='neighbors':
            good=np.isfinite(y[i])
            if good.sum()>=2:
                pick=pixels[good]
                e=y[i,good]-theta[pick]
                j=jac[pick]
                rows.append((j-j.mean(0))/np.sqrt(len(e)))
                errors.append((e-e.mean())/np.sqrt(len(e)))
                sizes.append(len(e))
        elif source=='merged' or g['flag'][t]==1:
            # The projected mean equals the observation by construction.
            # Only a forecast made BEFORE that projection can yield an innovation.
            rows.append(mean_grad[None,:])
            errors.append(np.array([m[t]-prior]))
            sizes.append(1)
        if (i+1)%block==0 and t<n-1 and sizes:
            den=SCALE*np.sqrt(len(sizes))
            J=np.vstack(rows)/den
            r=np.concatenate(errors)/den
            prev=p.copy()
            p=fit_update(p,p0,J,r,which,penalty)
            audit.append(dict(day=i+1,days=len(sizes),records=sum(sizes),
                       root_loss=SCALE*np.linalg.norm(r),sensitivity_b=SCALE*np.linalg.norm(J[:,STATIC]),
                       sensitivity_k=SCALE*np.linalg.norm(J[:,DYNAMIC]),
                       step_b=np.linalg.norm((p-prev)[STATIC]),step_k=np.linalg.norm((p-prev)[DYNAMIC]),
                       move_b=np.linalg.norm((p-p0)[STATIC]),move_k=np.linalg.norm((p-p0)[DYNAMIC]),
                       effective_df=np.sum(1-penalty/(np.linalg.eigvalsh(J.T@J)+penalty))))
            assert p[10]==p0[10]
            if first_only:
                config=None
                jac=None
    np.testing.assert_allclose(out.mean(1),m[start:],atol=1.e-12,rtol=0)
    assert out.min()>=0. and out.max()<=g['phi']
    return out,audit,rate,bias
