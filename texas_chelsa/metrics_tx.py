"""Uncertainty from resampling whole calendar blocks, never pixels or stations."""
import numpy as np
from functools import lru_cache

@lru_cache(maxsize=None)
def weights(n=365,block=30):
    rng=np.random.default_rng(20261217)
    start=rng.integers(n,size=(5000,(n+block-1)//block))
    seq=((start[:,:,None]+np.arange(block))%n).reshape(5000,-1)[:,:n]
    w=np.zeros((5001,n))
    w[0]=1.
    np.add.at(w,(np.arange(1,5001)[:,None],seq),1.)
    return w


def gain(loss,ref,day,block=30):
    w=weights(365,block)[:,day]
    ratio=(w@np.column_stack([np.asarray(loss),np.asarray(ref)]))
    ok=ratio[:,1]>1.e-16
    assert ok[0]
    scores=1-ratio[ok,0]/ratio[ok,1]
    lo,hi=np.percentile(scores[1:],[2.5,97.5])
    return dict(skill=scores[0],lo=lo,hi=hi,draws=len(scores)-1)


def corr(x,y):
    x=np.asarray(x,dtype=float).ravel()
    y=np.asarray(y,dtype=float).ravel()
    if x.std()<1.e-10 or y.std()<1.e-10:
        return np.nan
    return np.corrcoef(x,y)[0,1]


def parts(a):
    """Total contrast = contrast of 9 km means + deviations within each 9 km area."""
    a=np.asarray(a,dtype=float)
    b=a.reshape(len(a),4,9,4,9)
    pooled=b.mean((2,4))
    fine=b-pooled[:,:,None,:,None]
    broad=pooled.reshape(len(a),16)
    parent=a-a.mean(1,keepdims=True)
    broad=broad-broad.mean(1,keepdims=True)
    fine=fine.reshape(a.shape)
    np.testing.assert_allclose((parent**2).mean(1),(broad**2).mean(1)+(fine**2).mean(1),atol=1.e-10)
    return dict(parent36=parent,between9=broad,within9=fine)
