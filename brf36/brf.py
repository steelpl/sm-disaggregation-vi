"""Daily adaptation of Sinha et al. (2024), WRR, section 2.5."""
import numpy as np


def empirical(source,target,x):
    """Midrank knots for ties and constant tails outside calibration support."""
    u=np.sort(source)
    v=np.sort(target)
    assert len(u)==len(v) and np.isfinite(u).all() and np.isfinite(v).all()
    val,idx,n=np.unique(u,return_index=True,return_counts=True)
    pos=idx+(n-1)/2
    return np.interp(np.interp(x,val,pos),np.arange(len(v)),v)


def quantiles(train,ground,test):
    return np.column_stack([empirical(a,b,c) for a,b,c in zip(train.T,ground.T,test.T)])


def restrict(x,original):
    z=x.copy()
    z[:,0]=np.where((z[:,0]<0)|(z[:,0]>1.2),original[:,0],z[:,0])
    z[:,1]=np.clip(np.clip(z[:,1],original[:,1]-.1,original[:,1]+.1),.01,.60)
    return z


def transform(x,y,q,reverse=False):
    """Columns of all external arrays are (rate, initial moisture)."""
    order=[1,0] if reverse else [0,1]
    s=np.linalg.cholesky(np.cov(x[:,order],rowvar=False)).T
    g=np.linalg.cholesky(np.cov(y[:,order],rowvar=False)).T
    rotation=np.linalg.solve(s,g)
    m=x.mean(0)[order]
    dest=y.mean(0)[order]
    a=(x[:,order]-m)@rotation+dest
    # Include a single application event in its centring term (Eq. 8).
    b=((q[:,order]-m)*(len(x)/(len(x)+1)))@rotation+dest
    return a[:,order],b[:,order]


def smd(truth,original,estimate):
    sd=np.vstack([truth,original,estimate]).std(axis=0,ddof=1)
    return float(np.linalg.norm((truth-estimate)/sd,axis=1).mean())


def brf(source,ground,target,reverse=False,max_iter=50,tol=.0005):
    """No target ground observations and no joint ranking of the test series."""
    assert source.shape==ground.shape and source.shape[1]==target.shape[1]==2
    assert len(source)>=30
    x0=source.copy()
    q0=target.copy()
    for m in [x0,q0]:
        m[:,1]=np.minimum(m[:,1],.6)
    x=quantiles(x0,ground,x0)
    q=quantiles(x0,ground,q0)
    qm=restrict(q,q0)
    before=prev=smd(ground,x0,x)
    for i in range(1,max_iter+1):
        tx,tq=transform(x,ground,q,reverse)
        x=restrict(quantiles(tx,ground,tx),x0)
        q=restrict(quantiles(tx,ground,tq),q0)
        now=smd(ground,x0,x)
        if prev-now<tol:break
        prev=now
    return q,qm,dict(iterations=i,initial_smd=before,final_smd=now,
                          before_r=np.corrcoef(x0.T)[0,1],after_r=np.corrcoef(x.T)[0,1],
                          reference_r=np.corrcoef(ground.T)[0,1])


def distances(lat,lon,peers):
    phi=np.deg2rad(peers.lat.values)
    lat=np.deg2rad(lat)
    dlat=phi-lat
    dlon=np.deg2rad(peers.lon.values-lon)
    h=np.sin(dlat/2)**2+np.cos(phi)*np.cos(lat)*np.sin(dlon/2)**2
    return 12742*np.arcsin(np.sqrt(np.clip(h,0,1)))


def donors(candidates,target,pooled=False,buffer=108.):
    """T2 analogue and sign selection on pre-test product descriptors."""
    km=distances(target.lat,target.lon,candidates)
    near=candidates.loc[km>=buffer].copy()
    assert len(near)>0
    if pooled:return near.index.to_numpy(),0
    v=near[['mu','pmean']].values
    dist=np.linalg.norm((v-[target.mu,target.pmean])/np.maximum(v.std(0),1.e-8),axis=1)
    n=min(125,len(v))
    top=np.argsort(dist,kind='stable')[:n]
    bias=near.bias.values
    sign=int(np.sign(np.sum(bias[top]/np.arange(1,n+1))))
    take=np.sign(bias)==sign
    take[top]=True
    return near.index[take].to_numpy(),sign
