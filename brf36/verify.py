"""Replication checks against the archived inputs, run with assertions enabled."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from score import data,main_panel,support,OUT
from predict import cols,panel,forecast,KEYS,MODELS
from brf import transform


def check_fit(d,key):
    rates=np.geomspace(.0001,4,2001)
    for span,group in d[d[key+'ok']].groupby('span'):
        t=np.arange(span+1)
        a=1-np.exp(-rates[:,None]*t)
        yy=group[[key+str(i) for i in t]].values
        fit=group[key+'f'].values[:,None]
        k=group[key+'k'].values[:,None]
        pred=fit+(yy[:,:1]-fit)*np.exp(-k*t)
        loss=((yy-pred)**2).sum(1)
        for i in range(0,len(yy),80):
            y=yy[i:i+80]
            delta=y[:,:1]-y
            s=delta@a.T
            r=(a*a).sum(1)
            amplitude=np.clip(s/r,y[:,:1]-y.min(1)[:,None],y[:,:1])
            trial=(delta*delta).sum(1)[:,None]-2*s*amplitude+r*amplitude**2
            assert np.max(loss[i:i+80]-trial.min(1))<1.e-10


def main(base):
    d=main_panel(data(base)).reset_index(drop=True)
    assert support(d)==dict(networks=6,cells=226,blocks=39,windows=1777,adjustable=913,paired=698)
    z=pd.read_csv(base/'events_private.csv.gz')
    train,test=panel(z)
    assert len(train)==1311
    target=z.year>=2023
    orig=z[(z.clock=='previous')&z.warm]
    for key in ['m','g']:check_fit(orig,key)
    for key in [c for c in z if c.startswith('g')]+['bias','ntrain','nsite']:
        z.loc[target,key]=False if z[key].dtype==bool else -987
    t,u=panel(z)
    pd.testing.assert_frame_equal(train,t)
    pd.testing.assert_frame_equal(test,u)
    replay,audit=forecast(t,u,quiet=True)
    assert audit.distance.min()>=108
    saved=pd.read_csv(base/'primary_pred_private.csv.gz')
    for name in MODELS:
        np.testing.assert_allclose(saved[cols(name+'_')],replay[cols(name+'_')],atol=1.e-12)
    rain=np.load(base/'rain_private.npz')
    grid=np.searchsorted(rain['cells'],d.cell.values)
    assert (rain['precip'][d.t.values,grid]>5).all()
    for k in range(1,5):assert (rain['precip'][d.t.values+k,grid]<=2).all()
    y=d[cols('g')].values
    raw=d[cols('m')].values
    s=pd.read_csv(OUT/'scores.csv').query("sample=='primary' and weight=='network'").set_index('method')
    for name in MODELS:
        e=d[cols(name+'_')].values-y
        if name in ('brf','qm','curve','initial_only','rate_only'):
            np.testing.assert_array_equal(d.loc[~d.mok,cols(name+'_')].values,raw[~d.mok])
        for key,loss in [('level',np.mean(e[:,1:]**2,1)),('decline4',(e[:,0]-e[:,4])**2)]:
            v=pd.Series(loss).groupby([d.network,d.cell]).mean().groupby(level=0).mean()
            np.testing.assert_allclose(np.sqrt(v.mean()),s.loc[name,key],rtol=1.e-8)
    with np.load(base/'centred_private.npz') as estimates:
        for name,v in estimates.items():
            np.testing.assert_allclose(v.mean(1),raw.mean(1),atol=1.e-12)
            native=d[cols('s')].values==1
            if name.startswith('gap_'):np.testing.assert_array_equal(v[native],raw[native])
    x=train[['mk','m0']].values
    y=train[['gk','g0']].values
    for order in [False,True]:
        mapped,_=transform(x,y,x[:1],order)
        np.testing.assert_allclose(np.cov(mapped.T),np.cov(y.T),atol=1.e-12)
    print('PASS. Fit grid, held-out labels, donors, rain, forecast, scores, bounds and covariance.')


if __name__=='__main__':
    main(Path(sys.argv[1]))
