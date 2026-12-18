"""Independent checks for the Jacobian, calendar, labels, folds, means and scores."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from drivers import TILES,SITES,OUT
from dynamics import project
from model import step,loop,make_driver,RUNS,STATIC,DYNAMIC
from experiment import matches,training,observe,FIELDS
from assessment import read
from reference import offset


def jacobian(g,p,start):
    # Condition on a fixed state at the boundary, as in the block update.
    initial=project(g['m'][start-1]+g['z']@p[STATIC],g['m'][start-1],g['phi'])
    def evolve(v,with_derivative):
        z=initial.copy()
        jac=np.zeros((1296,10)) if with_derivative else None
        means=[]
        deriv=[]
        for t in range(start,start+9):
            z,_,jac,dm,m=step(g,t,z,v,jac)
            means.append(m)
            if with_derivative:deriv.append(dm)
        return np.r_[means,z],np.vstack([*deriv,jac]) if with_derivative else None
    _,exact=evolve(p,True)
    numeric=[]
    for j in range(10):
        h=np.eye(11)[j]*.00001
        numeric.append((evolve(p+h,False)[0]-evolve(p-h,False)[0])/.00002)
    err=abs(exact-np.column_stack(numeric)).max()
    assert err<5.e-7,err
    np.testing.assert_allclose(exact[9:].mean(0),0,atol=1.e-12)
    return err


def held_out(base,site,g,d,start):
    f=matches(base,site)
    # Exclude an entire area from the update. Even a changed target history
    # cannot influence its own forecast through a neighboring station average.
    tile=int(f.tile.value_counts().index[0])
    prior_tile=tile if site=='Texas' else -1
    prior=np.load(base/f'training_{prior_tile}_private.npz')['full']
    assert prior_tile not in TILES[training(base,prior_tile)[0]]
    dates=pd.to_datetime(d['date'][start:].astype(str))
    pix,y=observe(f,dates,tile)
    assert tile not in TILES[pix]
    changed=f.copy()
    changed.loc[changed.tile==tile,'observed']=.99
    p2,y2=observe(changed,dates,tile)
    np.testing.assert_array_equal(p2,pix)
    np.testing.assert_allclose(y2,y,equal_nan=True)
    target=np.load(base/(site+'_sample_private.npz'))
    pick=target['pixels'][TILES[target['pixels']]==tile]
    ix=np.flatnonzero(TILES[target['pixels']]==tile)
    fixed=loop(g,prior,start)[0]
    for method in FIELDS:
        a,_,rate,bias=loop(g,prior,start,RUNS.get(method),(pix,y) if method=='nearby' else None,True)
        for name,z in [(method,a),(method+'__decay',rate),(method+'__offset',bias)]:
            np.testing.assert_allclose(z[:,pick],target[name][:,ix],atol=1.e-12,rtol=0)
        np.testing.assert_array_equal(a[:30],fixed[:30])
        if method=='nearby':
            # Disturb non-target records in the third block. The maps through
            # its last day must be unchanged. Later maps should respond.
            y3=y.copy()
            y3[65:90]=np.where(np.isfinite(y3[65:90]),.65-y3[65:90],np.nan)
            replay=loop(g,prior,start,RUNS[method],(pix,y3))[0]
            np.testing.assert_array_equal(replay[:90],a[:90])
            assert np.max(abs(replay[90:]-a[90:]))>1.e-8
    return prior


def pairwise(base,site):
    f,_=read(base,site)
    frame=f.groupby(['date','pixel'])[['observed','full','mean','nearby','nearby_b']].mean()
    scores=pd.read_csv(OUT/'skill.csv')
    scores=scores[(scores.site==site)&(scores.scope=='parent')].set_index('method')
    vals=[]
    for _,p in frame.groupby(level=0):
        if len(p)<3:continue
        error=p.iloc[:,1:].values-p[['observed']].values
        vals.append(((error[:,None]-error[None,:])**2).mean((0,1))/2)
    np.testing.assert_allclose(np.sqrt(np.mean(vals,0)),scores.loc[frame.columns[1:],'rmse'],rtol=1.e-8)


def main(base):
    for site in SITES:
        d=dict(np.load(base/(site+'_input.npz')))
        g=make_driver(d,'full')
        start=365 if site=='Texas' else 0
        par=held_out(base,site,g,d,start)
        error=jacobian(g,par,start+5)
        # With homogeneous rates and no binding limits the sensitivity of
        # the parent prediction to a zero-mean offset is exactly zero.
        flat=par.copy()
        flat[DYNAMIC]=0.
        small=dict(g)
        small['m']=np.full_like(g['m'],.24)
        small['phi']=1.
        small['z']=g['z']*.2
        u=small['m'][0]+small['z']@flat[STATIC]
        j=np.zeros((1296,10))
        for t in range(1,16):
            u,k,j,grad,_=step(small,t,u,flat,j)
            assert abs(grad[STATIC]).max()<1.e-12
        for suffix in ['_maps.npz','_reference_maps.npz']:
            with np.load(base/(site+suffix)) as grid:
                for name in grid.files:
                    if name in ['date','parent'] or '__' in name:continue
                    a=grid[name]
                    assert a.shape==(len(grid['date']),1296)
                    np.testing.assert_allclose(a.mean(1),grid['parent'],atol=1.e-12,rtol=0)
                    assert a.min()>=0 and a.max()<=g['phi']
        pairwise(base,site)
        print('PASS',site,'maximum derivative error',error,flush=True)
    a=pd.read_csv(OUT/'reference.csv')
    a=a[(a.method=='rain_update_b')&(a.reference=='coarse')&(a.site=='all')]
    u=pd.read_csv(OUT/'additional.csv')
    u=u[(u.method=='rolling')&(u.reference=='coarse')&(u.period=='all')&(u['sample']=='original')]
    np.testing.assert_allclose(a.set_index('scope').skill.sort_index(),u.set_index('scope').skill.sort_index(),atol=1.e-10)
    print('PASS reference replay, timing, exclusion, conservation and pairwise spatial errors')


if __name__=='__main__':
    main(Path(sys.argv[1]))
