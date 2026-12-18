"""Invariance, spatial holdout and independent numerical checks."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from inputs import OUT,folder,TILES,SITES,features
from dynamics import project,terms,simulate
from simulate import predict
from evaluate import frame


def verify(base):
    rng=np.random.default_rng(20261218)
    for n in (9,1296):
        for m in (0.,.001,.20,.449,.45):
            v=rng.normal(.05,.35,n)
            z=project(v,m,.45)
            assert z.min()>=0 and z.max()<=.45
            np.testing.assert_allclose(z.mean(),m,atol=1.e-12)
            np.testing.assert_allclose(z,project(v+2.5,m,.45),atol=1.e-12)
            np.testing.assert_allclose(z,project(z,m,.45),atol=1.e-12)
    stat=pd.read_csv(OUT/'skill.csv')
    total=0
    for name in SITES:
        d=dict(np.load(base/(name+'_drivers.npz')))
        with np.load(base/(name+'_maps.npz')) as f:
            for method in f.files:
                if method in ('k','date','parent','local_bias'):continue
                a=f[method]
                assert (a>=0).all() and (a<=d['phi']).all()
                np.testing.assert_allclose(a.mean(1),f['parent'],atol=1.e-12,rtol=0)
        # Modifying all scenes from a target day onwards cannot affect that day's features.
        vi=loadmat(folder(base,name)/'vi.mat',simplify_cells=True)
        t=len(d['date'])//2
        future=vi['dates'][vi['acq'].astype(int)-1]>=d['date'][t]
        vi['sampled'][:,:,future]=.91
        x,_=features(vi,pd.to_datetime(d['date'].astype(str)))
        np.testing.assert_allclose(x[:t+1],d['x'][:t+1],atol=1.e-12)
        assert np.max(abs(x[-1]-d['x'][-1]))>.1
        # Verify the spatial score via all unordered pairs of sampled pixels.
        f,dates=frame(base,name)
        total+=len(f)
        y=f.groupby(['date','pixel'])[['observed','joint','coarse']].mean()
        for k in ['joint','coarse']:
            vals=[]
            for _,group in y.groupby(level=0):
                if len(group)<3:continue
                v=(group[k]-group.observed).to_numpy()
                vals.append(((v[:,None]-v)**2).mean()/2)
            ref=stat.query("site==@name and method=='joint' and scope=='parent'").iloc[0]
            np.testing.assert_allclose(np.sqrt(np.mean(vals)),ref.rmse if k=='joint' else ref.ref_rmse,
                                       rtol=1.e-8)
        print('PASS',name,'forecast dates, VI timing, bounds, means, spatial loss',flush=True)
    assert total==15604
    tx=dict(np.load(base/'Texas_drivers.npz'))
    tr=np.load(base/'training_private.npz')
    assert tr['y'].shape==(365,34) and tx['date'][365]==20220101
    with np.load(base/'heldout_private.npz') as h:
        held=h['joint']
    for tile in range(16):
        fp=base/f'tile_{tile:02d}_private.npz'
        assert fp.is_file()==(tile in set(TILES[tr['pixels']]))
        par=dict(np.load(fp if fp.exists() else base/'parameters_private.npz'))
        v=predict(tx,par,'joint')
        np.testing.assert_allclose(v[365:,TILES==tile],held[:,TILES==tile],atol=1.e-12)
    # Equal decay rates and zero offsets must produce uniform allocation.
    y=simulate(tx['x'],tx['w'],tx['m'],float(tx['phi']),np.zeros(6),'joint')
    np.testing.assert_allclose(y,np.broadcast_to(tx['m'][:,None],y.shape),atol=1.e-12)
    # Compare open dynamics with an independent cumulative-product trajectory.
    b,a,i=terms(tx['x'],tx['w'],par['joint'],'joint')
    cum=np.cumprod(a,axis=0)
    free=tx['w'][:,None]+b+cum*np.cumsum(i/cum,axis=0)
    alt=np.stack([project(z,m,float(tx['phi'])) for z,m in zip(free,tx['m'])])
    np.testing.assert_allclose(alt,predict(tx,par,'open'),atol=1.e-12,rtol=0)
    print('PASS all fold maps, uniform limit and independent free trajectories')


if __name__=='__main__':
    verify(Path(sys.argv[1]))
