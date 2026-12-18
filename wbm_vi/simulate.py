"""Fit 2021 Texas coefficients and write maps outside the repository."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from inputs import OUT,SITES,TILES
from dynamics import fit,simulate,NAMES,terms

MODELS=NAMES+['open','reset','earlier','constant','joint_no_k','joint_no_b','weak','strong']


def calibrate(base,tx,omit):
    with np.load(base/'training_private.npz') as f:
        pixels,y=f['pixels'],f['y']
    use=TILES[pixels]!=omit
    assert omit not in set(TILES[pixels[use]]) and tx['date'][364]==20211231
    x=tx['x'][:365,pixels[use]]
    w=tx['w'][:365]
    y=y[:,use]
    p={name:fit(x,w,y,name) for name in NAMES}
    for name,reg in [('weak',.05),('strong',1.)]:
        p[name]=fit(x,w,y,'joint',reg)
    p['earlier']=fit(x,tx['early'][:365],y,'joint')
    return p


def predict(d,params,key):
    x,w,m,phi=[d[k] for k in ('x','w','m','phi')]
    model=key if key in NAMES else 'joint'
    mode=key if key in ('open','reset') else 'feedback'
    p=params.get(key,params['joint']).copy()
    if key=='earlier':w=d['early']
    if key=='joint_no_k':p[3:]=0.
    if key=='joint_no_b':p[:3]=0.
    if key=='constant':
        # A fixed water level forces k0 to zero in this model.
        w=np.full_like(w,.2)
    return simulate(x,w,m,float(phi),p,model,mode)


def main(base):
    drivers={k:dict(np.load(base/(k+'_drivers.npz'))) for k in SITES}
    tx=drivers['Texas']
    test=tx['date']>=20220101
    np.testing.assert_array_equal(tx['date'][test][[0,-1]],[20220101,20221107])
    # Fit a complete model for the external transfer and the known-site comparison.
    params=calibrate(base,tx,-1)
    np.savez(base/'parameters_private.npz',**params)
    print('Full coefficients',params['joint'],flush=True)
    info=[]
    for site,d in drivers.items():
        out={}
        for key in MODELS:
            y=predict(d,params,key)
            use=d['date']>=(20220101 if site=='Texas' else 20240101)
            out[key]=y[use]
            info.append(dict(site=site,method=key,days=use.sum(),grid_size=1296,
                max_mean_error=np.abs(y.mean(1)-d['m']).max(),min_sm=y.min(),max_sm=y.max(),
                bounded_days=np.sum(((y[use]==0.)|(y[use]==d['phi'])).any(1))))
        b,a,_=terms(d['x'],d['w'],params['joint'],'joint')
        np.savez_compressed(base/(site+'_maps.npz'),**out,date=d['date'][use],
            parent=d['m'][use],k=-np.log(a[use]),local_bias=b[use])
        print(site,'saved',len(out),'maps',out['joint'].shape,flush=True)
    pd.DataFrame(info).to_csv(OUT/'conservation.csv',index=False,float_format='%.10g')
    # Predictions for each 9 km tile come from a separately constrained full map.
    # These samples must never be interpreted as a single conservative mosaic.
    samples={name:np.full((test.sum(),1296),np.nan) for name in MODELS}
    with np.load(base/'Texas_maps.npz') as fp:
        trained_maps={name:fp[name] for name in MODELS}
    for tile in range(16):
        wh=TILES==tile
        with np.load(base/'training_private.npz') as f:
            trained=tile in set(TILES[f['pixels']])
        par=calibrate(base,tx,tile) if trained else params
        if trained:np.savez(base/f'tile_{tile:02d}_private.npz',**par)
        for name in MODELS:
            y=predict(tx,par,name)[test] if trained else None
            if trained:samples[name][:,wh]=y[:,wh]
            else:samples[name][:,wh]=trained_maps[name][:,wh]
        print('Completed fold',tile,flush=True)
    assert all(np.isfinite(y).all() for y in samples.values())
    np.savez_compressed(base/'heldout_private.npz',**samples)


if __name__=='__main__':
    main(Path(sys.argv[1]))
