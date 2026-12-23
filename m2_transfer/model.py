"""M1 and M2 share the original recursion, priors, bounds and daily mean target."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from archive import DATES, OUT, save

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'texas_m1'))
import balance

MODELS = ['uniform','m9','z9','m1','z1']
KEYS = ['Z','alpha','beta','phi','p1','p2','slope','intercept']


def usable(parent, phi):
    feasible = (parent>=balance.LO)&(parent<=phi)
    return np.convolve(~feasible,np.ones(31),mode='full')[:len(parent)]==0


def run(args):
    base,cell,network = args
    loss = loadmat(base/f'loss_{cell}_private.mat',simplify_cells=True)
    p = {k:float(loss[k]) for k in KEYS}
    info = dict(network=network,cell=cell,**p,segments=loss['nSeg'],intervals=loss['nLimb'],
                max_replay_error=loss['maxErr'])
    assert loss['maxErr']<2.e-6
    with np.load(base/f'rain_{cell}_private.npz') as s:
        rain = s['rain'].astype(float)
        np.testing.assert_array_equal(s['dates'],DATES.strftime('%Y%m%d').astype(int))
    with np.load(base/f'obs_{cell}_private.npz') as v:
        parent = v['parent'].astype(float)
    with np.load(base/f'depth_{cell}_private.npz') as v:
        z = v['depth']
        assert abs(1/np.mean(1/z)-p['Z'])<1.e-10
    assert np.isfinite(parent).all() and np.isfinite(rain).all() and rain.min()>=0
    target = np.clip(parent,balance.LO,p['phi'])
    keep = usable(parent,p['phi'])
    states = dict(keep=keep,target=target)
    logs = []
    for k in (9,1):
        r = balance.aggregate(rain,k)
        water = abs(r.mean(1)-rain.mean(1)).max()
        assert water<1.e-10
        for m,depth in [('m',p['Z']),('z',z)]:
            key = m+str(k)
            x,prior,shift = balance.simulate(target,r,{**p,'Z':depth})
            err = abs(x.mean(1)-target).max()
            assert err<1.e-12 and x.min()>=balance.LO and x.max()<=p['phi']
            if key=='m9':
                assert np.max(abs(x-balance.aggregate(x,9)))<1.e-12
            states[key] = x
            states['shift_'+key] = shift
            logs.append(dict(network=network,cell=cell,method=key,days=len(parent),
                             infeasible=int((parent!=target).sum()),excluded_days=int((~keep).sum()),
                             max_mean_error=err,max_precip_error_mm=water,
                             lower=x.min(),upper=x.max(),avg_correction=abs(x-prior).mean()))
    np.savez_compressed(base/f'states_{cell}_private.npz',**states)
    return info,logs


def main(b):
    s = pd.read_csv(OUT/'depth.csv')
    jobs = [(b,g.cell,g.network) for g in s.itertuples() if g.status in ('complete','supplement')]
    with ProcessPoolExecutor(6) as pool:
        results = list(pool.map(run,jobs))
    save('physics',[x[0] for x in results])
    save('conservation',[row for x in results for row in x[1]])
    print('Trajectories',4*len(results),'days per trajectory',len(DATES),flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
