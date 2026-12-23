"""Independent numerical checks of water balances and daily spatial errors."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from archive import DATES, OUT, save
from model import MODELS


def equations(b,c,states):
    src = loadmat(b/f'loss_{c}_private.mat',simplify_cells=True)
    lo,phi = .02,src['phi']
    knots = [lo,src['p1'],src['p2'],phi]
    m1,m2 = np.array(knots[1:3])*src['slope']+src['intercept']
    rates = [0,m1,m2,m2+src['alpha']*(phi-src['p2'])]
    with np.load(b/f'depth_{c}_private.npz') as d:
        deficit = phi-d['retention']
        gain = deficit/deficit.mean()
    with np.load(b/f'rain_{c}_private.npz') as a:
        rain = a['rain'].astype(float)
    with np.load(b/f'obs_{c}_private.npz') as a:
        parent = np.clip(a['parent'],lo,phi)
        ok = np.ones(len(parent),bool)
        for ix in np.where(parent!=a['parent'])[0]:
            ok[ix:ix+31] = False
        np.testing.assert_array_equal(ok,states['keep'])
    err = 0.
    groups = np.arange(1296)//324*4+np.arange(1296)%36//9
    coarse = np.stack([np.bincount(groups,weights=row)[groups]/81 for row in rain])
    for key in MODELS[1:]:
        q = coarse if key.endswith('9') else rain
        x = states[key]
        inc = q/src['Z']*(gain if key.startswith('z') else 1)
        y = np.clip(x[:-1]+inc[1:]-np.interp(x[:-1],knots,rates),lo,phi)
        rebuilt = np.clip(y+states['shift_'+key][1:,None],lo,phi)
        err = max(err,abs(rebuilt-x[1:]).max(),abs(x[0]-parent[0]).max(),abs(x.mean(1)-parent).max())
    assert err<1.e-11
    return err


def spatial(b,c,states,units,daily):
    with np.load(b/f'obs_{c}_private.npz') as a:
        y,px,tile = a['y'],a['pixel'],a['tile']
    y[~states['keep']] = np.nan
    error = np.stack([np.repeat(states['target'][:,None],len(px),axis=1)]+
                     [states[k][:,px] for k in MODELS[1:]],axis=2)-y[:,:,None]
    rows = 0
    worst = 0.
    for year in [2023,2024]:
        target = np.flatnonzero((DATES.year==year)&(DATES.month>=6)&(DATES.month<=9))
        for metric in ['level','change','anomaly','earlier','earlier_common']:
            e = error[target].copy()
            if metric=='change':
                e -= error[target-1]
            elif metric in ('anomaly','earlier','earlier_common'):
                begin = year-1 if metric=='anomaly' else 2022
                selected = (DATES.year>=begin)&(DATES.year<year)&(DATES.month>=6)&(DATES.month<=9)&states['keep']
                for j in range(len(px)):
                    ref = selected&np.isfinite(y[:,j])
                    if ref.sum()<60:
                        e[:,j] = np.nan
                    elif metric=='earlier':
                        e[:,j] -= error[ref,j].mean(0)
                    else:
                        common = states['target'][selected]
                        avg = [0.]+[(states[k][selected,px[j]]-common).mean() for k in MODELS[1:]]
                        e[:,j] -= np.array(avg)+error[ref,j,0].mean()
            for scale in ['local3','local2','parent']:
                obs = units[(units.year==year)&(units.metric==metric)&(units.scale==scale)]
                sets = [np.ones(len(tile),bool)] if scale=='parent' else [tile==v for v in np.unique(tile)]
                size = 2 if scale=='local2' else 3
                count = 0
                for mask in sets:
                    if len(set(px[mask]))<size:
                        continue
                    records = {}
                    for t,a in enumerate(e):
                        use = mask&np.isfinite(a[:,0])
                        ids = np.unique(px[use])
                        if len(ids)<size:
                            continue
                        data = [a[use&(px==i)].mean(0) for i in ids]
                        records[t] = np.var(data,axis=0)
                    if len(records)<60:
                        continue
                    uid = obs.index[count]
                    d = daily[uid]
                    np.testing.assert_array_equal(d.day,list(records))
                    worst = max(worst,np.max(abs(d[MODELS].to_numpy()-np.stack(list(records.values())))))
                    count += 1
                    rows += len(d)
                assert count==len(obs)
    assert worst<1.e-12
    return worst,rows


def one(args):
    b,c,units,daily = args
    with np.load(b/f'states_{c}_private.npz') as f:
        states = dict(f)
    balance = equations(b,c,states)
    spatial_err,n = spatial(b,c,states,units,daily)
    return dict(cell=c,updates=4*(len(DATES)-1)*1296,checked_unit_days=n,
                max_balance_error=balance,max_spatial_mse_error=spatial_err)


def main(b):
    u = pd.read_csv(b/'units_private.csv')
    d = dict(tuple(pd.read_csv(b/'daily_private.csv.gz').groupby('id')))
    cells = pd.read_csv(OUT/'conservation.csv').cell.unique()
    jobs = [(b,c,u[u.cell==c],{i:d[i] for i in u.index[u.cell==c]}) for c in cells]
    with ProcessPoolExecutor(5) as pool:
        rows = list(pool.map(one,jobs))
    save('audit',rows)
    print('Checked',len(rows),'parents and',sum(r['checked_unit_days'] for r in rows),'unit-days')


if __name__=='__main__':
    main(Path(sys.argv[1]))
