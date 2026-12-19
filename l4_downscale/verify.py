"""Reconstruct paired scores directly from private maps without calling the main scorer."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
OUT = Path(__file__).resolve().parent/'results'
KEYS = ['uniform','original','common','transfer','previous_year','past_only','one_rain','multi_rain',
        'multi_rate','one_rate','monthly','no_rain','no_memory','no_history','half_history',
        'joint_vi','quarter_rate']


def pair_moments(pred,y,ids,minimum):
    """Group-of-n spatial variance equals the sum of all squared pair differences over n²."""
    rows = []
    for j,g in enumerate(ids):
        if len(g)<minimum:
            continue
        ii,jj = np.triu_indices(len(g),1)
        a,b = g[ii],g[jj]
        z = y[a]-y[b]
        x = pred[a]-pred[b]
        rows.append(np.stack([((x-z[:,None])**2).sum(0),(x**2).sum(0),(x*z[:,None]).sum(0)])/len(g)**2)
    if rows:
        return np.mean(rows,axis=0)


def check(b):
    tab = pd.read_csv(b.parent/'independent_recovery'/'support_private.csv')
    tab = tab[tab.role!='excluded'].sort_values(['network','cell'])
    tab.loc[tab.role=='donor','role'] = 'texas'
    tab['site'] = tab.network+' '+(tab.groupby('network').cumcount()+1).astype(str)
    scores = pd.read_csv(OUT/'scores.csv')
    registered = pd.read_csv(OUT/'support.csv').set_index('site')
    logs,results = [],[]
    for role,group in tab.groupby('role'):
        methods = KEYS+([] if role=='texas' else ['joint','separated','past_vi'])
        allparts = {'spatial':[],'within9':[]}
        for rec in group.itertuples():
            c = rec.cell
            past = np.load(b/f'past_{c}.npz')
            assert np.array_equal(past['years'],np.arange(rec.year-3,rec.year))
            z = np.load(b.parent/'independent_recovery'/f'obs_{c}_private.npz')
            pp = z['pix']
            row,col = np.unravel_index(pp,(36,36))
            tile = row//9*4+col//9
            dates = pd.date_range(f'{rec.year}-06-01',f'{rec.year}-09-30')
            ix = (dates-pd.Timestamp('2020-01-01')).days.to_numpy()
            m = z['parent'][ix]
            ok = np.isfinite(m)&(m>=0)&(m<=z['phi'])
            y = z['y'][ix].copy()
            y[~ok] = np.nan
            target = np.load(b/f'parents_{c}.npz')
            np.testing.assert_array_equal(ix,target['ix'])
            base = np.load(b/f'grids_{c}.npz')
            assert set(base.files)==set(methods)
            sampled = []
            err,err9 = 0.,0.
            for k in methods:
                x = base[k]
                sampled.append(x[:,pp])
                u = x[ok]
                assert np.isnan(x[~ok]).all() and u.min()>=0 and u.max()<=z['phi']
                err = max(err,np.max(abs(u.mean(1)-m[ok])))
                if k in target.files:
                    field = u.reshape(-1,36,36)
                    tiles = np.stack([field[:,9*i:9*i+9,9*j:9*j+9].mean((1,2))
                                      for i in range(4) for j in range(4)],axis=1)
                    err9 = max(err9,np.max(abs(tiles-target[k][ok])))
            assert max(err,err9)<1e-12
            stack = np.stack(sampled,axis=-1)
            parts = {'spatial':[],'within9':[]}
            n = 0
            for i in range(len(ix)):
                g = np.flatnonzero(np.isfinite(y[i]))
                if len(g)>=3:
                    parts['spatial'].append(pair_moments(stack[i],y[i],[g],3))
                    n += len(g)
                subset = [g[tile[g]==t] for t in np.unique(tile[g])]
                a = pair_moments(stack[i],y[i],subset,2)
                if a is not None:
                    parts['within9'].append(a)
            assert registered.loc[rec.site,'pixel_days']==n
            for scope in parts:
                if parts[scope]:
                    allparts[scope].append(np.mean(parts[scope],axis=0))
            logs.append(dict(site=rec.site,days=int(ok.sum()),methods=len(methods),closure36=err,
                closure9=err9,last_l4_year=past['years'].max(),test_year=rec.year,pixel_days=n))
        for scope in allparts:
            mse,px,xy = np.mean(allparts[scope],axis=0)
            ref = scores[(scores.group==role)&(scores.scope==scope)].set_index('method').loc[methods]
            np.testing.assert_allclose(np.sqrt(mse),ref.rmse.to_numpy(),rtol=0,atol=1e-11)
            np.testing.assert_allclose(mse,mse[0]+px-2*xy,rtol=0,atol=1e-14)
            for j,key in enumerate(methods):
                results.append(dict(group=role,scope=scope,method=key,parents=len(allparts[scope]),
                    contrast_rms_ratio=np.sqrt(px[j]/mse[0]),
                    alignment=xy[j]/np.sqrt(px[j]*mse[0]) if px[j]>1e-20 else np.nan,
                    covariance_gain=2*xy[j]/mse[0],variance_cost=px[j]/mse[0],
                    pairwise_rmse=np.sqrt(mse[j]),abs_difference=abs(np.sqrt(mse[j])-ref.rmse.iloc[j])))
    print('max pair discrepancy',max(x['abs_difference'] for x in results))
    print('max closure',max(x['closure36'] for x in logs),max(x['closure9'] for x in logs))
    for records,name in [(logs,'checks'),(results,'diagnostics')]:
        pd.DataFrame(records).to_csv(OUT/f'{name}.csv',index=False,float_format='%.11g')


if __name__=='__main__':
    check(Path(sys.argv[1]))
