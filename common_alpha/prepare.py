"""Apply the frozen scalar to full maps and prepare common evaluation units."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from amplitude import DATES, MOM, summer, spatial, profile, save, depth_table, parent_moments, slopes
from matches import reference


def make_maps(old,b,c,a):
    phi = float(loadmat(old/f'loss_{c}_private.mat',simplify_cells=True)['phi'])
    with np.load(old/f'states_{c}_private.npz') as f:
        x,y,keep,target = f['m1'],f['z1'],f['keep'],f['target']
    with np.load(old/f'obs_{c}_private.npz') as f:
        obs,px,parent,date = f['y'],f['pixel'],f['parent'],f['date']
    np.testing.assert_array_equal(date,DATES.strftime('%Y%m%d').astype(int))
    np.testing.assert_allclose(target[keep],parent[keep],atol=1.e-13,rtol=0)
    assert x.shape==(len(DATES),1296)
    mu = x.mean(1)
    np.testing.assert_allclose(mu,target,atol=1.e-12,rtol=0)
    scaled = target[:,None]+a*(x-mu[:,None])
    err = abs(scaled.mean(1)[keep]-parent[keep]).max()
    assert err<1.e-12 and scaled.min()>=.02-1.e-12 and scaled.max()<=phi+1.e-12
    assert np.max(abs(scaled.std(1)-a*x.std(1)))<1.e-12
    # Store only the post-fit test summers. Keep the original feasibility rule.
    use = (DATES.year>=2023)&(DATES.month>=6)&(DATES.month<=9)
    valid = keep&use
    out = scaled[use]
    out[~keep[use]] = np.nan
    np.savez_compressed(b/f'scaled_{c}_private.npz',date=date[use],keep=keep[use],
                        alpha=a,water=out,target=parent[use],phi=phi)
    log = dict(cell=c,days=use.sum(),kept=valid.sum(),pixels=x.shape[1],alpha=a,
               phi=phi,lower=scaled[valid].min(),upper=scaled[valid].max(),
               max_mean_error=err,max_sd_error=abs(scaled.std(1)-a*x.std(1)).max())
    obs[~keep] = np.nan
    pred = np.stack([np.broadcast_to(target[:,None],obs.shape),x[:,px],y[:,px]],axis=2)
    return obs,pred,px,keep,log


def frames(obs,pred,px,keep):
    for year in (2021,2022,2023,2024):
        ix = DATES.get_indexer(summer(year))
        for kind in (['level'] if year<2023 else ['level','change','anomaly']):
            if kind=='level':
                v,w = obs[ix],pred[ix]
            elif kind=='change':
                v,w = obs[ix]-obs[ix-1],pred[ix]-pred[ix-1]
            else:
                past = DATES.get_indexer(summer(year-1))
                mu,ref = reference(obs,pred,keep,past,False)
                v,w = obs[ix]-mu,pred[ix]-ref
            d,s = np.where(np.isfinite(v))
            z = pd.DataFrame(dict(day=d,station=s,pixel=px[s],observed=v[d,s]))
            z[['base','m1','z1']] = w[d,s]
            yield year,kind,z


def run(args):
    b,c,network,status,a = args
    obs,pred,px,keep,log = make_maps(b.parent/'m2_transfer',b,c,a)
    data = []
    for year,kind,v in frames(obs,pred,px,keep):
        if v.empty:
            continue
        tag = dict(year=year,metric=kind,cell=c,network=network,status=status)
        for scale in (['local2'] if year<2023 else ['local2','local3','parent']):
            d = spatial(v,scale)
            if not d.empty:
                data.append(d.assign(**tag,scale=scale))
        if year>=2023:
            # One station per unit, equal days, then stations per parent-summer.
            h = v[v.groupby('station').day.transform('size')>=60]
            if not h.empty:
                g = profile(h.m1-h.base,h.observed-h.base,h.z1-h.base)
                data.append(g.assign(**tag,scale='point',tile=h.station,day=h.day,
                                     station_days=1,pixel_days=1))
    return pd.concat(data,ignore_index=True) if data else pd.DataFrame(),log


def storm_data(b,table):
    # Tile storms and pixel storms have different clocks. Only shared tile
    # windows can measure spatial contrasts. Use archived daily WBM endpoints.
    f = pd.read_csv(b.parent/'event_depth'/'events_private.csv.gz')
    t = f[(f['mode']=='tile')&f.core&(f.year>=2023)].dropna(subset=['native']).copy()
    assert not t.duplicated(['cell','station','first','last']).any()
    t = t.rename(columns={'native':'observed'})
    rows = []
    for (c,year),v in t.groupby(['cell','year']):
        v = v.copy()
        v['day'] = pd.factorize(pd.MultiIndex.from_frame(v[['first','last']]))[0]
        d = spatial(v,minimum=1)
        if not d.empty:
            rec = table[table.cell==c].iloc[0]
            rows.append(d.assign(year=year,cell=c,network=rec.network,status=rec.status,
                                 metric='storm',scale='local2'))
    return pd.concat(rows,ignore_index=True)


def main(b):
    with np.load(b/'texas_private.npz') as f:
        a = float(f['alpha'])
    info = depth_table()
    args = [(b,r.cell,r.network,r.status,a) for r in info.itertuples()]
    tabs,checks = [],[]
    with ThreadPoolExecutor(4) as pool:
        for tab,log in pool.map(run,args):
            tabs.append(tab)
            checks.append(log)
            print(log['cell'],len(tab),flush=True)
    save('maps',checks)
    all_days = pd.concat(tabs,ignore_index=True)
    train = all_days[all_days.year<2023].copy()
    assert set(train.metric)=={'level'} and set(train.scale)=={'local2'}
    results = []
    for net in sorted(info.network.unique()):
        donor = train[train.network!=net]
        assert not set(donor.cell)&set(info.loc[info.network==net,'cell'])
        m = parent_moments(donor)
        raw,coef = slopes(m.mean().to_numpy())
        results.append(dict(excluded_network=net,parents=len(m),networks=donor.network.nunique(),
                            tile_days=len(donor),unconstrained=raw,alpha=coef))
    save('network_fit',results)
    train.to_csv(b/'early_private.csv.gz',index=False)
    test = pd.concat([all_days[all_days.year>=2023],storm_data(b,info)],ignore_index=True)
    assert np.isfinite(test[MOM].to_numpy()).all()
    assert not test.duplicated(['metric','scale','year','cell','tile','day']).any()
    test.to_csv(b/'test_private.csv.gz',index=False)
    print('Map archive',len(checks),'cells and',len(test),'matched records',flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
