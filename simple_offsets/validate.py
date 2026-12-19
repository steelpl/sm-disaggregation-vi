"""Matched daily spatial loss, with each 36 km parent receiving equal weight."""
import sys
from panel import HERE, OUT, Path, np, pd, panel, observations, daily, GROUP, save
from predict import METHODS

REF = ['original','common','previous_year','past_only','multi_rate']


def read(b,s):
    ix, p, v, m, flag, phi, keep = observations(b,s)
    with np.load(b/f'grids_{s.cell}.npz') as z:
        for key, expected in zip(['ix','m','flag','phi','keep'],[ix,m,flag,phi,keep]):
            np.testing.assert_array_equal(z[key], expected)
        f, mask = z['f'][p], z['mask'][p]
        values = {'uniform':np.broadcast_to(np.where(keep,m,np.nan)[:,None],(len(ix),len(p)))}
        values.update({k:z[k][:,p] for k in METHODS})
    if s.role != 'extension':
        old = b.parent/'l4_downscale'
        with np.load(old/f'parents_{s.cell}.npz') as z:
            np.testing.assert_array_equal(z['good'], keep)
            np.testing.assert_array_equal(z['ix'], ix)
        with np.load(old/f'grids_{s.cell}.npz') as z:
            np.testing.assert_allclose(values['uniform'],z['uniform'][:,p],atol=1e-12,rtol=0)
            values.update({k:z[k][:,p] for k in REF})
    x = np.stack(list(values.values()),axis=-1)
    np.testing.assert_array_equal(np.isfinite(x).all((1,2)),keep)
    return list(values), x, v[ix], GROUP[p], flag, f, mask


def scopes(x,y,tile,extra):
    a,n,h,raw = daily(x,y,tile,3)
    yield 'spatial', a,n,h
    yield 'absolute', raw,n,h
    yield 'within9', *daily(x,y,tile,2,True)[:3]
    dx = np.diff(x,axis=0,prepend=np.nan)
    dy = np.diff(y,axis=0,prepend=np.nan)
    yield 'change', *daily(dx,dy,tile,3)[:3]
    yield 'within9_change', *daily(dx,dy,tile,2,True)[:3]
    if extra:
        a,n,h,raw = daily(x,y,tile,2)
        yield 'spatial2', a,n,h
        yield 'absolute2', raw,n,h


def assess(b,s,rows,details):
    keys,x,y,tile,flag,f,mask = read(b,s)
    ok = np.isfinite(y)
    together = ok.astype(int).T @ ok.astype(int)
    same = np.triu((tile[:,None]==tile) & (together>0),1)
    site = dict(group=s.role,network=s.network,site=s.site,year=s.year)
    support = dict(**site,stations=s.stations,pixels=ok.any(0).sum(),missing_map=(~mask & ok.any(0)).sum(),
                   within9_pairs=same.sum(),pair_days=together[same].sum())
    ext = s.role=='extension'
    for scope, loss, n, h in scopes(x,y,tile,ext):
        valid = h>0
        if scope in ('spatial','within9','spatial2'):
            support[scope+'_days'] = valid.sum()
        need = 60 if ext else 1
        if scope.endswith('change') and ext:
            if support[scope.replace('_change','').replace('change','spatial')+'_days'] < 60:
                continue
            need = 1
        if valid.sum() < need:
            continue
        for subset, enabled in [('all',valid),('native',valid & (flag==1)),('filled',valid & (flag==2))]:
            if subset!='all' and scope not in ('spatial','within9','spatial2'):
                continue
            if not enabled.any():
                continue
            mse = loss[enabled].mean(axis=0)
            assert np.isfinite(mse).all()
            for k, value in zip(keys,mse):
                rows.append(dict(**site,scope=scope,subset=subset,method=k,days=enabled.sum(),
                                 units=h[enabled].sum(),pixel_days=n[enabled].sum(),mse=value))
    details.append(support)


def compare(d):
    rng = np.random.default_rng(7341)
    scores, networks = [], []
    for (role,scope,sub),g in d.groupby(['group','scope','subset'],sort=False):
        labels = dict(group=role,scope=scope,subset=sub)
        table = g.pivot(index=['network','site'],columns='method',values='mse')
        assert table.notna().all().all()
        base = table.uniform.to_numpy()
        meta = g[g.method=='uniform']
        by_net = table.groupby(level='network').mean()
        n = len(base)
        ids = rng.integers(0,n,(10000,n)) if n>=5 else None
        for k,v in table.items():
            m = v.to_numpy()
            limit = [np.nan,np.nan]
            if ids is not None:
                q = 1-m[ids].mean(1)/base[ids].mean(1)
                limit = np.quantile(q,[.025,.975])
            scores.append(dict(**labels,method=k,parents=n,days=meta.days.sum(),
                          units=meta.units.sum(),pixel_days=meta.pixel_days.sum(),mse=m.mean(),
                          rmse=np.sqrt(m.mean()),skill=1-m.mean()/base.mean(),
                          low=limit[0],high=limit[1],better=int((m<base-1.e-14).sum()),
                          networks=len(by_net),network_skill=1-by_net[k].mean()/by_net.uniform.mean()))
            if sub=='all' and k in METHODS:
                for net,row in by_net.iterrows():
                    others = by_net.index.difference([net])
                    rest = table[table.index.get_level_values('network').isin(others)]
                    networks.append(dict(**labels,method=k,network=net,parents=len(table.loc[net]),
                                    skill=1-row[k]/row.uniform,without=1-rest[k].mean()/rest.uniform.mean()))
    save(scores,'scores')
    save(networks,'networks')


def main(b):
    rows, support = [], []
    for s in panel(b):
        assess(b,s,rows,support)
    save(support,'support')
    d = pd.DataFrame(rows)
    d.to_csv(b/'losses_private.csv',index=False)
    # Post-comparison sensitivity on non-overlapping 2024 parents, same criteria.
    pooled = d[d.group.isin(['external','extension']) & d.scope.isin(['spatial','absolute','within9'])
               & d.method.isin(['uniform']+METHODS) & (d.subset=='all')].copy()
    pooled['group'] = 'combined2024'
    compare(pd.concat([d,pooled],ignore_index=True))
    spec = pd.read_csv(OUT/'scores.csv')
    main = spec[(spec.subset=='all') & spec.scope.isin(['spatial','within9','spatial2','absolute'])]
    print(main[main.method.isin(METHODS)][['group','scope','method','parents','rmse','skill','better']].to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
