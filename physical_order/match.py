"""Join precomputed maps to two-year ISMN means on identical dates."""
from census import Path, sys, np, pd
from support import YEARS

STATIC = ['hand','soil','joint']
RADAR = ['vv','retained','response','loss_signed']


def fields(path,names):
    with np.load(path) as f:
        return {k:f[k] for k in names}


def gather(b,static=False):
    a = pd.read_csv(b/'pairs_private.csv')
    out = []
    for (net,c,y),g in a.groupby(['network','cell','year']):
        k = int(y-YEARS[0])
        assert k>=1
        with np.load(b/'truth'/f'{net}_{c}.npz') as f:
            idx = {p:i for i,p in enumerate(f['pix'])}
            v = f['values'][k-1:k+1,:,:,6]
        scores = fields(b/'maps'/f'{c}.npz',STATIC)
        if y>=2018 and not static:
            scores.update(fields(b/'radar'/f'{c}_{y}.npz',RADAR))
        for t in g.itertuples(index=False):
            delta = v[:,:,idx[t.i]]-v[:,:,idx[t.j]]
            both = np.isfinite(delta).all(0)
            assert both.sum()==t.overlap
            assert np.array_equal(np.isfinite(delta).sum(1),[t.n0,t.n1])
            before,now = delta[:,both].mean(1)
            out.append(dict(**t._asdict(),prior=before,obs=now,season=np.nanmean(delta[1]),
                            **{name:val[t.i]-val[t.j] for name,val in scores.items()}))
    return pd.DataFrame(out)


def previous(b):
    prior = b.parent/'s1_holdout'
    tab = pd.read_csv(prior/'comparisons_private.csv')
    old = tab[tab.common&(tab.year==2025)].copy()
    rows = []
    for c,g in old.groupby('cell'):
        fields0 = fields(b/'maps'/f'{c}.npz',STATIC)
        for t in g.itertuples():
            diffs = {key:arr[t.i]-arr[t.j] for key,arr in fields0.items()}
            assert abs(diffs['soil']-t.soil)<1.e-10
            rows.append(dict(site=t.site,network=t.network,cell=c,i=t.i,j=t.j,local=t.local,
                             year=t.year,obs=t.obs,prior=t.prior,**diffs,
                             **{k:getattr(t,k) for k in RADAR}))
    return pd.DataFrame(rows)


if __name__=='__main__':
    b = Path(sys.argv[1])
    g = gather(b,'--static' in sys.argv)
    print(len(g),'new',len(g[g.local&g.fresh]),'strict local',flush=True)
    g.to_csv(b/'test_private.csv',index=False)
    u = previous(b)
    print(len(u),'previous AORC pairs',flush=True)
    u.to_csv(b/'old_private.csv',index=False)
