"""Retrospective sensitivity. Keep the 2024 parents, vary the summer, refit nothing."""
import sys
from panel import Path, OUT, np, pd, panel, observations, summer, GROUP, daily, save, eligible
from predict import predict, METHODS


def summer_losses(b,s):
    _,p,obs,_,_,phi,_ = observations(b,s)
    with np.load(b/f'grids_{s.cell}.npz') as z:
        f = z['f']
    src = 'brf36' if s.role=='extension' else 'independent_recovery/subset'
    with np.load(b.parent/src/'sm_private.npz') as d:
        j, = np.flatnonzero(d['cells']==s.cell)
        m, flag = d['sm'][:,j], d['flag'][:,j]
    for year in range(2020,2025):
        ix = summer(year)
        ok = eligible(m[ix],phi,flag[ix])
        if ok.sum() < 60:
            continue
        y = obs[ix]
        x = np.full((len(ix),len(p),3),np.nan)
        x[ok,:,0] = m[ix][ok,None]
        for k,(z,_) in enumerate(predict(m[ix][ok],f,phi),1):
            x[ok,:,k] = z[:,p]
            np.testing.assert_allclose(z.mean(1),m[ix][ok],rtol=0,atol=1.e-12)
        a,_,units,raw = daily(x,y,GROUP[p],3)
        local,_,tiles,_ = daily(x,y,GROUP[p],2,True)
        for scope,values,u in [('spatial',a,units),('absolute',raw,units),('within9',local,tiles)]:
            if (u>0).sum() < 60:
                continue
            score = values[u>0].mean(axis=0)
            assert np.isfinite(score).all()
            yield dict(site=s.site,network=s.network,year=year,scope=scope,days=(u>0).sum(),
                       **dict(zip(['uniform']+METHODS,score)))


def main(b):
    rows = [r for s in panel(b) if s.role in ('external','extension') for r in summer_losses(b,s)]
    table = pd.DataFrame(rows)
    scores = pd.read_csv(OUT/'scores.csv')
    out = []
    for scope,g in table.groupby('scope'):
        test = g[g.year==2024]
        match = scores[(scores.group=='combined2024') & (scores.scope==scope)]
        for k in ['uniform']+METHODS:
            np.testing.assert_allclose(test[k].mean(),match[match.method==k].mse.item(),rtol=0,atol=1e-12)
        g = g[g.site.isin(test.site)]
        fixed = g[g.groupby('site').year.transform('nunique')==5]
        for layout,subset in [('available',g),('fixed_parents',fixed)]:
            for year,h in subset.groupby('year'):
                for k in METHODS:
                    a = h[k].sum()
                    z = h.uniform.sum()
                    leave = 1-(a-h[k])/(z-h.uniform)
                    out.append(dict(scope=scope,panel=layout,year=year,method=k,
                                    networks=h.network.nunique(),snotel=(h.network=='SNOTEL').sum(),
                                    parents=len(h),days=h.days.sum(),
                                    skill=1-a/z,low_omit=leave.min(),high_omit=leave.max(),
                                    better=int((h[k]<h.uniform-1.e-14).sum())))
    save(out,'summers')
    print(pd.DataFrame(out).query("panel=='fixed_parents' and scope=='within9'").to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
