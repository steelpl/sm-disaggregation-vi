"""Common-sample order accuracy and diagnostics for persistence. No fitting."""
from census import Path, sys, np, pd, OUT
from match import STATIC, RADAR

EPS = 1.e-12
SEED = 191226


def weights(g):
    n = g.site.nunique()
    if n<2:
        return None
    return np.random.default_rng(SEED).multinomial(n,np.full(n,1./n),size=20000)


def interval(v):
    if v is None or np.max(v)==np.min(v):
        return np.nan,np.nan
    return np.quantile(v,[.025,.975])


def hits(g,cols,ref):
    z = g[cols].mask(g[cols].abs()<=EPS,0)
    return (1+np.sign(z.mul(g[ref],axis=0)))/2


def check(z,panel,scope,test,cols,results,reference='obs',details=False):
    a = z[z[reference].abs()>EPS]
    g = a.dropna(subset=cols)
    info = dict(panel=panel,scope=scope,test=test,eligible=len(a),pairs=len(g),
                parents=g.site.nunique(),networks=g.network.nunique())
    if g.empty:
        return
    h = hits(g,cols,reference)
    count = g.groupby('site').size()
    total = h.groupby(g.site).sum()
    avg = h.groupby(g.site).mean()
    bynet = h.groupby(g.network).mean()
    draws = weights(g)
    if draws is not None:
        sample = (draws@total.to_numpy())/(draws@count.to_numpy()[:,None])
    for j,key in enumerate(cols):
        rep = None if draws is None else sample[:,j]
        low,high = interval(rep)
        results['scores'].append(dict(**info,method=key,correct=h[key].sum(),tied=(h[key]==.5).sum(),
                                      accuracy=h[key].mean(),lo=low,hi=high,parent_mean=avg[key].mean(),
                                      network_mean=bynet[key].mean()))
        if key not in ['hand','joint']:
            continue
        for comp in cols:
            if comp==key or comp=='prior':
                continue
            d = h[key]-h[comp]
            low,high = interval(None if draws is None else rep-sample[:,cols.index(comp)])
            results['gains'].append(dict(**info,method=key,against=comp,delta=d.mean(),lo=low,hi=high,
                                         wins=(d>0).sum(),losses=(d<0).sum()))
    if details:
        for label,x in g.groupby('network'):
            take = h.loc[x.index]
            left = h.drop(x.index)
            results['networks'].append(dict(panel=panel,scope=scope,network=label,parents=x.site.nunique(),
                                      pairs=len(x),stable=(x.obs*x.prior>0).sum(),remaining=len(left),
                                      **take.sum().to_dict(),
                                      **{'without_'+k:v for k,v in left.mean().items()}))
        for site,x in g.groupby('site'):
            results['parents'].append(dict(panel=panel,scope=scope,site=site,pairs=len(x),
                                           stable=(x.obs*x.prior>0).sum(),**h.loc[x.index].sum().to_dict()))


def persistence(g,panel,scope,results):
    # For pairs in the same parent and network, how often is the absolute
    # predictor gap larger for a persistent pair than for a changing pair?
    t = g[(g.obs.abs()>EPS)&(g.prior.abs()>EPS)].dropna(subset=STATIC).copy()
    t['stable'] = t.obs*t.prior>0
    h = hits(t,STATIC,'obs')
    for col in STATIC:
        contrast = []
        for (site,net),a in t.groupby(['site','network']):
            yes = a.loc[a.stable,col].abs().to_numpy()
            no = a.loc[~a.stable,col].abs().to_numpy()
            if len(yes) and len(no):
                diff = yes[:,None]-no[None,:]
                contrast.append((site,np.mean((diff>EPS)+.5*(abs(diff)<=EPS))))
        bysite = pd.DataFrame(contrast,columns=['site','auc']).groupby('site').auc.mean()
        if len(bysite)>1:
            n = len(bysite)
            w = np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),size=20000)
            lo,hi = interval(w@bysite.to_numpy()/n)
        else:
            lo,hi = np.nan,np.nan
        results['persistence'].append(dict(panel=panel,scope=scope,method=col,pairs=len(t),
              stable=t.stable.sum(),changed=(~t.stable).sum(),persistence=t.stable.mean(),
              correct_both=h.loc[t.stable,col].sum(),accuracy_stable=h.loc[t.stable,col].mean(),
              mixed_parents=len(bysite),gap_auc=bysite.mean(),lo=lo,hi=hi))


def main(b):
    new = pd.read_csv(b/'test_private.csv')
    prev = pd.read_csv(b/'old_private.csv')
    results = {k:[] for k in ['scores','gains','networks','parents','persistence','support']}
    for panel,d in [('strict',new[new.fresh]),('geographic',new),('prior_US',prev)]:
        for scope in ['tile9','parent36']:
            z = d[d.local] if scope=='tile9' else d
            if panel=='prior_US':
                check(z,panel,scope,'aorc',STATIC+RADAR,results)
                continue
            both = z.dropna(subset=STATIC)
            usable = both[both.obs.abs()>EPS]
            results['support'].append(dict(panel=panel,scope=scope,screened=len(z),
                no_hand=z.hand.isna().sum(),no_soil=z.soil.isna().sum(),obs_ties=(both.obs.abs()<=EPS).sum(),
                scored=len(usable),parents=usable.site.nunique(),networks=usable.network.nunique(),
                pixels=len(set((v.cell,p) for v in usable.itertuples() for p in [v.i,v.j])),
                reference_days=usable.overlap.sum(),min_days=usable.overlap.min(),max_days=usable.overlap.max(),
                first=usable.year.min(),last=usable.year.max(),post2017=(usable.year>=2018).sum()))
            check(z,panel,scope,'primary',STATIC,results,details=True)
            check(z,panel,scope,'hand_available',['hand'],results)
            check(z[z.year<2018],panel,scope,'early',STATIC,results)
            check(z,panel,scope,'all_dates',STATIC,results,reference='season')
            check(z,panel,scope,'first_summer',STATIC,results,reference='prior')
            check(z[z.prior.abs()>EPS],panel,scope,'observed_repeat',STATIC+['prior'],results)
            check(z[(z.obs*z.prior>0)&(z.prior.abs()>EPS)],panel,scope,'persistent',STATIC,results)
            persistence(z,panel,scope,results)
            if 'vv' in z:
                check(z[z.year>=2018],panel,scope,'vv',STATIC+['vv'],results)
                check(z[z.year>=2018],panel,scope,'md',STATIC+['vv','retained'],results)
                check(z[z.year>=2018],panel,scope,'all_radar',STATIC+RADAR,results)
    for k,rows in results.items():
        pd.DataFrame(rows).to_csv(OUT/f'{k}.csv',index=False,float_format='%.9g')
    out = pd.DataFrame(results['scores'])
    print(out[(out.scope=='tile9')&out.test.isin(['primary','all_radar','aorc'])].round(3).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
