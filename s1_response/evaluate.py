"""Lock pair identity and evaluation dates to the previous ISMN comparison."""
import sys
from response import Path, np, pd, OUT, panel, TILE, BANDS

EXTRA = ['light','heavy','short','pixel','three_passes']
DIRECT = ['step','isolated','dry_rate']


def hits(x,y):
    return .5*(1+np.sign(x*y))


def validation(b):
    p = pd.read_csv(b.parent/'s1_order'/'pairs_private.csv')
    sites = panel(b)
    p = p[p.site.isin(sites.site)].copy()
    lookup = sites.set_index('site').cell
    frames = []
    for (site,yr),g in p.groupby(['site','year']):
        c = lookup[site]
        a = g.copy()
        i,j = a.i.to_numpy(),a.j.to_numpy()
        with np.load(b/'maps'/f'{c}_{yr}.npz') as f:
            keys = BANDS+DIRECT+(EXTRA if yr==2024 else [])
            for k in keys:
                a[k] = f[k][i]-f[k][j]
            np.testing.assert_allclose(a.vv,f['vv'][i]-f['vv'][j],equal_nan=True,atol=1e-12,rtol=0)
            for k,row in zip(['wet','mid','dry'],f['counts']):
                a['n_'+k] = np.minimum(row[i],row[j])
            for k,row in zip(DIRECT,f['events']):
                a['n_'+k] = np.minimum(row[i],row[j])
            assert np.all(TILE[i[a.local]]==TILE[j[a.local]])
        frames.append(a)
    d = pd.concat(frames,ignore_index=True)
    d.to_csv(b/'pair_scores_private.csv',index=False)
    return d


def evaluate(d,key,boot=True):
    x = pd.DataFrame({'candidate':hits(d[key],d.observed),'vv':hits(d.vv,d.observed),
                      'soil':hits(d.soil,d.observed),'network':d.network,'site':d.site})
    stats = dict(pairs=len(d),parents=d.site.nunique(),networks=d.network.nunique(),
                 pair_days=d.days.sum(),wins=x.candidate.sum(),accuracy=x.candidate.mean(),
                 ties=(x.candidate==.5).sum(),vv_wins=x.vv.sum(),soil_wins=x.soil.sum())
    by = x.groupby(['network','site'])[['candidate','vv','soil']].mean()
    stats['parent_rate'] = by.candidate.mean()
    stats['network_rate'] = by.groupby(level=0).mean().candidate.mean()
    stats['weighted_rate'] = np.average(x.candidate,weights=d.observed.abs())
    for other in ['vv','soil']:
        stats['gain_'+other] = (x.candidate-x[other]).mean()
        stats['wins_only_'+other] = (x.candidate>x[other]).sum()
        stats['loss_only_'+other] = (x.candidate<x[other]).sum()
    if boot and len(by)>=5:
        groups = x.groupby('site')
        sums = groups[['candidate','vv','soil']].sum().to_numpy()
        sizes = groups.size().to_numpy()
        ids = np.random.default_rng(262603).integers(0,len(sizes),(20000,len(sizes)))
        v = sums[ids].sum(1)/sizes[ids].sum(1)[:,None]
        for name,val in [('rate',v[:,0]),('vv',v[:,0]-v[:,1]),('soil',v[:,0]-v[:,2])]:
            stats[name+'_low'],stats[name+'_high'] = np.quantile(val,[.025,.975])
        rate = (x.candidate.sum()-sums[:,0])/(len(d)-sizes)
        stats['omit_min'],stats['omit_max'] = rate.min(),rate.max()
    return stats


def write(rows,filename):
    pd.DataFrame(rows).to_csv(OUT/(filename+'.csv'),index=False,float_format='%.9g')


def main(b):
    d = validation(b)
    d['cohort'] = np.where(d.group=='texas','texas','combined')
    results,network,direct,sensitivity,support = [],[],[],[],[]
    for (cohort,year,ref),a in d.groupby(['cohort','year','reference']):
        for scope,g in [('within9',a[a.local]),('all_pairs',a)]:
            if not len(g):
                continue
            meta = dict(cohort=cohort,year=year,reference=ref,scope=scope,eligible=len(g))
            common = g.dropna(subset=['vv','soil'])
            z = common.dropna(subset=BANDS)
            if len(z):
                for k in BANDS:
                    results.append(dict(**meta,method=k,**evaluate(z,k)))
                for key in ['wet','mid','dry']+DIRECT:
                    n = common['n_'+key]
                    support.append(dict(**meta,stage=key,available_pairs=len(common),
                                        one_or_more=(n>=1).sum(),two_or_more=(n>=2).sum(),
                                        total_pair_passes=n.sum(),min_passes=n.min(),
                                        median_passes=n.median(),max_passes=n.max()))
            for key in DIRECT:
                m = common.dropna(subset=[key])
                if len(m):
                    direct.append(dict(**meta,method=key,**evaluate(m,key)))
            if year!=2024:
                continue
            for name,h in z.groupby('network'):
                q = z[z.network!=name]
                omit = hits(q.response,q.observed).mean() if len(q) else np.nan
                network.append(dict(**meta,network=name,omit_accuracy=omit,**evaluate(h,'response',False)))
            for key in EXTRA:
                m = z.dropna(subset=[key])
                if len(m):
                    sensitivity.append(dict(**meta,method=key,primary_hits=hits(m.response,m.observed).sum(),
                                            **evaluate(m,key,False)))
    write(results,'scores')
    write(direct,'transitions')
    write(support,'support')
    write(network,'networks')
    write(sensitivity,'sensitivity')
    tbl = pd.DataFrame(results)
    print(tbl.query("cohort=='combined' and reference=='matched' and (year==2024 or method=='response')")
          [['year','scope','method','eligible','pairs','parents','wins','vv_wins','soil_wins','accuracy',
            'vv_low','vv_high']].round(4).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
