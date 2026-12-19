"""Separate changes in station coverage, weather and the length of the radar history."""
import sys
from response import Path, np, pd, panel, history, forcing, phases, transitions, features, aggregate, TILE
from evaluate import hits, write


def fixed_panel(d):
    rows = []
    for scope,df in [('within9',d[d.local]),('all_pairs',d)]:
        complete = df.dropna(subset=['response','vv','soil'])
        sel = complete.groupby(['site','i','j']).year.transform('nunique')==3
        z = complete[sel]
        for yr,g in z.groupby('year'):
            rows.append(dict(scope=scope,year=yr,parents=g.site.nunique(),pairs=len(g),
                             **{k+'_hits':hits(g[k],g.observed).sum()
                                for k in ['soil','vv','lift','loss_signed','retained','response']}))
    write(rows,'fixed_pairs')
    print(pd.DataFrame(rows).to_string(index=False))


def long_history(b,d):
    rain = forcing(b,range(2019,2024))
    rows = []
    for s in panel(b).itertuples():
        g = d[(d.site==s.site)&(d.year==2024)].dropna(subset=['response','vv','soil'])
        if g.empty:
            continue
        with np.load(b.parent/'s1_order'/'maps'/f'{s.cell}_five.npz') as z:
            t = pd.DatetimeIndex(z['dates'])
            db = z['db']
        if set(t.year)!=set(rain):
            continue
        a,e,u = history(rain,s.cell,t)
        labels = phases(a,e,5)
        steps,days = transitions(t,labels,a,u)
        for r in g.itertuples():
            ids = np.array([r.i,r.j])
            common = np.isfinite(db[:,ids]).all(1)
            states = labels[:,:,TILE[ids]] & common[None,:,None]
            v,n = aggregate(db[:,ids],states)
            if n.min()<2:
                continue
            f = features(v)
            h = dict(site=s.site,local=r.local,observed=r.observed,
                     main=r.response,soil=r.soil,vv=r.vv,
                     response=f['response'][0]-f['response'][1],
                     retained=f['retained'][0]-f['retained'][1],
                     all_summers=all((common & (t.year==k)).sum()>=3 for k in rain))
            if r.local:
                for i,k in enumerate(['step','isolated','dry_rate']):
                    eligible = steps[i,:,TILE[r.i]] & common[1:] & common[:-1]
                    change = np.diff(db[:,ids],axis=0)
                    if k=='dry_rate':
                        change = change/days[:,None]
                    score = np.median(change[eligible],axis=0) if eligible.any() else [np.nan,np.nan]
                    h[k] = score[0]-score[1]
            if h['all_summers']:
                rows.append(h)
    ds = pd.DataFrame(rows)
    totals = []
    for scope,z in [('within9',ds[ds.local]),('all_pairs',ds)]:
        for key in ['response','retained']+(['step','isolated','dry_rate'] if scope=='within9' else []):
            g = z.dropna(subset=[key])
            totals.append(dict(scope=scope,method=key,pairs=len(g),parents=g.site.nunique(),
                               five_hits=hits(g[key],g.observed).sum(),three_response_hits=hits(g.main,g.observed).sum(),
                               three_vv_hits=hits(g.vv,g.observed).sum(),soil_hits=hits(g.soil,g.observed).sum()))
    write(totals,'five_summers')
    print(pd.DataFrame(totals).to_string(index=False))


if __name__=='__main__':
    b = Path(sys.argv[1])
    data = pd.read_csv(b/'pair_scores_private.csv')
    matched = data[(data.reference=='matched') & (data.group!='texas')]
    fixed_panel(matched)
    long_history(b,matched)
