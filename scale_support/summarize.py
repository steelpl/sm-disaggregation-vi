"""Pool split probabilities over pairs while keeping spatial clusters together."""
from observations import Path, sys, np, pd, OUT
from partitions import KEYS

REPS = 20000
SEED = 361309
REPORT = ['within_year','repeat','replace','loss','pooled_repeat','unanimous','abs_group_gap','abs_contrast']


def draws(g,columns):
    v = g.groupby('cell')[columns].sum()
    n = g.groupby('cell').size().to_numpy()
    if len(n)<2:
        return np.empty((0,len(columns)))
    w = np.random.default_rng(SEED).multinomial(len(n),np.full(len(n),1/len(n)),size=REPS)
    return (w@v.to_numpy())/(w@n[:,None])


def metrics(frame,design,k,rows):
    if not len(frame):
        return
    g = frame.groupby(['cell','network','key'],as_index=False)[KEYS].mean()
    unit = g.groupby('cell')[KEYS].mean()
    sim = draws(g,REPORT)
    for j,col in enumerate(REPORT):
        low,high = np.nan,np.nan
        if len(sim) and np.ptp(sim[:,j])>1.e-12:
            low,high = np.quantile(sim[:,j],[.025,.975])
        rows.append(dict(design=design,km=k,pairs=len(g),windows=len(frame),parents=len(unit),
                         networks=g.network.nunique(),metric=col,mean=g[col].mean(),
                         lo=low,hi=high,parent_mean=unit[col].mean()))


def main(b):
    geo = pd.read_csv(b/'geometry_private.csv')
    d,two,matched = [pd.read_csv(b/f'{f}_private.csv') for f in ['main','two','matched']]
    a = d[d.latest]
    mt = matched[matched.latest]
    rows,networks,parents,support,deltas,cases = [],[],[],[],[],[]
    for k,t in a.groupby('km'):
        candidates = geo[geo.km==k]
        full = d[d.km==k]
        m = mt[mt.km==k]
        for design,q in [('primary',t),('all_windows',full),('same_tile9',t[t.local9]),
                         ('four_or_more',t[t[['n1','n2']].min(axis=1)>=4]),
                         ('two_only',two[two.latest&(two.km==k)]),('matched',m),
                         ('matched_all_windows',matched[matched.km==k]),
                         ('fuller_calendar',t[t.days>=60])]:
            metrics(q,design,k,rows)
        locations = set()
        for rec in t.itertuples():
            with np.load(b/'means'/f'{rec.key}_{rec.year}.npz') as src:
                locations.update(src['points_i'])
                locations.update(src['points_j'])
        cases.append(dict(km=k,locations=len(locations),pairs=len(t),
                          only_two_in_both=((t.n1==2)&(t.n2==2)).sum(),
                          full_repeat_and_opposite=((t.repeat==1)&(t.within_year==0)).sum(),
                          unanimous_every_split=(t.unanimous==1).sum(),
                          tied_orders=int(np.rint(4*t.ties*t.partitions).sum())))
        support.append(dict(km=k,candidates=len(candidates),pairs=len(t),windows=len(full),
                            networks=t.network.nunique(),parents=t.cell.nunique(),
                            pixels=len(set((r.cell,p) for r in t.itertuples() for p in (r.i,r.j))),
                            min_locations=t[['n1','n2']].min().min(),max_locations=t[['n1','n2']].max().max(),
                            two_at_smaller=(t[['n1','n2']].min(axis=1)==2).sum(),
                            both_four=(t[['n1','n2']].min(axis=1)>=4).sum(),first_target=t.year.min(),
                            last_target=t.year.max(),joint_dates=t.days.sum(),min_dates=t.days.min(),
                            max_dates=t.days.max(),partitions=t.partitions.sum(),mean_tie_rate=t.ties.mean(),
                            same_early=t.same_early.mean(),same_late=t.same_late.mean()))
        for name,g in t.groupby('network'):
            without = t[t.network!=name]
            networks.append(dict(km=k,network=name,pairs=len(g),parents=g.cell.nunique(),remaining=len(without),
                            **g[REPORT].mean().to_dict(),**{'omit_'+m:without[m].mean() for m in REPORT[:4]}))
        for site,g in t.groupby('site'):
            parents.append(dict(km=k,site=site,pairs=len(g),**g[REPORT].mean().to_dict()))
    for low,high in [(1,3),(1,9),(3,9)]:
        z = mt[mt.km==high].merge(mt[mt.km==low],on=['key','year','days','network','cell'],suffixes=('_big','_small'),
                                    validate='one_to_one')
        assert len(z)*3==len(mt)
        for column in REPORT:
            z[column] = z[column+'_big']-z[column+'_small']
        sim = draws(z,REPORT)
        for j,col in enumerate(REPORT):
            q = np.quantile(sim[:,j],[.025,.975])
            deltas.append(dict(smaller_km=low,larger_km=high,metric=col,pairs=len(z),parents=z.cell.nunique(),
                               added_locations=((z.n1_big+z.n2_big)>(z.n1_small+z.n2_small)).sum(),
                               mean_difference=z[col].mean(),lo=q[0],hi=q[1],
                               parent_mean=z.groupby('cell')[col].mean().mean()))
    for f,v in [('scores',rows),('networks',networks),('parents',parents),('support',support),
                ('matched_changes',deltas),('cases',cases)]:
        pd.DataFrame(v).to_csv(OUT/f'{f}.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(rows).query("design=='primary'").round(5).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
