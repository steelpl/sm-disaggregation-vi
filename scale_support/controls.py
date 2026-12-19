"""Post hoc checks on a common geography, with a fixed number of monitoring locations."""
from observations import Path, sys, np, pd, OUT, YEARS
from partitions import evaluate
from summarize import metrics


def main(b):
    tab = pd.read_csv(b/'matched_private.csv')
    geo = pd.read_csv(b/'geometry_private.csv')
    full = pd.read_csv(b/'main_private.csv')
    records = []
    for t in tab[tab.latest].itertuples():
        with np.load(b/'parents'/f'{t.network}_{t.cell}.npz') as z:
            p,x = z['px'],z['v']
        # Select the broadest two monitoring pools first. Nest the smaller cells.
        g = geo.iloc[t.key]
        loc = [np.unravel_index(i,(36,36)) for i in (g.i,g.j)]
        y = t.year-YEARS[0]
        v = x[:,y-1:y+1]
        available = np.isfinite(v)
        keep = (available.sum(2).min(1)>=60)&(available.all(1).sum(1)>=30)
        def pick(k,ij):
            return keep&(p//36//k==ij[0]//k)&(p%36//k==ij[1]//k)
        use = pick(9,loc[0])|pick(9,loc[1])
        ok = np.isfinite(v[use]).all(axis=(0,1))
        assert ok.sum()==t.days
        arrays = [v[pick(t.km,ij)][:,:,ok].mean(2) for ij in loc]
        assert [len(a) for a in arrays]==[t.n1,t.n2]
        result = evaluate(*arrays,thin=True)
        records.append(dict(km=t.km,cell=t.cell,key=t.key,network=t.network,**result))
    thin = pd.DataFrame(records)
    rows = []
    for k in (1,3,9):
        metrics(thin[thin.km==k],'matched_two',k,rows)
        m = full[full.latest&(full.km==k)&(full.network!='TxSON')]
        metrics(m,'omit_TxSON',k,rows)
    z = pd.DataFrame(rows)
    z.to_csv(OUT/'controls.csv',index=False,float_format='%.10g')
    print(z[z.metric.isin(['within_year','repeat','replace','loss'])].round(5).to_string(index=False))
    # Keep repeated 1 km endpoints when they share a coarser cell pair, then also
    # check one vote per distinct coarser pair and summer.
    u = tab[tab.latest].copy()
    u['lo'] = u[['i','j']].min(axis=1)
    u['hi'] = u[['i','j']].max(axis=1)
    z = u.groupby(['km','cell','year','lo','hi'])[['within_year','repeat','replace']].mean()
    v = z.groupby(level=0).mean()
    v['unique_comparisons'] = z.groupby(level=0).size()
    v.to_csv(OUT/'distinct.csv',float_format='%.10g')
    print(v.to_string())


if __name__=='__main__':
    main(Path(sys.argv[1]))
