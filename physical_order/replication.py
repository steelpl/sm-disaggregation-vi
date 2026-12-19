"""Exploratory check for two monitoring locations in each pixel of a pair."""
from census import Path, sys, pd, np, OUT
from support import mean
from itertools import combinations


def main(b):
    d = pd.read_csv(b/'candidates_private.csv',dtype={'station':str})
    d = d[d.five&(d.lat>=0)]
    g = pd.read_csv(b/'test_private.csv')
    g = g[g.local].dropna(subset=['hand','soil','joint'])
    by = {(net,c,p):v for (net,c,p),v in d.groupby(['network','cell','pixel'])}
    points = {}
    def records(key):
        if key not in points:
            items = []
            for _,group in by[key].groupby(['lat','lon']):
                a = []
                for j in group.index:
                    with np.load(b/'hours'/f'{j}.npz') as v:
                        a.append(v['values'][:,:,6])
                items.append(mean(np.stack(a)))
            points[key] = np.stack(items)
        return points[key]
    rows = []
    for name,t in [('strict',g[g.fresh]),('geographic',g)]:
        keys = {(q.network,q.cell,p) for q in t.itertuples() for p in [q.i,q.j]}
        single = sum(len(records(k))==1 for k in keys)
        possible,adequate,consistent = 0,0,0
        for q in t.itertuples():
            def eligible(p):
                return records((q.network,q.cell,p))[:,q.year-2016:q.year-2014]
            a,z = eligible(q.i),eligible(q.j)
            if min(len(a),len(z))<2:
                continue
            possible += 1
            best = 0
            values = None
            for ii in combinations(range(len(a)),2):
                for jj in combinations(range(len(z)),2):
                    p = np.stack([a[ii[0]],a[ii[1]],z[jj[0]],z[jj[1]]])
                    ok = np.isfinite(p).all(axis=(0,1))
                    if ok.sum()>best:
                        best = int(ok.sum())
                        values = p[:,:,ok].mean(2)
            if best>=30:
                adequate += 1
                # Every cross-pixel choice of station gives the same sign within each year.
                signs = np.sign(values[:2,None,:]-values[None,2:,:]).reshape(4,2)
                consistent += int(np.all(signs==signs[:1]) and np.all(signs!=0))
        rows.append(dict(panel=name,pairs=len(t),pixels=len(keys),single_location=single,
                         two_per_pixel=possible,common_30_days=adequate,unanimous_in_each_summer=consistent))
    out = pd.DataFrame(rows)
    out.to_csv(OUT/'replication.csv',index=False)
    print(out.to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
