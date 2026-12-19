"""Independent enumeration, nested grid checks and an audit of the published summaries."""
from observations import Path, sys, np, pd, OUT, YEARS
from functools import lru_cache
import math, os, re
from itertools import combinations


@lru_cache(None)
def splits(n):
    # Every unordered half split, labeling the smaller group first for odd n.
    n0 = n//2
    members = [u for u in combinations(range(n),n0) if n%2 or n-1 in u]
    a = np.asarray(members)
    b = np.asarray([sorted(set(range(n))-set(u)) for u in members])
    return a,b


def check_prob(t,left,right):
    i0,i1 = splits(len(left))
    j0,j1 = splits(len(right))
    ia,ib = left[i0].mean(1),left[i1].mean(1)
    ja,jb = right[j0].mean(1),right[j1].mean(1)
    n = 2*len(ia)*len(ja)
    assert t.partitions==n
    size = max(1,350000//len(ja))
    same,within,change,uniform = 0,0,0,0
    def order(l,r):
        u = l[:,None]-r[None,:]
        return np.where(np.abs(u)<=1.e-12,0,np.sign(u)).astype('i1')
    def score(u,v):
        return 2*np.count_nonzero((u==v)&(u!=0))+np.count_nonzero((u==0)|(v==0))
    for z in range(0,len(ia),size):
        a,b = ia[z:z+size],ib[z:z+size]
        for c,d in [(ja,jb),(jb,ja)]:
            u0 = order(a[:,0],c[:,0])
            u1 = order(a[:,1],c[:,1])
            v0 = order(b[:,0],d[:,0])
            v1 = order(b[:,1],d[:,1])
            same += score(u0,v0)+score(u1,v1)
            within += score(u0,u1)+score(v0,v1)
            change += score(u0,v1)+score(v0,u1)
            uniform += np.count_nonzero((u0!=0)&(u0==u1)&(v0==v1)&(u1==v1))
    np.testing.assert_allclose([same/(4*n),within/(4*n),change/(4*n),uniform/n],
                               [t.within_year,t.repeat,t.replace,t.unanimous],atol=1.e-12,rtol=0)


def main(b):
    raw = Path(os.environ['ISMN_ROOT'])
    names = set()
    for folder in raw.iterdir():
        if folder.is_dir():
            for path in folder.glob('*/*_sm_*.stm'):
                match = re.search(r'_sm_([0-9.]+)_([0-9.]+)_',path.name)
                if match and 0<=float(match[1])<=.051 and .049<=float(match[2])<=.051:
                    names.add(str(path.relative_to(raw)))
    cat = pd.read_csv(b.parent/'physical_order'/'catalog_private.csv')
    assert set(cat[cat.bottom.between(.049,.051)].path)==names
    geo = pd.read_csv(b/'geometry_private.csv')
    d = pd.read_csv(b/'main_private.csv')
    m = pd.read_csv(b/'matched_private.csv')
    expected = set()
    for (net,c),g in geo.groupby(['network','cell']):
        with np.load(b/'parents'/f'{net}_{c}.npz') as f:
            p,v,points = f['px'],f['v'],f['points']
        for t in g.itertuples():
            loc = np.ravel_multi_index((p//36//t.km,p%36//t.km),(36//t.km,36//t.km))
            for y in range(1,len(YEARS)):
                both = np.isfinite(v[:,y-1])&np.isfinite(v[:,y])
                use = (both.sum(1)>=30)&(np.isfinite(v[:,y-1]).sum(1)>=60)&(np.isfinite(v[:,y]).sum(1)>=60)
                a,z = use&(loc==t.i),use&(loc==t.j)
                if min(a.sum(),z.sum())<2:
                    continue
                days = both[a|z].all(0)
                if days.sum()<30:
                    continue
                expected.add((t.Index,YEARS[y]))
                with np.load(b/'means'/f'{t.Index}_{YEARS[y]}.npz') as tmp:
                    assert set(points[a])==set(tmp['points_i']) and set(points[z])==set(tmp['points_j'])
                    assert np.array_equal(np.flatnonzero(days),tmp['days'])
                    for ix,field in [(a,'summer_i'),(z,'summer_j')]:
                        np.testing.assert_allclose(tmp[field],v[ix,y-1:y+1][:,:,days].mean(2),atol=1.e-12,rtol=0)
    assert expected==set(zip(d.key,d.year)) and len(expected)==len(d)
    for k,q in d.groupby('key'):
        assert len(q[q.latest])==1 and q[q.latest].year.item()==q.year.max()
    print('Eligible windows',len(expected),flush=True)
    for i,t in enumerate(d.itertuples(),1):
        with np.load(b/'means'/f'{t.key}_{t.year}.npz') as f:
            check_prob(t,f['summer_i'],f['summer_j'])
        if i%100==0:
            print(i,'checked',flush=True)
    for _,g in m.groupby(['year','key']):
        assert set(g.km)=={1,3,9} and g.days.nunique()==1 and g.latest.nunique()==1
        assert np.all((g.i!=g.j))
    scores = pd.read_csv(OUT/'scores.csv')
    for t in scores[scores.design=='primary'].itertuples():
        z = d[d.latest&(d.km==t.km)]
        assert len(z)==t.pairs and z.cell.nunique()==t.parents
        assert abs(math.fsum(z[t.metric])/len(z)-t.mean)<1.e-9
    primary = d[d.latest]
    check = dict(catalog_files=len(names),eligible_windows=len(expected),distinct_pairs=d.key.nunique(),
                 networks=d.network.nunique(),parents=d.cell.nunique(),
                 verified_partitions=d.partitions.sum(),primary_partitions=d[d.latest].partitions.sum(),
                 matched_windows=len(m)//3,matched_pairs=m.key.nunique(),primary_tied_orders=int(np.rint(4*primary.ties*primary.partitions).sum()))
    pd.DataFrame([check]).to_csv(OUT/'checks.csv',index=False)
    print(check)


if __name__=='__main__':
    main(Path(sys.argv[1]))
