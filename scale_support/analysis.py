"""Use a common two-summer calendar for every member of a comparison."""
from observations import Path, sys, np, pd, KEY, YEARS, SCALES, calendar, pixel, OUT
from partitions import evaluate, fixed


def enclose(p,k,larger):
    i,j = divmod(p,36//k)
    return (i*k//larger)*(36//larger)+(j*k//larger)


def cohort(px,v,y,k,i,j):
    common = np.isfinite(v[:,y-1:y+1]).all(1)
    active = ((np.isfinite(v[:,y-1:y+1]).sum(2)>=60).all(1)&(common.sum(1)>=30))
    x = pixel(px,k)
    left,right = [np.flatnonzero((x==p)&active) for p in (i,j)]
    if min(len(left),len(right))<2:
        return None
    days = np.flatnonzero(common[np.r_[left,right]].all(0))
    if len(days)<30:
        return None
    return left,right,days


def compare(b,t,y,points,v,co,k,i,j,mode,dates,days=None):
    a,z,available = co
    if days is None:
        days = available
    else:
        assert np.isin(days,available).all()
    arrays = [v[indices,y-1:y+1][:,:,days] for indices in [a,z]]
    assert all(np.isfinite(m).all() for m in arrays)
    config = dict(key=t.Index,network=t.network,cell=t.cell,site=t.site,km=k,i=i,j=j,
                  year=int(YEARS[y]),n1=len(a),n2=len(z),days=len(days),
                  local9=enclose(i,k,9)==enclose(j,k,9))
    left,right = [q.mean(axis=2) for q in arrays]
    result = evaluate(left,right)
    row = dict(**config,**result)
    if mode=='main':
        x1,x2,m = fixed(points[a],arrays[0],[5647,t.cell,k,i,int(YEARS[y])])
        z1,z2,n = fixed(points[z],arrays[1],[5647,t.cell,k,j,int(YEARS[y])])
        out = b/'means'/f'{t.Index}_{YEARS[y]}.npz'
        np.savez_compressed(out,left_a=x1,left_b=x2,right_a=z1,right_b=z2,
                            means=np.stack([m,n]),dates=dates[y-1:y+1,days],
                            days=days,points_i=points[a],points_j=points[z],
                            summer_i=left,summer_j=right)
        thin = result if len(a)==len(z)==2 else evaluate(left,right,thin=True)
        return row,dict(**config,**thin)
    return row


def main(b):
    (b/'means').mkdir(exist_ok=True)
    g = pd.read_csv(b/'geometry_private.csv')
    mainrows,thin,matched = [],[],[]
    for (net,c),group in g.groupby(KEY):
        with np.load(b/'parents'/f'{net}_{c}.npz') as f:
            points,px,v = f['points'],f['px'],f['v']
        dates = calendar(c)
        for t in group.itertuples():
            for y in range(1,len(YEARS)):
                co = cohort(px,v,y,t.km,t.i,t.j)
                if co is None:
                    continue
                row,sub = compare(b,t,y,points,v,co,t.km,t.i,t.j,'main',dates)
                mainrows.append(row)
                thin.append(sub)
                if t.km!=1 or row['local9']:
                    continue
                # Match the original 1 km endpoints to their enclosing cells.
                # Require distinct 9 km cells and common dates at every scale.
                nested = []
                for k in SCALES:
                    i,j = enclose(t.i,1,k),enclose(t.j,1,k)
                    assert i!=j
                    bundle = cohort(px,v,y,k,i,j)
                    if bundle is not None:
                        nested.append((k,i,j,bundle))
                if len(nested)==3:
                    days = nested[-1][-1][2]
                    for k,i,j,coords in nested:
                        assert set(co[0])<=set(coords[0]) and set(co[1])<=set(coords[1])
                        matched.append(compare(b,t,y,points,v,coords,k,i,j,'nested',dates,days))
        print(group.site.iloc[0],'pair windows',len(mainrows),'matched',len(matched)//3,flush=True)
    for name,rows in [('main',mainrows),('two',thin),('matched',matched)]:
        d = pd.DataFrame(rows).sort_values(['km','key','year'])
        d['latest'] = d.year==d.groupby(['key','km']).year.transform('max')
        assert not d.duplicated(['key','km','year']).any()
        d.to_csv(b/f'{name}_private.csv',index=False)
        print(name,d[d.latest].groupby('km')[['within_year','repeat','replace','pooled_repeat']].mean().round(4),flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
