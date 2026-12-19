"""Use the saved ISMN AM series and the same two-summer diagnostic as simple_offsets."""
from itertools import combinations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0,str(HERE.parent/'simple_offsets'))
from panel import np, pd, observations, panel, GROUP, summer


def observed(base,s,year,paired):
    _,p,y,_,_,_,_ = observations(base,s)
    ix = summer(year)
    prior = summer(year-1)
    with np.load(base/f'grids_{s.cell}.npz') as z:
        f,mask = z['f'][p],z['mask'][p]
    live = np.isfinite(y[ix])
    tiles = GROUP[p]
    any_pair = np.any([live[:,tiles==k].sum(1)>=2 for k in np.unique(tiles)],axis=0)
    local = s.role!='extension' or any_pair.sum()>=60
    if s.role=='extension' and ((live.sum(1)>=2).sum()<60):
        return
    for i,j in combinations(range(len(p)),2):
        if not mask[i] or not mask[j]:
            continue
        now = y[ix,i]-y[ix,j]
        past = y[prior,i]-y[prior,j]
        ok = np.isfinite(now)
        if paired:
            ok &= np.isfinite(past)
        if ok.sum()<30:
            continue
        ref = now[ok].mean()
        prev = past[ok].mean() if paired else np.nan
        soil = f[i]-f[j]
        if min(abs(ref),abs(soil))<1e-12 or (paired and abs(prev)<1e-12):
            continue
        yield dict(site=s.site,network=s.network,group=s.role,year=year,
                   reference='matched' if paired else 'target',i=p[i],j=p[j],
                   local=bool(local and tiles[i]==tiles[j]),days=int(ok.sum()),
                   observed=ref,prior=prev,soil=soil)


def score(b,s,year,paired):
    rows = list(observed(b.parent/'simple_offsets',s,year,paired))
    if not rows:
        return []
    with np.load(b/'maps'/f'{s.cell}_{year}.npz') as z:
        score,annual,db,dates,ys = [z[k] for k in ['score','annual','db','dates','years']]
    five = np.full(1296,np.nan)
    if year==2024:
        with np.load(b/'maps'/f'{s.cell}_five.npz') as z:
            five = z['score']
    yr = pd.DatetimeIndex(dates).year
    for r in rows:
        i,j = r['i'],r['j']
        same = np.isfinite(db[:,i]+db[:,j])
        # Robustness only. Recompute medians on identical passes for both pixels.
        both = [same & (yr==k) for k in ys]
        diff = np.nan
        if min(x.sum() for x in both)>=3:
            diff = np.mean([np.median(db[x,i])-np.median(db[x,j]) for x in both])
        gap = annual[:,i]-annual[:,j]
        r.update(vv=score[i]-score[j],single=gap[-1],five=five[i]-five[j],
                 simultaneous=diff,passes=sum(same),consistent=bool(np.all(gap>0) or np.all(gap<0)))
    return rows


def main(b):
    base = b.parent/'simple_offsets'
    rows = []
    for s in panel(base):
        for year in range(2022,s.year+1):
            for paired in [True,False]:
                rows.extend(score(b,s,year,paired))
    df = pd.DataFrame(rows)
    # Identical archive membership, orientation, support and observed differences.
    earlier = pd.read_csv(base/'ordering_private.csv')
    a = df[(df.reference=='matched') & ((df.year==2024)|(df.group=='texas'))].reset_index(drop=True)
    assert len(a)==len(earlier)
    for col in ['group','site','network','local','days']:
        np.testing.assert_array_equal(a[col],earlier[col])
    for k,t in [('observed','current'),('prior','previous'),('soil','static')]:
        np.testing.assert_allclose(a[k],earlier[t],atol=1e-13,rtol=0)
    df.to_csv(b/'pairs_private.csv',index=False)
    print('Archived pairs reproduced',len(a))
    print(a.groupby(['group','local'])[['observed','vv','five','simultaneous']].count().to_string())


if __name__=='__main__':
    main(Path(sys.argv[1]))
