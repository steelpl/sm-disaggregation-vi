"""Post hoc spatial-support check. Reweight observed tiles and omit each occupied tile in turn."""
from score import read
from shared import np,pd,Path,sample,write
import sys

METHODS = ['uniform','common','original','past_only','multi_rain','multi_rate','no_history','transfer']


def losses(x,y,tile,omit=None):
    # First average per-tile mean and second moment of errors, then remove the weighted daily mean.
    # Preserve the same dates for the weighting comparison within each deletion.
    use = (tile!=omit) if omit is not None else np.ones(len(tile),bool)
    good = np.isfinite(y)&use
    e = np.where(good[:,:,None],x-y[:,:,None],0.)
    n = good.sum(1)
    t = np.zeros(len(n))
    first = np.zeros((len(n),x.shape[-1]))
    second = np.zeros_like(first)
    for h in np.unique(tile[use]):
        j = tile==h
        m = good[:,j].sum(1)
        first += e[:,j].sum(1)/np.maximum(1,m)[:,None]
        second += (e[:,j]**2).sum(1)/np.maximum(1,m)[:,None]
        t += m>0
    take = (n>=3)&(t>=2)
    if take.sum()<30:
        return {}
    size = t[take,None]
    denom = n[take,None]
    orig = (e[take]**2).sum(1)/denom-(e[take].sum(1)/denom)**2
    equal = second[take]/size-(first[take]/size)**2
    assert min(orig.min(),equal.min())>=-1e-12
    return {'pixel':orig.mean(0),'tile':equal.mean(0)}


def main(b):
    table = sample(b)
    pooled,site = [],[]
    for s in table.itertuples():
        keys,grids,y,tile,_ = read(b,s)
        x = grids[:,:,[keys.index(m) for m in METHODS]]
        whole = losses(x,y,tile)
        ids = np.unique(tile[np.isfinite(y).any(0)])
        dropped = [losses(x,y,tile,t) for t in ids]
        for unit,v in whole.items():
            for j,k in enumerate(METHODS):
                gains = [1-q[unit][j]/q[unit][0] for q in dropped if unit in q]
                site.append(dict(site=s.site,role=s.role,weight=unit,method=k,mse=v[j],
                    skill=1-v[j]/v[0],observed_tiles=len(ids),deletions=len(gains),
                    worst_after_deletion=min(gains) if gains else np.nan,
                    best_after_deletion=max(gains) if gains else np.nan,
                    wins_after_deletion=int(np.sum(np.asarray(gains)>1e-12))))
    d = pd.DataFrame(site)
    write(d,'tile_sensitivity')
    for (role,unit),rows in d.groupby(['role','weight']):
        avg = rows.groupby('method').mse.mean()
        for k,val in avg.items():
            pooled.append(dict(group=role,weight=unit,method=k,rmse=np.sqrt(val),
                               skill=1-val/avg['uniform'],parents=rows.site.nunique()))
    write(pooled,'weighting')
    print(pd.DataFrame(pooled).pivot(index='method',columns=['group','weight'],values='skill').round(5))
    print(d[(d.role=='texas')&(d.method=='multi_rate')].to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
