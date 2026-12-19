"""Paired ISMN comparisons. The unit for the principal aggregate is the 36 km parent."""
import sys
from shared import Path,pd,np,sample,source,DAYS,calendar,GROUP,TX,write
from solve import CORE,PRIOR

ALL = CORE+PRIOR
SCOPES = ['spatial','within9','change','within9_change','absolute','between','within_weighted']
PAIRS = [(k,'uniform') for k in ALL[1:]] + [
    ('multi_rate',k) for k in ['original','common','transfer','joint','separated','multi_rain','one_rate',
                               'no_memory','no_rain','no_history','past_only']] + [
    ('multi_rain',k) for k in ['common','transfer','one_rain','past_only','separated']] + [
    ('past_only','previous_year'),('past_only','common'),('past_vi','multi_rain'),
    ('monthly','multi_rate'),('quarter_rate','multi_rain'),('joint_vi','multi_rate'),
    ('half_history','multi_rate'),('one_rate','common'),('one_rain','common')]


def read(b,s):
    c = s.cell
    with np.load(b/f'parents_{c}.npz') as f:
        meta = {k:f[k] for k in ['ix','flag','good','loss','w','m']}
    dates = calendar(s.year)[31:]
    assert DAYS[meta['ix']].equals(dates)
    with np.load(source(b)/f'obs_{c}_private.npz') as f:
        p = f['pix']
        y = f['y'][meta['ix']].copy()
        np.testing.assert_array_equal(meta['m'],f['parent'][meta['ix']])
    with np.load(b/f'grids_{c}.npz') as f:
        keys = CORE if c==TX else ALL
        assert keys==f.files
        values = np.stack([f[k][:,p] for k in keys],axis=-1)
    np.testing.assert_array_equal(np.isfinite(values).all((1,2)),meta['good'])
    y[~meta['good']] = np.nan
    meta['age'] = np.load(b/f'vegetation_{c}.npz')['age'][31:,p]
    return keys,values,y,GROUP[p],meta


def daily(x,y,tile,threshold,local=False):
    # Daily averages over qualifying tiles, then over days. Exclude invalid cells for every method.
    groups = [tile==k for k in np.unique(tile)] if local else [np.ones(len(tile),bool)]
    errors = x-y[:,:,None]
    result = np.zeros((len(x),x.shape[2]))
    total = np.zeros(len(x),int)
    pixels = np.zeros(len(x),int)
    raw = np.zeros_like(result)
    for mask in groups:
        ok = np.isfinite(y)&mask
        n = ok.sum(1)
        keep = n>=threshold
        e = np.where(ok[:,:,None],errors,0.)
        div = np.maximum(1,n)[:,None]
        mu = e.sum(1)/div
        d = np.where(ok[:,:,None],e-mu[:,None,:],0.)
        result[keep] += ((d*d).sum(1)/div)[keep]
        raw[keep] += ((e*e).sum(1)/div)[keep]
        total[keep] += 1
        pixels[keep] += n[keep]
    denom = np.where(total>0,total,np.nan)[:,None]
    return result/denom,pixels,total,raw/denom


def decompose(x,y,tile,spatial):
    # Separate variance on exactly the same support as the across-parent score.
    ok = np.isfinite(y)
    n = ok.sum(1)
    e = np.where(ok[:,:,None],x-y[:,:,None],0.)
    mu = e.sum(1)/np.maximum(n,1)[:,None]
    between = np.zeros_like(mu)
    within = np.zeros_like(mu)
    for k in np.unique(tile):
        mask = (tile==k)&ok
        u = mask.sum(1)
        g = np.where(mask[:,:,None],e,0.).sum(1)/np.maximum(1,u)[:,None]
        between += u[:,None]*(g-mu)**2
        within += (np.where(mask[:,:,None],e-g[:,None,:],0.)**2).sum(1)
    den = np.where(n>=3,n,np.nan)[:,None]
    a,b = between/den,within/den
    np.testing.assert_allclose(a+b,spatial,atol=1e-14,rtol=0,equal_nan=True)
    return a,b


def calculate(b,s):
    keys,x,y,tile,meta = read(b,s)
    observed = np.isfinite(y)
    pair = np.triu(((observed.T.astype(int)@observed)>0)&(tile[:,None]==tile),1)
    same = np.zeros(len(y),int)
    for k in np.unique(tile):
        same += (observed[:,tile==k].sum(1)>=2)
    losses = {}
    spatial,n,d,raw = daily(x,y,tile,3)
    losses['spatial'] = spatial,n,d
    losses['absolute'] = raw,n,d
    a,z = decompose(x,y,tile,spatial)
    losses['between'] = a,n,d
    losses['within_weighted'] = z,n,d
    losses['within9'] = daily(x,y,tile,2,True)[:3]
    dx = np.diff(x,axis=0,prepend=np.nan)
    dy = np.diff(y,axis=0,prepend=np.nan)
    losses['change'] = daily(dx,dy,tile,3)[:3]
    losses['within9_change'] = daily(dx,dy,tile,2,True)[:3]
    fresh = np.where(meta['age']<=15,y,np.nan)
    losses['fresh'] = daily(x,fresh,tile,3)[:3]
    losses['fresh9'] = daily(x,fresh,tile,2,True)[:3]
    np.testing.assert_array_equal(losses['within9'][2],same)
    info = dict(site=s.site,year=s.year,network=s.network,role=s.role,stations=s.stations,
                pixel_count=observed.any(0).sum(),tiles=np.unique(tile[observed.any(0)]).size,
                matched_days=d.sum(),pixel_days=n.sum(),same_tile_pairs=pair.sum(),
                within_days=(same>0).sum(),within_tile_days=same.sum(),
                within_pixel_days=losses['within9'][1].sum(),change_days=losses['change'][2].sum())
    temporal = []
    for j,key in enumerate(keys):
        vals = []
        for i in range(y.shape[1]):
            ok = observed[:,i]
            if ok.sum()<30:
                continue
            p,v = x[ok,i,j],y[ok,i]
            err = p-v
            corr = np.corrcoef(p,v)[0,1] if p.std()*v.std()>1e-15 else np.nan
            vals.append([np.sqrt((err**2).mean()),err.std(),corr,err.mean(),abs(err.mean())])
        temporal.append(np.nanmean(vals,axis=0))
    np.savez_compressed(b/f'loss_{s.cell}.npz',**{k:v[0] for k,v in losses.items()},keys=keys)
    return dict(keys=keys,metrics=losses,meta=meta,info=info,temporal=np.array(temporal))


def groups(table):
    main = table[table.role=='external']
    yield 'external',main
    yield 'texas',table[table.role=='texas']
    yield 'repeat',table[table.role=='repeat']
    yield 'networks_equal',main
    for net,h in main.groupby('network'):
        yield net,h
        yield 'omit_'+net,main[main.network!=net]
    for _,s in table.iterrows():
        yield s.site,table[table.cell==s.cell]


def weights(sites,key):
    u = np.ones(len(sites))
    if key=='networks_equal':
        u = 1/sites.groupby('network').network.transform('size').to_numpy()
    return u/u.sum()


def subset(a,name):
    f = a['meta']
    if name=='native':
        return f['flag']==1
    if name=='filled':
        return f['flag']==2
    if name=='drying':
        return f['loss']>0
    if name=='wetting':
        return f['loss']<=0
    return np.ones(122,bool)


def aggregate(table,records):
    rows,select,temporal = [],[],[]
    for key,sites in groups(table):
        keys = records[sites.cell.iloc[0]]['keys']
        w = weights(sites,key)
        values = np.stack([records[c]['temporal'] for c in sites.cell])
        result = np.average(values,axis=0,weights=w)
        for j,k in enumerate(keys):
            rmse,ub,corr,bias,ab = result[j]
            temporal.append(dict(group=key,method=k,rmse=rmse,ubrmse=ub,r=corr,
                                 bias=bias,absolute_bias=ab))
        detailed = key in ['external','texas','repeat','networks_equal']
        for scope in SCOPES+(['fresh','fresh9'] if detailed else []):
            variants = ['all']
            if detailed and scope in ['spatial','within9','change','within9_change']:
                variants += ['native','filled','drying','wetting']
            for tag in variants:
                cells,loss = [],[]
                days = pixels = groups_used = 0
                for c in sites.cell:
                    z,n,g = records[c]['metrics'][scope]
                    ok = (n>0)&subset(records[c],tag)
                    if ok.any():
                        cells.append(c)
                        loss.append(z[ok].mean(0))
                        days += ok.sum()
                        pixels += n[ok].sum()
                        groups_used += g[ok].sum()
                if not cells:
                    continue
                ww = weights(sites[sites.cell.isin(cells)],key)
                a = np.stack(loss)
                v = np.average(a,axis=0,weights=ww)
                for j,k in enumerate(keys):
                    record = dict(group=key,scope=scope,subset=tag,method=k,parents=len(a),
                        days=days,units=groups_used,pixel_days=pixels,mse=v[j],rmse=np.sqrt(v[j]),
                        skill=1-v[j]/v[0],better=np.sum(a[:,j]<a[:,0]-1e-15))
                    if tag=='all' and scope in SCOPES:
                        rows.append(record)
                    else:
                        select.append(record)
    sc = pd.DataFrame(rows)
    ix = sc.group.isin(['external','repeat','texas','networks_equal'])
    write(sc[ix],'scores')
    write(sc[~ix],'geography')
    write(select,'subsets')
    write(temporal,'temporal')
    return sc


def draw_matrix(length):
    rng = np.random.default_rng(20261219+length)
    start = rng.integers(0,122,(5000,(122+length-1)//length))
    take = ((start[:,:,None]+np.arange(length))%122).reshape(5000,-1)[:,:122]
    return np.stack([np.bincount(x,minlength=122) for x in take]).astype(float)


def paired(table,records):
    out = []
    draws = {length:draw_matrix(length) for length in [14,30,45]}
    for role in ['external','repeat','texas']:
        sites = table[table.role==role]
        keys = records[sites.cell.iloc[0]]['keys']
        for scope in ['spatial','within9','change','within9_change','absolute']:
            z = [records[c]['metrics'][scope][0] for c in sites.cell]
            z = np.stack([a for a in z if np.isfinite(a[:,0]).any()])
            mu = np.nanmean(z,axis=1)
            point = mu.mean(0)
            for length in ([30,0,14,45] if role=='external' else [30]):
                if length in [14,45] and scope not in ['spatial','within9']:
                    continue
                if length==0:
                    where = np.random.default_rng(20261219).integers(len(z),size=(5000,len(z)))
                    samples = mu[where].mean(1)
                else:
                    w = draws[length]
                    den = w@np.isfinite(z[:,:,0]).T.astype(float)
                    values = np.stack([(w@np.nan_to_num(v))/np.where(d>0,d,np.nan)[:,None]
                                       for v,d in zip(z,den.T)])
                    samples = np.nanmean(values,axis=0)
                for cand,ref in PAIRS:
                    if cand not in keys or ref not in keys:
                        continue
                    i,j = keys.index(cand),keys.index(ref)
                    gain = 1-samples[:,i]/samples[:,j]
                    lo,hi = np.nanpercentile(gain,[2.5,97.5])
                    out.append(dict(group=role,scope=scope,method=cand,reference=ref,
                        unit='dates' if length else 'parents',length=length,parents=len(mu),
                        better=np.sum(mu[:,i]<mu[:,j]-1e-15),skill=1-point[i]/point[j],lo=lo,hi=hi,
                        resamples=np.isfinite(gain).sum()))
    write(out,'comparisons')


def main(b):
    table = sample(b)
    records = {s.cell:calculate(b,s) for s in table.itertuples()}
    write([v['info'] for v in records.values()],'support')
    sc = aggregate(table,records)
    paired(table,records)
    print(sc[sc.group=='external'].pivot(index='method',columns='scope',values='skill').round(5).to_string())


if __name__=='__main__':
    main(Path(sys.argv[1]))
