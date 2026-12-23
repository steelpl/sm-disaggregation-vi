"""Recompute the main spatial contrasts and probability tests from source arrays."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from maps import HERE,OUT,TEXAS,STEPS,save


def ids(j,k):
    return np.ravel_multi_index((j//36//k,j%36//k),(36//k,36//k))


def check(args):
    b,cell = args
    old = b.parent/'m2_transfer'
    with np.load(b/f'maps_{cell}_private.npz') as f:
        good = f['valid']
        dates = f['date'][good]
        maps = {k:f[f'km{k}'][good] for k in (1,3,9,36)}
        assert all(np.isnan(f[f'km{k}'][~good]).all() for k in maps)
    if cell==TEXAS:
        with np.load(b.parent/'texas_m1'/'fields11_private.npz') as f:
            calendar = pd.to_datetime(f['date']).strftime('%Y%m%d').to_numpy(int)
            source = f['m1'][np.searchsorted(calendar,dates)]
    else:
        with np.load(old/f'obs_{cell}_private.npz') as f:
            ix = np.searchsorted(f['date'],dates)
            assert (dates==f['date'][ix]).all()
            px,y = f['pixel'],f['y'][ix]
        with np.load(old/f'states_{cell}_private.npz') as f:
            source = f['m1'][ix]
            assert f['keep'][ix].all()
    assert np.array_equal(source,maps[1])
    worst = 0.
    for k in (3,9,36):
        code = ids(np.arange(1296),k)
        assert np.all(np.bincount(code)==k*k)
        agg = np.vstack([np.bincount(code,weights=row) for row in source])/(k*k)
        worst = max(worst,abs(agg-maps[k]).max())
    assert worst<4.e-14
    audit = dict(cell=cell,days=len(source),max_difference=worst)
    if cell==TEXAS:
        return audit,[]
    result = []
    # First average the readings of separate stations in each pixel.
    own = np.unique(px)
    mat = (px[:,None]==own[None,:]).astype(float)
    denom = np.isfinite(y).astype(float)@mat
    obs = (np.nan_to_num(y)@mat)/np.where(denom>0,denom,np.nan)
    for parent,k in STEPS:
        children = np.unique(ids(own,k))
        m = (ids(own,k)[:,None]==children[None,:]).astype(float)
        n = np.isfinite(obs).astype(float)@m
        yk = (np.nan_to_num(obs)@m)/np.where(n>0,n,np.nan)
        # Convert the row and column of a child directly to its block id.
        r,c = np.unravel_index(children,(36//k,36//k))
        loc = (r//(parent//k))*(36//parent)+c//(parent//k)
        for area in np.unique(loc):
            use = np.flatnonzero(loc==area)
            if len(use)<2:
                continue
            values = yk[:,use]
            pred = maps[k][:,children[use]]
            a,z = np.triu_indices(len(use),1)
            dy,dx = values[:,a]-values[:,z],pred[:,a]-pred[:,z]
            dx[~np.isfinite(dy)] = np.nan
            nn = np.isfinite(values).sum(1)
            for yr in [2023,2024]:
                cal = (dates//10000==yr)&(nn>=2)
                if cal.sum()<60:
                    continue
                def avg(v):
                    return (np.nansum(v[cal],axis=1)/nn[cal]**2).mean()
                result.append(dict(cell=cell,year=yr,fine=k,group=area,days=cal.sum(),
                                   yy=avg(dy*dy),xx=avg(dx*dx),xy=avg(dx*dy),mse=avg((dx-dy)**2)))
    return audit,result


def tail(x):
    # Enumerate the same null via all subsets whose signed contribution
    # is nonpositive, rather than forming flipped totals.
    nums = np.arange(2**len(x),dtype=np.uint32)
    sums = np.zeros(len(nums))
    for j,v in enumerate(x):
        sums += ((nums>>j)&1)*v
    return np.mean(sums<=abs(x).sum()*5.e-13)


def verify(b,units):
    meta = pd.read_csv(OUT/'coverage.csv')
    audits,stats = [],[]
    with ThreadPoolExecutor(4) as pool:
        for log,vals in pool.map(check,[(b,c) for c in meta.cell]):
            audits.append(log)
            stats.extend(vals)
    save('audit',audits)
    t = pd.DataFrame(stats)
    u = units.query("design=='nested' and sample=='external' and metric=='level'")
    key = ['cell','year','fine','group']
    old = u.set_index(key).sort_index()
    direct = t.set_index(key).sort_index()
    assert old.index.equals(direct.index)
    np.testing.assert_allclose(old[['day','yy','xx','xy','mse']],direct[['days','yy','xx','xy','mse']],
                               rtol=0,atol=1.e-13)
    test = pd.read_csv(OUT/'primary.csv')
    for row in test.itertuples():
        a = t[t.fine==row.fine].groupby(['cell','year'])[['xx','xy','yy','mse']].mean().groupby(level=0).mean()
        r = a.xy.mean()/np.sqrt(a.xx.mean()*a.yy.mean())
        np.testing.assert_allclose([r,1-a.mse.mean()/a.yy.mean(),tail(a.xy.to_numpy()),
                                tail((a.yy-a.mse).to_numpy())],[row.r,row.skill,row.p_info,row.p_mse],
                                atol=2.e-11,rtol=0)
    # Overlapping historical scores are based on the same M1 and calendar.
    prior = pd.read_csv(HERE.parent/'common_alpha'/'results'/'summary.csv')
    prior = prior.query("sample=='expanded' and metric!='storm' and method=='M1' and reference=='uniform'")
    local = pd.read_csv(OUT/'contrasts.csv').query("sample=='external' and design=='within9'")
    parent = pd.read_csv(OUT/'matched.csv').query("sample=='external' and design=='parent3' and fine==1 and coarse==36")
    for scope,z in [('local2',local),('parent',parent)]:
        old = prior[prior.scale==scope].set_index('metric').sort_index()
        new = z.set_index('metric').sort_index()
        np.testing.assert_allclose(new[['rmse','skill','pixel_days','station_days']],
                                   old[['rmse','skill','pixel_days','station_days']],rtol=0,atol=1.e-10)
    print(len(audits),'map archives,',len(t),'block-summers, six historical scores and all raw p-values verified')

def controls():
    """Known contrasts, with arbitrary block-wide shifts on each date."""
    from inference import statistics
    from scores import daily, keep, MOM
    t = pd.DataFrame(dict(observed=[.1,.3]*60,child=[1,2]*60,day=np.repeat(np.arange(60),2),
                          group=0,cell=1,network='test',year=2023,metric='level',station_days=1,pixel_days=1))
    assert len(keep(t,2))==120 and keep(t.iloc[:-1],2).empty
    for scale,r,skill in [(1,1,1),(0,np.nan,0),(-1,-1,-3),(2,1,0)]:
        t['x3'] = scale*t.observed+.005*t.day
        values = daily(t,'nested',9,3)[MOM].mean().to_numpy()
        np.testing.assert_allclose(statistics(values),[r,skill],rtol=0,atol=1e-13,equal_nan=True)
