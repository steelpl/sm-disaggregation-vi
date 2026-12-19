"""Audit the held-out dates and both summer means from original station text."""
from census import Path, sys, os, np, pd, OUT, INVERSE, DX, ThreadPoolExecutor
from itertools import combinations
from functools import lru_cache


@lru_cache(None)
def stamps(hour):
    keys = {}
    for i,y in enumerate(range(2015,2026)):
        t = pd.date_range(f'{y}-06-01',periods=122,freq='D')+pd.Timedelta(hours=hour)
        for j,ts in enumerate(t):
            keys[ts.strftime('%Y/%m/%d %H:%M').encode()] = (i,j)
    return keys


def read(v):
    lon = INVERSE.transform((v.cell%1000-482.5)*DX,(203.5-v.cell//1000)*DX)[0]
    hour = round(6-lon/15)
    target = stamps(hour)
    hh = f'{hour%24:02d}:00'.encode()
    mat = np.full((11,122),np.nan)
    with (Path(os.environ['ISMN_ROOT'])/v.path).open('rb') as f:
        for line in f:
            if line[11:16]!=hh:
                continue
            date = target.get(line[:16])
            if date is None:
                continue
            z = line.split()
            if z[13]==b'G' and 0<=float(z[12])<=1:
                assert np.isnan(mat[date])
                mat[date] = float(z[12])
    return v.Index,mat


def main(b):
    x = pd.read_csv(b/'candidates_private.csv',dtype={'station':str})
    x = x[x.bottom.between(.049,.051)&(x.lat>=0)]
    x = x[x.groupby(['cell','network']).pixel.transform('nunique')>=2]
    old = set()
    for f in ['simple_offsets/panel_private.csv','s1_holdout/sites_private.csv']:
        old.update(pd.read_csv(b.parent/f).cell)
    cat = pd.read_csv(b/'catalog_private.csv',dtype={'station':str})
    prev = cat[cat.cell.isin(old)]
    assert len(old)==116 and not set(x.cell).intersection(old)
    assert not set(zip(x.network,x.station)).intersection(zip(prev.network,prev.station))
    assert not set(zip(x.lat,x.lon)).intersection(zip(prev.lat,prev.lon))
    blocked = set()
    for name in ['brf36','independent_recovery/subset','s1_holdout']:
        h = pd.read_csv(b.parent/name/'inventory_private.csv',dtype={'station':str})
        blocked.update(zip(h.network,h.station))
    print('Raw files',len(x),flush=True)
    data = {}
    with ThreadPoolExecutor(6) as pool:
        for k,(ix,values) in enumerate(pool.map(read,x.itertuples()),1):
            data[ix] = values
            if k%100==0:
                print(k,flush=True)
    a = pd.DataFrame({k:v.ravel() for k,v in data.items()}).T
    a.index = pd.MultiIndex.from_frame(x[['network','cell','pixel','station']])
    p = a.groupby(level=[0,1,2,3]).mean().groupby(level=[0,1,2]).mean()
    allrows = []
    for (net,c),g in p.groupby(level=[0,1]):
        q = g.droplevel([0,1])
        for i,j in combinations(sorted(q.index),2):
            u,v = q.loc[i].to_numpy().reshape(11,122),q.loc[j].to_numpy().reshape(11,122)
            dates = np.isfinite(u)&np.isfinite(v)
            for yr in range(10,0,-1):
                days = dates[yr]&dates[yr-1]
                if min(dates[yr].sum(),dates[yr-1].sum())<60 or days.sum()<30:
                    continue
                def tile(pixel):
                    row,col = divmod(pixel,36)
                    return row//9,col//9
                stations = x[(x.network==net)&(x.cell==c)&x.pixel.isin([i,j])].station
                clean = all((net,t) not in blocked for t in stations)
                before,now = u[yr-1:yr+1,days].mean(1)-v[yr-1:yr+1,days].mean(1)
                allrows.append(dict(network=net,cell=c,i=i,j=j,year=2015+yr,overlap=days.sum(),
                                    n0=dates[yr-1].sum(),n1=dates[yr].sum(),local=tile(i)==tile(j),
                                    fresh=clean,first=before,last=now))
                break
    audit = pd.DataFrame(allrows)
    z = pd.read_csv(b/'test_private.csv')
    keys = ['network','cell','i','j','year','overlap','n0','n1','local','fresh']
    joined = audit.merge(z,on=keys,validate='one_to_one')
    assert len(audit)==len(z)==len(joined)
    error = np.max(np.abs(joined[['first','last']].to_numpy()-joined[['prior','obs']].to_numpy()))
    assert error<1.e-12
    out = dict(blocked_parents=len(old),shared_parents=0,shared_station_ids=0,shared_coordinates=0,
               raw_files=len(x),verified_pairs=len(z),verified_summer_means=len(z)*2,
               max_absolute_error=error)
    pd.DataFrame([out]).to_csv(OUT/'reference_checks.csv',index=False,float_format='%.6g')
    print(out,flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
