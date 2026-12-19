"""Area-integrate the native precipitation directly on 1 km pixels for a sensitivity test."""
import sys
from concurrent.futures import ThreadPoolExecutor
from hourly import Path, np, pd, weights, panel, read


def local(b,grid,year,sites):
    path = b/f'fine_{year}.npz'
    if path.exists():
        return
    records = []
    for s in sites.itertuples():
        if s.year!=2024:
            records.append(np.array([],dtype='datetime64[ns]'))
            continue
        with np.load(b.parent/'s1_order'/'maps'/f'{s.cell}_2024.npz') as z:
            dt = pd.DatetimeIndex(z['dates'])
            records.append(dt[dt.year==year].floor('h').to_numpy())
    with np.load(b/f'hourly_{year}.npz') as d:
        hours = pd.DatetimeIndex(d['hours'])
        p = d['precip']
        assert np.min(d['area'])>.99999
    t = [hours.get_indexer(dt)+1 for dt in records]
    size = max(map(len,t))
    start = int((hours[0]-pd.Timestamp(year,1,1)).total_seconds()/3600)//144
    def process(key):
        ind,pixels,mat = grid[key]
        parents = np.unique(ind//1296)
        out = np.zeros((len(ind),size,2))
        for ix in range(len(hours)//144):
            active = [j for j in parents if ((t[j]>ix*144)&(t[j]-144<(ix+1)*144)).any()]
            if not active:
                continue
            q = read(b,year,'APCP_surface/'+f'{start+ix}.{key[0]}.{key[1]}','<i2').reshape(144,-1)
            raw = q[:,pixels]
            assert np.all(raw>=0)
            h = np.zeros((145,len(pixels)),dtype='i4')
            np.cumsum(raw,axis=0,dtype='i4',out=h[1:])
            for j in active:
                use = ind//1296==j
                a = np.clip(t[j]-144*ix,0,144)
                m = np.clip(t[j]-144*ix-48,0,144)
                d = np.clip(t[j]-144*ix-144,0,144)
                sub = mat[use]
                out[use,:len(a),0] += sub@(h[a]-h[m]).T*.1
                out[use,:len(a),1] += sub@(h[m]-h[d]).T*.1
        return ind,out
    result = np.zeros((len(t)*1296,size,2))
    with ThreadPoolExecutor(5) as pool:
        for i,(ind,data) in enumerate(pool.map(process,sorted(grid)),1):
            result[ind] += data
            if i%10==0:
                print(year,'blocks',i,flush=True)
    result = result.reshape(len(t),1296,size,2).transpose(0,2,1,3)
    errors = []
    for j,k in enumerate(t):
        if not len(k):
            continue
        a = result[j,:len(k)].reshape(len(k),4,9,4,9,2).mean((2,4)).reshape(len(k),16,2)
        ref = np.stack([np.stack([p[i-48:i,j].sum(0,dtype=float),p[i-144:i-48,j].sum(0,dtype=float)],axis=1)
                        for i in k])
        errors.append(abs(a-ref).max())
    assert max(errors)<.0001
    np.savez_compressed(path,cells=sites.cell.to_numpy(),values=result.astype('f4'),
                        maxerr=max(errors),counts=np.array(list(map(len,t))))
    print(year,'complete, maximum 9 km discrepancy',max(errors),flush=True)


if __name__=='__main__':
    b = Path(sys.argv[1])
    sites = panel(b)
    grid = weights(sites.cell.to_numpy(),36)
    for year in [2021,2022,2023]:
        local(b,grid,year,sites)
