"""Validation-only diagnostics at actual overpass times and on 2024 ISMN AM data."""
import sys
from response import Path, np, pd, panel, TILE, phases, aggregate, features, BANDS
from evaluate import write, hits

START = pd.Timestamp('2020-01-01')


def station_table(b):
    src = b.parent/'independent_recovery'
    br = b.parent/'brf36'
    meta = pd.read_csv(br/'inventory_private.csv',dtype={'station':str})
    pos = pd.read_csv(src/'inventory_private.csv',dtype={'station':str})
    meta = meta.join(pos.set_index('path')[['pixel','top','bottom','lat']],on='path',validate='1:1')
    ext = meta[meta.bottom.between(.049,.051)&(meta.top<=.051)&(meta.lat.abs()<60)]
    core = pd.read_csv(src/'subset'/'inventory_private.csv',dtype={'station':str})
    return {'external':(src/'subset',core),'extension':(br,ext)}


def valid_mean(x):
    n = np.isfinite(x).sum(0)
    return np.nansum(x,axis=0)/np.where(n>0,n,np.nan)


def match(table,s,pixels,times):
    base,meta = table[s.role]
    g = meta[(meta.network==s.network)&(meta.cell==s.cell)]
    t = np.asarray((times-START)/pd.Timedelta(hours=1))
    lo,hi = np.floor(t).astype(int),np.ceil(t).astype(int)
    values = []
    for px in pixels:
        stations = []
        for _,files in g[g.pixel==px].groupby('station'):
            replicates = []
            for k,v in files.iterrows():
                with np.load(base/'hours'/f'{k:05d}.npz') as a:
                    assert str(a['path'])==v.path
                    h = np.full(24*1827,np.nan)
                    h[a['ix']] = a['values']
                replicates.append(h[lo]+(t-lo)*(h[hi]-h[lo]))
            stations.append(valid_mean(np.stack(replicates)))
        values.append(valid_mean(np.stack(stations)))
    return np.stack(values,axis=1)


def am(b,s,px,rain):
    folder = (b.parent/'simple_offsets'/'extension' if s.role=='extension'
              else b.parent/'independent_recovery')
    days = pd.date_range('2024-06-01','2024-09-30')
    ix = (days-START).days
    with np.load(folder/f'obs_{s.cell}_private.npz') as f:
        y = f['y'][ix][:,pd.Index(f['pix']).get_indexer(px)]
        m = f['parent'][ix]
        keep = (m>=0)&(m<=float(f['phi']))&(f['flag'][ix]>0)
        y[~keep] = np.nan
        t = days+pd.to_timedelta(f['seconds'][ix],unit='s')
    cells,hours,a = rain
    j, = np.flatnonzero(cells==s.cell)
    end = hours.get_indexer(t.floor('h'))+1
    assert end.min()>=144
    data = a[:,j][:,TILE[px]]
    r = np.stack([data[i-48:i].sum(0) for i in end])
    e = np.stack([data[i-144:i-48].sum(0) for i in end])
    # Never replace missing precipitation by zero, including the 18 June gap.
    y[~np.isfinite(r+e)] = np.nan
    return y,phases(r,e,5)


def evaluate_ground(b):
    pairs = pd.read_csv(b/'pair_scores_private.csv')
    pairs = pairs.query("year==2024 and local and reference=='matched'")
    meta = station_table(b)
    with np.load(b/'hourly_2024.npz') as f:
        rain = (f['cells'],pd.DatetimeIndex(f['hours']),f['precip'].astype(float))
    records,steps = [],[]
    for s in panel(b).itertuples():
        g = pairs[pairs.site==s.site]
        if g.empty:
            continue
        pixels = np.union1d(g.i,g.j)
        with np.load(b/'maps'/f'{s.cell}_2024.npz') as f:
            times = pd.DatetimeIndex(f['dates'])
            states = f['states'][:,:,TILE[pixels]]
            conditions = f['qualify'][:,:,TILE[pixels]]
        with np.load(b.parent/'s1_order'/'maps'/f'{s.cell}_2024.npz') as f:
            radar = f['db'][:,pixels]
        field = match(meta,s,pixels,times)
        target,weather = am(b,s,pixels,rain)
        for row in g.itertuples():
            jj = pd.Index(pixels).get_indexer([row.i,row.j])
            for period,obs,flag in [('overpass',field,states),('target_am',target,weather)]:
                ref = obs[:,jj]
                valid = np.isfinite(ref).all(1)
                if period=='overpass':
                    valid &= np.isfinite(radar[:,jj]).all(1)
                labels = flag[:,:,jj] & valid[None,:,None]
                v,n = aggregate(ref,labels)
                if n.min()<2:
                    continue
                ground = features(v)
                if period=='overpass':
                    vv = features(aggregate(radar[:,jj],labels)[0])
                for k in BANDS:
                    truth = ground[k][0]-ground[k][1]
                    pred = (vv[k][0]-vv[k][1]) if period=='overpass' else getattr(row,k)
                    if np.isfinite(pred) and abs(truth)>1.e-12:
                        records.append(dict(site=s.site,period=period,method=k,
                                       radar_matches_field_response=hits(pred,truth),
                                       field_response_matches_wetness=hits(truth,row.observed),
                                       radar_matches_wetness=hits(pred,row.observed)))
            ok = np.isfinite(field[:,jj]+radar[:,jj]).all(1)
            for k,name in enumerate(['step','isolated','dry_rate']):
                passes = np.where(conditions[k,:,jj[0]] & ok[1:] & ok[:-1])[0]
                for idx in passes:
                    df = field[idx+1,jj]-field[idx,jj]
                    dr = radar[idx+1,jj]-radar[idx,jj]
                    if abs(df[0]-df[1])>1e-12:
                        steps.append(dict(site=s.site,method=name,
                                          match=hits(df[0]-df[1],dr[0]-dr[1])))
    z = pd.DataFrame(records)
    out = z.groupby(['period','method']).agg(parents=('site','nunique'),pairs=('site','size'),
          response_agreement=('radar_matches_field_response','sum'),
          field_agrees_with_season=('field_response_matches_wetness','sum'),
          radar_agrees_with_season=('radar_matches_wetness','sum')).reset_index()
    write(out,'response_validation')
    print(out.to_string(index=False))
    a = pd.DataFrame(steps,columns=['site','method','match'])
    counts = a.groupby('method').agg(parents=('site','nunique'),pair_events=('match','size'),
                                     correct=('match','sum')).reset_index()
    write(counts,'event_validation')
    print(counts.to_string(index=False))


if __name__=='__main__':
    evaluate_ground(Path(sys.argv[1]))
