"""Recompute the previous Sentinel-1 comparators without accessing the ground order."""
from census import Path, sys, np, pd, HERE, OUT, ThreadPoolExecutor
from weather import registry, filename
from sat_history import targets
from maps import power, median
import json

sys.path.insert(0,str(HERE.parent/'s1_response'))
from response import phases, aggregate, features, TILE


def history(b,items,dates):
    a,e = [np.full((len(dates),16),np.nan) for _ in range(2)]
    for tile,lat,lon in sorted(items):
        for y in dates.year.unique():
            with np.load(filename(b,y,lat,lon)) as f:
                times,x = pd.DatetimeIndex(f['hours']),f['precip']
            idx = np.flatnonzero(dates.year==y)
            end = times.get_indexer(dates[idx].floor('h'))+1
            assert end.min()>=144 and (times[end-1]<=dates[idx]).all()
            a[idx,tile] = [x[k-48:k].sum() for k in end]
            e[idx,tile] = [x[k-144:k-48].sum() for k in end]
    return a,e


def build(b,entries,objects,s,items):
    assert entries
    scenes = [objects[q[0]][0] for q in entries]
    dates = pd.DatetimeIndex([pd.Timestamp(x['when']).tz_convert(None) for x in scenes])
    assert dates.is_monotonic_increasing and dates.normalize().is_unique
    assert set(dates.year)==set(range(s.year-3,s.year))
    assert dates.month.isin([6,7,8,9]).all()
    assert len(set((x['track'],x['direction']) for x in scenes))==1
    db = []
    for group in entries:
        v = power(b,objects[group[0]],s.cell)
        for key in group[1:]:
            u = power(b,objects[key],s.cell)
            v = np.where(np.isfinite(v),v,u)
        db.append(v)
    db = np.stack(db)
    vv = np.mean([median(db[dates.year==yr]) for yr in range(s.year-3,s.year)],axis=0)
    a,e = history(b,items,dates)
    flag = phases(a,e,5)&np.isfinite(a+e)[None,:,:]
    levels,counts = aggregate(db,flag[:,:,TILE],minimum=2)
    pred = features(levels)
    np.savez_compressed(b/'radar'/f'{s.cell}_{s.year}.npz',db=db,dates=dates.to_numpy(),vv=vv,**pred,
                        counts=counts,levels=levels,states=flag,recent=a,earlier=e)
    return dict(site=s.site,target=s.year,passes=len(dates),tiles_requested=len(items),
                first=str(dates.min().date()),last=str(dates.max().date()),
                vv_valid=np.isfinite(vv).sum(),md_valid=np.isfinite(pred['retained']).sum(),
                response_valid=np.isfinite(pred['response']).sum())


def main(b):
    (b/'radar').mkdir(exist_ok=True)
    t = targets(b)
    windows = json.loads((b/'windows_private.json').read_text())
    objects = {v['id']:(v,cells) for v,cells in json.loads((b/'queue_private.json').read_text())}
    info = registry(b)
    def task(s):
        return build(b,windows[f'{s.cell}_{s.year}'],objects,s,info[s.cell,s.year])
    with ThreadPoolExecutor(5) as pool:
        rows = list(pool.map(task,t.itertuples()))
    out = pd.DataFrame(rows)
    out.to_csv(OUT/'radar.csv',index=False)
    print(len(rows),'parent years',out.passes.sum(),'passes',len(objects),'frames',flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
