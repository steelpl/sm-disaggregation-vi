"""Build fixed, out-of-year rank maps without opening an ISMN observation file."""
import sys
from concurrent.futures import ThreadPoolExecutor
import json
import rasterio as rio
from scipy.stats import rankdata
from scenes import Path, OUT, np, pd, DX, extent, targets
from collect import path

PIX = np.arange(1296)
TILE = (PIX//324)*4+(PIX%36)//9


def median(x):
    f = np.full(x.shape[1],np.nan)
    keep = np.isfinite(x).sum(0)>=3
    f[keep] = np.nanmedian(x[:,keep],axis=0)
    return f


def percentile(v):
    out = np.full(len(v),np.nan)
    for k in range(16):
        live = (TILE==k) & np.isfinite(v)
        if live.any():
            out[live] = 100*(rankdata(v[live])-.5)/live.sum()
    return out


def render(b,cell,year,tag,score,levels):
    x,y = extent(cell)
    with rio.open(b/'maps'/f'{cell}_{tag}.tif','w',driver='GTiff',width=36,height=36,
                  count=2,dtype='float32',compress='deflate',predictor=3,nodata=-9999.,
                  crs='EPSG:6933',transform=rio.transform.from_origin(x,y,DX/36,DX/36)) as ds:
        for i,v in enumerate([score,percentile(score)],1):
            ds.write(np.where(np.isfinite(v),v,-9999.).reshape(36,36).astype('f4'),i)
        ds.descriptions = ('Mean of summer median VV backscatter (dB)',
                           'VV percentile among valid pixels inside each nominal 9 km tile')
        ds.update_tags(target_year=str(year),first_year=str(year-levels),last_year=str(year-1),
                       source='Sentinel-1 IW RTC VV',interpretation='Higher ranks assumed wetter')


def power(b,entry,c):
    scene,cells = entry
    with np.load(path(b,scene,cells)) as d:
        j, = np.flatnonzero(d['cells']==c)
        assert str(d['when'])==scene['when'] and int(d['track'])==scene['track']
        raw = d['vv'][j].astype('f8')
        assert (raw[np.isfinite(raw)]>0).all()
        return 10*np.log10(raw)


def build(b,s,windows,objects,edges,links):
    rows = []
    raw, added = {}, {}
    for label,ids in windows.items():
        n = 5 if label=='five' else 3
        year = 2024 if label=='five' else int(label)
        ys = np.arange(year-n,year)
        if not ids:
            raise ValueError(f'No eligible track for {s.site} {label}')
        scenes = [objects[k][0] for k in ids]
        assert len(set((v['track'],v['direction']) for v in scenes))==1
        dates = pd.DatetimeIndex([pd.Timestamp(v['when']).tz_convert(None) for v in scenes])
        assert dates.is_monotonic_increasing and dates.normalize().is_unique
        assert dates.year.isin(ys).all() and ((dates.month>=6)&(dates.month<=9)).all()
        for k in ids:
            if k not in raw:
                raw[k] = power(b,objects[k],s.cell)
                added[k] = 0
                for j in links.get(k,[]):
                    other = power(b/'edges',edges[j],s.cell)
                    fill = ~np.isfinite(raw[k]) & np.isfinite(other)
                    raw[k][fill] = other[fill]
                    added[k] += fill.sum()
        db = np.stack([raw[k] for k in ids])
        annual = np.stack([median(db[dates.year==y]) for y in ys])
        count = np.array([(dates.year==y).sum() for y in ys])
        score = annual.mean(0)
        good = np.isfinite(score)
        rows.append(dict(site=s.site,group=s.role,network=s.network,target=year,summers=n,
                         track=scenes[0]['track'],direction=scenes[0]['direction'],
                         scenes=len(ids),min_scenes=count.min(),valid_pixels=good.sum(),
                         extra_values=sum(added[k] for k in ids),
                         total_pixels=len(score),last_pass=dates.max().strftime('%Y-%m-%d')))
        np.savez_compressed(b/'maps'/f'{s.cell}_{label}.npz',score=score,annual=annual,
                            years=ys,db=db,dates=dates.to_numpy(),ids=np.array(ids))
        if good.any():
            render(b,s.cell,year,label,score,n)
    return rows


def main(b):
    (b/'maps').mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    windows = json.loads((b/'windows_private.json').read_text())
    objects = {s['id']:(s,c) for s,c in json.loads((b/'queue_private.json').read_text())}
    rows = []
    edges = {s['id']:(s,c) for s,c in json.loads((b/'edges'/'queue_private.json').read_text())}
    links = json.loads((b/'edges'/'links_private.json').read_text())
    def work(s):
        return build(b,s,windows[str(s.cell)],objects,edges,links[str(s.cell)])
    with ThreadPoolExecutor(5) as pool:
        for group in pool.map(work,targets(b)):
            rows.extend(group)
            print(group[0]['site'],len(rows),flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(OUT/'coverage.csv',index=False)
    print(table.groupby(['target','summers']).agg({'site':'size','scenes':'sum',
                                                    'valid_pixels':['min','mean']}))


if __name__=='__main__':
    main(Path(sys.argv[1]))
