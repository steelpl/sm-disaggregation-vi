"""Independent reconstruction of the morning labels, rainfall clocks, map bands and hits."""
from pathlib import Path
import os, sys, json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import rasterio as rio
from scipy.stats import rankdata

OUT = Path(__file__).resolve().parent/'results'
METHODS = ['retained','response','vv','soil','lift','loss_signed']
PIX = np.arange(1296)
TILE = (PIX//36//9)*4+(PIX%36//9)
TOL = 1.e-5


def raw_mornings(b,inv,sites):
    # Read original hourly files using a byte-level parser and group by station before pixel.
    raw = Path(os.environ['ISMN_ROOT'])
    files = inv.merge(sites[['cell','network','hour']])
    def read(v):
        hh = f'{v.hour:02d}:00'.encode()
        a = []
        with (raw/v.path).open('rb') as f:
            for line in f:
                if line[:4] not in [b'2024',b'2025'] or not b'06'<=line[5:7]<=b'09':
                    continue
                tokens = line.split()
                if tokens[1]!=hh or tokens[13]!=b'G':
                    continue
                val = float(tokens[12])
                if 0<=val<=1:
                    a.append((v.network,v.cell,v.pixel,v.station,tokens[0].decode(),val))
        return a
    with ThreadPoolExecutor(5) as pool:
        rows = [row for chunk in pool.map(read,files.itertuples()) for row in chunk]
    idx = ['network','cell','pixel','station','date']
    a = pd.DataFrame(rows,columns=idx+['sm']).groupby(idx).sm.mean().reset_index()
    wide = a.groupby(['network','cell','pixel','date']).sm.mean().unstack('pixel')
    return {k:g.reset_index(level=[0,1],drop=True) for k,g in wide.groupby(level=[0,1])}


def raw_pairs(ref):
    from itertools import combinations
    rows = []
    for (net,c),g in ref.items():
        for y in [2024,2025]:
            w = g[g.index.str.startswith(str(y))].dropna(axis=1,how='all')
            for i,j in combinations(sorted(w.columns),2):
                q = w[[i,j]].dropna()
                if len(q)>=60:
                    rows.append(dict(year=y,network=net,cell=c,i=i,j=j,local=TILE[i]==TILE[j],
                                     days=len(q),actual=q[i].mean()-q[j].mean()))
    return pd.DataFrame(rows)


def check_maps(b,sites):
    hourly = {}
    for y in range(2021,2025):
        with np.load(b/f'hourly_{y}.npz') as f:
            times = pd.DatetimeIndex(f['hours'])
            assert np.all(np.diff(times)==np.timedelta64(1,'h'))
            assert np.array_equal(np.isfinite(f['precip']),f['area']>=.95)
            hourly[y] = times,f['cells'],f['precip'].astype(float)
    nfile = nadj = nbad = ntime = npixel = 0
    q = {x['id']:x for x,c in json.loads((b/'queue_private.json').read_text())}
    windows = json.loads((b/'windows_private.json').read_text())
    for s in sites.drop_duplicates('cell').itertuples():
        for year in [2024,2025]:
            stem = b/'maps'/f'{s.cell}_{year}'
            with np.load(stem.with_suffix('.npz')) as z:
                t = pd.DatetimeIndex(z['dates'])
                v = z['db']
                group = windows[str(s.cell)][str(year)]
                assert len(t)==len(group) and t.is_monotonic_increasing
                assert len({(q[ids[0]]['track'],q[ids[0]]['direction']) for ids in group})==1
                assert set(t.year)==set(range(year-3,year))
                assert t.normalize().is_unique
                recent,early = [],[]
                for dt,ids in zip(t,group):
                    assert pd.Timestamp(q[ids[0]]['when']).tz_convert(None)==dt
                    for k in ids[1:]:
                        assert (q[k]['track'],q[k]['direction'],q[k]['day'],k[:3])==(
                            q[ids[0]]['track'],q[ids[0]]['direction'],q[ids[0]]['day'],ids[0][:3])
                        assert 5<abs((pd.Timestamp(q[k]['when']).tz_convert(None)-dt).total_seconds())<=65
                        nadj += 1
                    times,cells,rain = hourly[dt.year]
                    j, = np.flatnonzero(cells==s.cell)
                    lag = np.asarray((dt-times)/pd.Timedelta(hours=1))
                    x = rain[(lag>=0)&(lag<48),j]
                    u = rain[(lag>=48)&(lag<144),j]
                    assert len(x)==48 and len(u)==96
                    recent.append(x.sum(0))
                    early.append(u.sum(0))
                a,e = np.stack(recent),np.stack(early)
                np.testing.assert_allclose(a,z['recent'])
                np.testing.assert_allclose(e,z['early'])
                ok = np.isfinite(a+e)
                st = np.stack([a>=5-TOL,(a<=1+TOL)&(e>=5-TOL),a+e<=1+TOL]) & ok
                assert np.array_equal(st,z['states']) and np.all(st.sum(0)<=1)
                nbad += (~ok).sum()
                ntime += len(t)
                levels = []
                for h,state in enumerate(st):
                    d = np.where(state[:,TILE],v,np.nan)
                    counts = np.isfinite(d).sum(0)
                    assert np.array_equal(counts,z['counts'][h])
                    good = counts>=2
                    x = np.full(1296,np.nan)
                    x[good] = np.nanquantile(d[:,good],.5,axis=0)
                    levels.append(x)
                w,m,d = levels
                for k,vv in dict(retained=m-d,response=(w+m)/2-d,lift=w-d,loss_signed=m-w).items():
                    np.testing.assert_allclose(z[k],vv,atol=1e-10)
                scores = []
                for y in range(year-3,year):
                    a = v[t.year==y]
                    k = np.isfinite(a).sum(0)>=3
                    s0 = np.full(1296,np.nan)
                    s0[k] = np.nanmedian(a[:,k],axis=0)
                    scores.append(s0)
                np.testing.assert_allclose(np.mean(scores,axis=0),z['vv'])
            md = (m-d).reshape(36,36)
            pct = np.full((36,36),np.nan)
            for i in range(0,36,9):
                for j in range(0,36,9):
                    block = md[i:i+9,j:j+9]
                    valid = np.isfinite(block)
                    if valid.any():
                        pct[i:i+9,j:j+9][valid] = 100*(rankdata(block[valid])-.5)/valid.sum()
            with rio.open(stem.with_suffix('.tif')) as f:
                assert f.count==2 and f.crs.to_epsg()==6933 and f.shape==(36,36)
                assert int(f.tags()['last_summer'])==year-1
                assert np.isclose(f.transform.a,36032.220840584/36)
                np.testing.assert_allclose(f.read(masked=True).filled(np.nan),np.stack([md,pct]),
                                           atol=1e-5,rtol=1.e-6)
            nfile += 1
            npixel += md.size
    return dict(map_files=nfile,map_pixels=npixel,frames=len(q),parent_passes=ntime,
                adjacent_frames=nadj,excluded_tile_passes=nbad)


def main(b):
    sites = pd.read_csv(b/'sites_private.csv')
    panel = pd.read_csv(b.parent/'simple_offsets'/'panel_private.csv')
    old = pd.read_csv(b.parent/'independent_recovery'/'inventory_private.csv',dtype={'station':str})
    inv = pd.read_csv(b/'inventory_private.csv',dtype={'station':str})
    old = old[old.cell.isin(panel.cell)]
    assert not set(inv.cell)&set(panel.cell)
    assert not set(zip(inv.network,inv.station))&set(zip(old.network,old.station))
    assert not set(zip(inv.lat,inv.lon))&set(zip(old.lat,old.lon))
    assert inv.bottom.between(.049,.051).all() and (inv.top<=.051).all()
    print('Parent, station and coordinate exclusions verified',flush=True)
    x = raw_pairs(raw_mornings(b,inv,sites))
    z = pd.read_csv(b/'comparisons_private.csv')
    keys = ['year','cell','network','i','j','days','local']
    tab = x.merge(z,on=keys,validate='one_to_one')
    assert len(x)==len(z)==len(tab)
    np.testing.assert_allclose(tab.actual,tab.obs,atol=1.e-12,rtol=0)
    print('Raw reference pairs verified',len(tab),flush=True)
    scores = pd.read_csv(OUT/'scores.csv')
    coverage = pd.read_csv(OUT/'coverage.csv')
    checks = []
    for y in [2025,2024]:
        for scope in ['tile9','parent36']:
            a = tab[tab.year==y]
            if scope=='tile9':
                a = a[a.local]
            c = a[a.common&(a.actual.abs()>1.e-12)]
            pick = scores[(scores.scope==scope)&(scores.year==y)&(scores.test=='common')]
            for method in METHODS:
                wins = []
                for t in c.itertuples():
                    with np.load(b/'maps'/f'{t.cell}_{y}.npz') as f:
                        field = f[method]
                    j,k = (t.i,t.j) if t.actual>0 else (t.j,t.i)
                    wins.append((1 if field[j]>field[k] else 0) if field[j]!=field[k] else .5)
                row = pick[pick.method==method].iloc[0]
                assert row.pairs==len(c) and row.correct==sum(wins)
            cov = coverage[(coverage.target==y)&coverage.site.isin(a.site)]
            keys = {(v.network,v.cell,p) for v in c.itertuples() for p in [v.i,v.j]}
            checks.append(dict(year=y,scope=scope,eligible=len(a),eligible_parents=a.site.nunique(),
                               no_md=a.retained.isna().sum(),md_no_w=(a.retained.notna()&a.response.isna()).sum(),
                               common=len(c),common_pixels=len(keys),parents=c.site.nunique(),pair_days=c.days.sum(),
                               min_days=c.days.min(),max_days=c.days.max(),median_m=c.nm.median(),median_d=c.nd.median(),
                               grid_pixels=1296*len(cov),grid_md=cov.valid_md.sum(),grid_joint=cov.valid_combined.sum()))
    print('Order counts agree with exported scores',flush=True)
    metrics = check_maps(b,sites)
    metrics.update(excluded_parents=panel.cell.nunique(),overlap_parents=0,overlap_stations=0,
                   overlap_locations=0,raw_pair_seasons=len(x),common_score_checks=len(METHODS)*4)
    pd.DataFrame(checks).to_csv(OUT/'support.csv',index=False)
    pd.DataFrame([metrics]).to_csv(OUT/'checks.csv',index=False)
    print(metrics,flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
