"""Check sampled HAND integrals, every map band, precipitation clocks and scores."""
from census import Path, sys, pd, np, OUT, DX
from hand import panels, corners, tiles
from weather import filename, registry
from pyproj import Transformer
import rasterio as rio
import json


def check_pixels(b,tab,old):
    trans = Transformer.from_crs(4326,6933,always_xy=True)
    sample = pd.concat([tab,old])
    peak = 0.
    checked = 0
    for c,g in sample.groupby('cell'):
        distinct = np.array(sorted(set(g.i)|set(g.j)))
        x,y = corners(c)
        w = DX/36
        total = np.zeros(len(distinct))
        area = np.zeros_like(total)
        for name,_ in tiles(c):
            f = b/'hand'/(name+'.npz')
            if not f.exists():
                continue
            with np.load(f) as src:
                lon,lat,v = src['x'],src['y'],src['v']
            u = trans.transform(lon,np.zeros_like(lon))[0]
            z = trans.transform(np.zeros_like(lat),lat)[1]
            for k,p in enumerate(distinct):
                i,j = divmod(p,36)
                wx = np.diff(np.clip(u,x+j*w,x+(j+1)*w))
                wy = -np.diff(np.clip(z,y-(i+1)*w,y-i*w))
                ix = np.ix_(wy>0,wx>0)
                values = v[ix]
                weights = np.outer(wy[wy>0],wx[wx>0])
                use = np.isfinite(values)&(values>=0)&(values<10000)
                area[k] += weights[use].sum()
                total[k] += (values[use]*weights[use]).sum()
        with np.load(b/'maps'/f'{c}.npz') as f:
            assert np.all(area>.95*w*w)
            error = np.max(np.abs(total/area+f['hand'][distinct]))
            peak = max(peak,error)
            assert error<1.e-7
        checked += len(distinct)
    return checked,peak


def check_maps(b):
    d = panels(b)
    for c in d.cell:
        with np.load(b/'maps'/f'{c}.npz') as f:
            h,s,j = f['hand'],f['soil'],f['joint']
            assert (f['area']>=.95).all()
        use = np.isfinite(h+s)
        def rank(x):
            return (pd.Series(x).rank().to_numpy()-.5)/np.isfinite(x).sum()
        expected = np.full(1296,np.nan)
        expected[use] = (rank(h[use])+rank(s[use]))/2
        np.testing.assert_allclose(expected,j)
        t = j.reshape(36,36)
        pct = np.full_like(t,np.nan)
        for row in range(0,36,9):
            for col in range(0,36,9):
                block = t[row:row+9,col:col+9]
                if np.isfinite(block).any():
                    pct[row:row+9,col:col+9] = 100*rank(block.ravel()).reshape(9,9)
        with rio.open(b/'maps'/f'{c}.tif') as src:
            assert src.shape==(36,36) and src.count==4 and src.crs.to_epsg()==6933
            assert np.isclose(src.transform.a,DX/36) and np.isclose(src.transform.e,-DX/36)
            np.testing.assert_allclose([src.transform.c,src.transform.f],corners(c))
            v = src.read(masked=True).filled(np.nan).reshape(4,-1)
            np.testing.assert_allclose(v,np.stack([-h,s,j,pct.ravel()]),atol=1.e-6,rtol=1.e-6)
    return len(d)


def check_radar(b):
    count,checks = 0,0
    source = json.loads((b/'queue_private.json').read_text())
    for (c,y),tiles0 in registry(b).items():
        with np.load(b/'radar'/f'{c}_{y}.npz') as f:
            dt = pd.DatetimeIndex(f['dates'])
            assert set(dt.year)==set(range(y-3,y)) and dt.normalize().is_unique
            recent,early,states,db = f['recent'],f['earlier'],f['states'],f['db']
            count += len(dt)
            for tile,lat,lon in tiles0:
                pix = [36*i+j for i in range(36) for j in range(36) if (i//9)*4+(j//9)==tile]
                for yr in dt.year.unique():
                    with np.load(filename(b,yr,lat,lon)) as r:
                        hours,rain = pd.DatetimeIndex(r['hours']),r['precip']
                    for i in np.flatnonzero(dt.year==yr):
                        lag = np.asarray((dt[i]-hours)/pd.Timedelta(hours=1))
                        a = rain[(lag>=0)&(lag<48)].sum()
                        e = rain[(lag>=48)&(lag<144)].sum()
                        np.testing.assert_allclose([a,e],[recent[i,tile],early[i,tile]])
                        if np.isfinite(a+e):
                            assert list(states[:,i,tile])==[a>=4.99999,a<=1.00001 and e>=4.99999,
                                                           a+e<=1.00001]
                        else:
                            assert not states[:,i,tile].any()
                        checks += 1
                levels = []
                for mask in states[:,:,tile]:
                    v = pd.DataFrame(db[mask][:,pix])
                    levels.append(v.median().where(v.count()>=2).to_numpy())
                w,m,d = levels
                vv = []
                for yr in range(y-3,y):
                    v = pd.DataFrame(db[dt.year==yr][:,pix])
                    vv.append(v.median().where(v.count()>=3).to_numpy())
                for key,val in {'response':(w+m)/2-d,'retained':m-d,'loss_signed':m-w,
                                'vv':np.mean(vv,axis=0)}.items():
                    np.testing.assert_allclose(f[key][pix],val)
    return len(source),count,checks


def verify_totals(tab,old):
    scores = pd.read_csv(OUT/'scores.csv')
    total = 0
    for (panel,scope,test),rows in scores.groupby(['panel','scope','test']):
        v = old if panel=='prior_US' else tab
        if panel=='strict':
            v = v[v.fresh]
        if scope=='tile9':
            v = v[v.local]
        if test=='early':
            v = v[v.year<2018]
        if test=='persistent':
            v = v[(v.obs*v.prior>0)&(v.prior.abs()>1e-12)]
        if test=='observed_repeat':
            v = v[v.prior.abs()>1e-12]
        ref = {'first_summer':'prior','all_dates':'season'}.get(test,'obs')
        v = v[v[ref].abs()>1.e-12].dropna(subset=list(rows.method))
        for row in rows.itertuples():
            h = np.where(v[ref]>0,v[row.method],-v[row.method])
            wins = np.sum(h>1.e-12)+.5*np.sum(np.abs(h)<=1.e-12)
            assert len(h)==row.pairs and wins==row.correct
            total += 1
    return total


def main(b):
    t = pd.read_csv(b/'test_private.csv')
    u = pd.read_csv(b/'old_private.csv')
    totals = verify_totals(t,u)
    print('Reproduced score rows',totals,flush=True)
    n,err = check_pixels(b,t,u)
    print('Independent HAND means',n,err,flush=True)
    files = check_maps(b)
    frames,passes,windows = check_radar(b)
    summary = dict(map_files=files,hand_source_tiles=len(list((b/'hand').glob('*.npz'))),
                   checked_hand_pixels=n,max_hand_error_m=err,radar_frames=frames,
                   parent_passes=passes,rain_windows=windows,verified_score_rows=totals)
    pd.DataFrame([summary]).to_csv(OUT/'checks.csv',index=False,float_format='%.6g')
    print(summary,flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
