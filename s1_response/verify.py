"""Reconstruct primary rainfall sums and paired scores directly using timestamp masks."""
import sys
import rasterio as rio
from response import OUT, Path, panel, np, pd, BANDS, DX, forcing


def check_pairs(b,sites,d):
    rain = forcing(b,[2021,2022,2023])
    core = d.query("reference=='matched' and year==2024 and local")
    assert len(core)==23 and core.site.nunique()==20
    event_totals = np.zeros(3,int)
    n = 0
    errors = []
    for row in core.itertuples():
        c = sites.loc[row.site,'cell']
        tile = (row.i//36//9)*4+(row.i%36)//9
        assert tile==(row.j//36//9)*4+(row.j%36)//9
        with np.load(b.parent/'s1_order'/'maps'/f'{c}_2024.npz') as src:
            dates = pd.DatetimeIndex(src['dates'])
            db = src['db'][:,[row.i,row.j]]
        assert np.isfinite(db).all()
        a,e,lag = [],[],[]
        for j,t in enumerate(dates):
            cells,hours,precip = rain[t.year]
            p = precip[:,np.flatnonzero(cells==c)[0],tile]
            age = (t-hours)/pd.Timedelta(hours=1)
            a.append(p[(age>=0)&(age<48)].sum())
            e.append(p[(age>=48)&(age<144)].sum())
            if j:
                lag.append(p[(hours>dates[j-1])&(hours<=t)].sum())
        a,e,lag = np.array(a),np.array(e),np.array(lag)
        with np.load(b/'maps'/f'{c}_2024.npz') as f:
            errors.extend([np.max(abs(f['recent'][:,tile]-a)),np.max(abs(f['early'][:,tile]-e))])
        a,e,lag = [np.round(z,5) for z in [a,e,lag]]
        w,m,r = a>=5,(a<=1)&(e>=5),a+e<=1
        n += len(a)
        assert [w.sum(),m.sum(),r.sum()]==[row.n_wet,row.n_mid,row.n_dry]
        wet,mid,dry = [np.median(db[q],axis=0) for q in [w,m,r]]
        lift,late = wet-dry,mid-dry
        for val,key in zip([lift,mid-wet,late,lift+(mid-wet)/2],BANDS):
            np.testing.assert_allclose(val[0]-val[1],getattr(row,key),atol=1.e-10,rtol=0)
        days = np.array([(v-u).total_seconds()/86400 for u,v in zip(dates[:-1],dates[1:])])
        can = (days>=5)&(days<=13)&(dates[1:].year==dates[:-1].year)
        up = r[:-1]&w[1:]&can
        switch = [up,up&(lag-a[1:]<=1),w[:-1]&can&(lag<=1)]
        event_totals += [k.sum() for k in switch]
        for k,name in zip(switch,['step','isolated','dry_rate']):
            assert k.sum()==getattr(row,'n_'+name)
            change = db[1:]-db[:-1]
            if name=='dry_rate':
                change = change/days[:,None]
            if k.any():
                delta = np.median(change[k],axis=0)
                np.testing.assert_allclose(delta[0]-delta[1],getattr(row,name),atol=1e-11,rtol=0)
            else:
                assert np.isnan(getattr(row,name))
    assert max(errors)<1e-7
    assert list(event_totals)==[35,7,3]
    return dict(primary_pairs=len(core),pair_passes=n,max_mm_error=max(errors),
                transitions=event_totals[0],isolated_events=event_totals[1],dry_intervals=event_totals[2])


def verify(b):
    sites = panel(b).set_index('site')
    d = pd.read_csv(b/'pair_scores_private.csv')
    stats = check_pairs(b,sites,d)
    old = pd.read_csv(b.parent/'s1_order'/'pairs_private.csv')
    old = old[old.site.isin(sites.index)]
    idx = ['year','site','i','j','reference']
    assert not d.duplicated(idx).any()
    m = d.merge(old,on=idx,validate='1:1')
    assert len(m)==len(d)==len(old)
    for key in ['days','observed','vv','soil']:
        np.testing.assert_allclose(m[key+'_x'],m[key+'_y'],atol=1.e-13,rtol=0,equal_nan=True)
    score = pd.read_csv(OUT/'scores.csv')
    for row in score.itertuples():
        g = d[(d.year==row.year)&(d.reference==row.reference)&
              ((d.group=='texas')==(row.cohort=='texas'))]
        if row.scope=='within9':
            g = g[g.local]
        assert len(g)==row.eligible
        g = g.dropna(subset=BANDS+['vv','soil'])
        assert len(g)==row.pairs
        for key,v in [(row.method,row.wins),('vv',row.vv_wins),('soil',row.soil_wins)]:
            assert ((g[key]*g.observed>0).sum()+.5*(g[key]==0).sum())==v
    cover = pd.read_csv(OUT/'coverage.csv')
    for row in cover.itertuples():
        c = sites.loc[row.site,'cell']
        with np.load(b/'maps'/f'{c}_{row.target}.npz') as z:
            t = pd.DatetimeIndex(z['dates'])
            assert t.max().year==row.target-1 and t.min().year==row.target-3
            assert (np.diff(t)/np.timedelta64(1,'h')>24).all()
            with rio.open(b/'maps'/f'{c}_{row.target}.tif') as f:
                assert f.crs.to_epsg()==6933 and f.shape==(36,36) and list(f.descriptions)==BANDS
                assert np.isclose(f.transform.a,DX/36) and np.isclose(f.transform.c,(c%1000-483)*DX)
                assert np.isclose(f.transform.f,(204-c//1000)*DX)
                a = f.read(masked=True).filled(np.nan).reshape(4,1296)
                for i,k in enumerate(BANDS):
                    np.testing.assert_array_equal(a[i],z[k].astype('f4'))
                assert np.isfinite(a[-1]).sum()==row.supported_pixels
    errs = []
    for y in [2021,2022,2023]:
        with np.load(b/f'fine_{y}.npz') as f:
            errs.append(float(f['maxerr']))
    assert max(errs)<1.e-4
    with np.load(b/'hourly_2024.npz') as z:
        invalid = ~np.isfinite(z['precip'])
        assert invalid.any((1,2)).sum()==24 and (invalid.any((1,2))==invalid.all((1,2))).all()
        assert pd.DatetimeIndex(z['hours'][invalid.all((1,2))]).equals(pd.date_range('2024-06-18',periods=24,freq='h'))
    stats.update(fine_to_tile_max_mm=max(errs),archive_rows=len(m),score_rows=len(score),
                 map_files=len(cover),missing_hours_2024=int(invalid.any((1,2)).sum()),
                 valid_2024=int(cover[cover.target==2024].supported_pixels.sum()),
                 possible_2024=int((cover.target==2024).sum()*1296))
    pd.DataFrame([stats]).to_csv(OUT/'checks.csv',index=False)
    print(stats)


if __name__=='__main__':
    verify(Path(sys.argv[1]))
