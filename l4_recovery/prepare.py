"""Check grid geometry, isolate test labels and build retrospective NDVI input for MATLAB."""
import sys
import re
import h5py
from scipy.io import savemat
from study import (Path, np, pd, sites, source, output, down, index, clock, FIT, DAYS,
                   SPIN, TEST, VI_DATES, DX, INVERSE, extent)


def geometry(table, constants):
    rows = []
    with h5py.File(constants,'r') as f:
        lat, lon = f['cell_lat'][:], f['cell_lon'][:]
        for site in table.itertuples():
            c = site.cell
            i,j = index(c)
            x,y = extent(c)
            jj,ii = np.meshgrid(np.arange(4)+.5,np.arange(4)+.5)
            u,v = INVERSE.transform(x+jj*DX/4,y-ii*DX/4)
            dlat = abs(lat[i:i+4,j:j+4]-v).max()
            dlon = abs(lon[i:i+4,j:j+4]-u).max()
            assert max(dlat,dlon)<1e-4, (c,dlat,dlon)
            rows.append(dict(site=site.site,utc=clock(c),max_lat_deg=dlat,max_lon_deg=dlon))
    output(rows,'geometry')


def extract(b, years=(2024,2023)):
    table = sites(b)
    geometry(table,Path(b.anchor)/'Resources'/'SMAP_L4_SM_lmc_00000000T000000_Vv8011_001.h5')
    files = {}
    for f in (b/'l4').glob('SMAP_L4_SM_gph_*.h5.npy'):
        key = f.name.split('_')[4]
        assert key not in files and re.fullmatch(r'\d{8}T\d{6}',key)
        files[key] = f
    items = []
    for year in years:
        dates = pd.date_range(f'{year}-05-01',f'{year}-09-30')
        a = {c:np.empty((len(dates),16)) for c in table.cell}
        for hh in ('073000','133000'):
            cells = [c for c in table.cell if clock(c)==hh]
            for i,d in enumerate(dates):
                path = files[d.strftime('%Y%m%dT')+hh]
                z = np.load(path)
                assert z.shape == (200,1360)
                for c in cells:
                    r,s = index(c)
                    r,s = r-240,s-640
                    assert 0<=r<=196 and 0<=s<=1356
                    a[c][i] = z[r:r+4,s:s+4].ravel()
                items.append(dict(date=str(d.date()),midpoint=hh,granule=path.name[:-4]))
        for c,arr in a.items():
            assert np.isfinite(arr).all() and arr.min() >= 0 and arr.max() <= 1
            # Current-year 9 km values are opened only for evaluation after this step.
            np.save(b/f'children_{year}_{c}.npy',arr)
            np.save(b/f'mean_{year}_{c}.npy',arr.mean(axis=1))
        print('parsed',year,len(dates)*2,'complete granules')
    assert len(items) == 306*len(years)
    if len(items)==612:
        output(items,'granules')


def daily_vi(b,c):
    prior = np.load(b.parent/'local_bias'/f'enhanced_{c}.npz')
    np.testing.assert_array_equal(prior['months'],VI_DATES[:36].strftime('%Y-%m').to_numpy())
    v = np.vstack((prior['v'],np.load(b/f'vi_{c}.npz')['v']))
    n = down(np.isfinite(v).astype(float))
    raw = down(np.nan_to_num(v))/np.maximum(n,1e-12)
    raw[n < .5] = np.nan
    # Interpolate the two periods independently to avoid test-year leakage into calibration.
    grid = pd.DataFrame(raw,index=VI_DATES)
    pieces = []
    for until,period in [('2023-12-31',FIT),('2024-10-31',pd.date_range('2024-01-01','2024-09-30'))]:
        g = grid.loc[:until]
        expanded = g.reindex(g.index.union(period)).interpolate('time',limit_direction='both')
        pieces.append(expanded.loc[period].to_numpy())
    vi = np.vstack(pieces)
    assert np.isfinite(vi).all() and vi.min()>0 and vi.max()<=1
    return vi, np.isfinite(raw).sum(axis=1)


def matlab(b):
    records = []
    dates = pd.date_range(FIT[0],TEST[-1])
    ids = DAYS.get_indexer(dates)
    for s in sites(b).itertuples():
        c = s.cell
        a = np.load(source(b)/f'obs_{c}_private.npz')
        p = a['parent'][ids].astype(float)
        phi = float(a['phi'])
        y = np.load(b/f'mean_2024_{c}.npy')
        m = np.column_stack((p,p))
        m[-len(SPIN):,0] = y
        ok = np.isfinite(m)&(m>=0)&(m<=phi)
        # Supply a feasible state on excluded days so the legacy recursion can continue.
        sm = np.clip(pd.DataFrame(m).interpolate(limit_direction='both').to_numpy(),0,phi-1e-7)
        vi,support = daily_vi(b,c)
        assert len(vi)==len(dates) and np.isfinite(sm).all()
        savemat(b/f'coarse_{c}.mat',dict(sm=sm,phi=phi,n=len(FIT),cellid=c,
                vi=vi.reshape(-1,4,4).transpose(1,2,0),valid=ok,
                ymd=dates.strftime('%Y%m%d').astype(int).to_numpy()))
        true = a['flag'][ids[-122:]] == 1
        delta = abs(a['seconds'][ids[-122:]][true]/3600-int(clock(c)[:2])-.5)
        records.append(dict(site=s.site,role=s.role,min_supported_children_per_train_month=int(support[:36].min()),
                 valid_9km_months_training=support[:36].sum(),valid_9km_months_May_Sep=support[40:45].sum(),
                 total_9km_months_May_Sep=80,native_days=true.sum(),exact_time=(delta==0).sum(),
                 max_lag_hours=delta.max(),invalid_history=(~ok[:len(FIT),1]).sum(),
                 invalid_L4=(~ok[-122:,0]).sum(),invalid_PGMN=(~ok[-122:,1]).sum(),
                 usable=ok[-122:].all(1).sum()))
    output(records,'support')
    print(pd.DataFrame(records).to_string(index=False))


if __name__ == '__main__':
    b = Path(sys.argv[1])
    if 'test_only' in sys.argv:
        extract(b,(2024,))
    else:
        if 'vi' not in sys.argv:
            extract(b)
        if 'l4' not in sys.argv:
            matlab(b)
