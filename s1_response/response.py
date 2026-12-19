"""Fixed radar features from weather and pre-target summers, without ground observations."""
import sys
import rasterio as rio
from hourly import Path, np, pd, panel, OUT, DX

PIX = np.arange(1296)
TILE = PIX//324*4+(PIX%36)//9
BANDS = ['lift','loss_signed','retained','response']
SCENARIOS = {'primary':(5,48),'light':(3,48),'heavy':(10,48),'short':(5,24),'pixel':(5,48)}


def forcing(b,years):
    rain = {}
    for yr in years:
        with np.load(b/f'hourly_{yr}.npz') as z:
            assert np.isfinite(z['precip']).all()
            rain[yr] = (z['cells'],pd.DatetimeIndex(z['hours']),z['precip'].astype(float))
    return rain


def history(rain,cell,dates,cut=48):
    # Only hourly accumulations ending by the start of the overpass hour.
    recent, earlier, gap = [np.full((len(dates),16),np.nan) for _ in range(3)]
    for yr in dates.year.unique():
        cells,times,precip = rain[yr]
        j, = np.where(cells==cell)[0]
        ix = np.flatnonzero(dates.year==yr)
        end = times.get_indexer(dates[ix].floor('h'))+1
        assert end.min()>=144 and (times[end-1]<=dates[ix]).all()
        a = np.vstack([np.zeros(16),precip[:,j].cumsum(0)])
        recent[ix] = a[end]-a[end-cut]
        earlier[ix] = a[end-cut]-a[end-144]
        gap[ix[1:]] = a[end[1:]]-a[end[:-1]]
    return recent,earlier,gap


def phases(recent,early,threshold):
    wet = recent>=threshold-1.e-5
    mid = (recent<=1.00001)&(early>=threshold-1.e-5)
    dry = recent+early<=1.00001
    assert np.max(wet.astype(int)+mid+dry)<=1
    return np.stack([wet,mid,dry],axis=0)


def aggregate(x,labels,minimum=2):
    fields,counts = [],[]
    for f in labels:
        ok = f & np.isfinite(x)
        n = ok.sum(0)
        med = np.full(len(n),np.nan)
        keep = n>=minimum
        if keep.any():
            med[keep] = np.nanmedian(np.where(ok,x,np.nan)[:,keep],axis=0)
        fields.append(med)
        counts.append(n)
    return np.stack(fields),np.stack(counts)


def features(v):
    w,m,d = v
    return dict(lift=w-d,loss_signed=m-w,retained=m-d,response=(w+m)/2-d)


def transitions(dates,states,recent,gap):
    days = np.asarray((dates[1:]-dates[:-1])/pd.Timedelta(days=1))
    assert days.min()>1 and days.max()<400
    same = ((dates.year[:-1]==dates.year[1:]) & (days>=5)&(days<=13))[:,None]
    wet,_,dry = states
    up = same & dry[:-1] & wet[1:]
    isolated = up & ((gap[1:]-recent[1:])<=1.00001)
    decline = same & wet[:-1] & (gap[1:]<=1.00001)
    return np.stack([up,isolated,decline]),days


def export(b,c,year,data):
    r,k = divmod(int(c),1000)
    transform = rio.transform.from_origin((k-483)*DX,(204-r)*DX,DX/36,DX/36)
    with rio.open(b/'maps'/f'{c}_{year}.tif','w',driver='GTiff',width=36,height=36,
                  count=len(BANDS),dtype='float32',nodata=-9999.,compress='deflate',
                  predictor=3,crs='EPSG:6933',transform=transform) as out:
        for i,key in enumerate(BANDS,1):
            v = data[key].reshape(36,36)
            out.write(np.where(np.isfinite(v),v,-9999).astype('f4'),i)
        out.descriptions = tuple(BANDS)
        out.update_tags(unit='dB',first_summer=year-3,last_summer=year-1,
                        meaning='Rain-conditioned VV contrasts. Higher scores assumed wetter.')


def calculate(b,s,year,rain,fine):
    with np.load(b.parent/'s1_order'/'maps'/f'{s.cell}_{year}.npz') as z:
        dates,db,baseline = pd.DatetimeIndex(z['dates']),z['db'],z['score']
    assert dates.is_monotonic_increasing and dates.normalize().is_unique
    assert set(dates.year)==set(range(year-3,year))
    assert dates.month.isin([6,7,8,9]).all()
    recent,early,gap = history(rain,s.cell,dates)
    states = phases(recent,early,5)
    med,n = aggregate(db,states[:,:,TILE])
    out = dict(dates=dates.to_numpy(),recent=recent,early=early,gap=gap,states=states,levels=med,
               counts=n,vv=baseline,**features(med))
    pairs,days = transitions(dates,states,recent,gap)
    dx = np.diff(db,axis=0)
    changes,nt = aggregate(dx,pairs[:,:,TILE],1)
    rates,_ = aggregate(dx/days[:,None],pairs[2:3,:,TILE],1)
    out.update(step=changes[0],isolated=changes[1],dry_rate=rates[0],events=nt,qualify=pairs)
    if year==2024:
        for key,(threshold,cut) in SCENARIOS.items():
            if key=='primary':
                continue
            if key=='pixel':
                chunks = []
                for yr in sorted(dates.year.unique()):
                    cells,counts,arr = fine[yr]
                    j, = np.flatnonzero(cells==s.cell)
                    assert counts[j]==(dates.year==yr).sum()
                    chunks.append(arr[j,:counts[j]])
                f = np.concatenate(chunks)
                z = phases(f[:,:,0],f[:,:,1],threshold)
            else:
                a,u,_ = history(rain,s.cell,dates,cut)
                z = phases(a,u,threshold)[:,:,TILE]
            v,_ = aggregate(db,z)
            out[key] = features(v)['response']
        out['three_passes'] = np.where(n.min(0)>=3,out['response'],np.nan)
    export(b,s.cell,year,out)
    np.savez_compressed(b/'maps'/f'{s.cell}_{year}.npz',**out)
    return dict(site=s.site,group=s.role,network=s.network,target=year,passes=len(db),
                first=dates[0].strftime('%Y-%m-%d'),last=dates[-1].strftime('%Y-%m-%d'),
                supported_pixels=np.isfinite(out['response']).sum(),valid_vv=np.isfinite(baseline).sum(),
                tiles_with_wet=(states[0].sum(0)>=2).sum(),tiles_with_mid=(states[1].sum(0)>=2).sum(),
                tiles_with_dry=(states[2].sum(0)>=2).sum())


def main(b):
    rain = forcing(b,range(2019,2024))
    (b/'maps').mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    fine = {}
    for yr in range(2021,2024):
        with np.load(b/f'fine_{yr}.npz') as f:
            fine[yr] = f['cells'],f['counts'],f['values']
    rows = []
    for s in panel(b).itertuples():
        for yr in range(2022,s.year+1):
            rows.append(calculate(b,s,yr,rain,fine))
    z = pd.DataFrame(rows)
    z.to_csv(OUT/'coverage.csv',index=False)
    print(z.groupby('target').agg({'site':'size','passes':'sum','supported_pixels':'sum'}))


if __name__=='__main__':
    main(Path(sys.argv[1]))
