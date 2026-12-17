"""Lock the gridded estimates before opening the ISMN pairs. Output arrays stay private."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from decay import OUT, HERE, DATES, HORIZON, chosen, storage
from models import model, centered, fixed_contrasts, constrain, rain_features
from inputs import CELLS, corner
from validate import geotiff

PRIOR=('coarse','fine','single','soil_elev','fixed_rain')
NEW=('S','D','SD','SD_no_cover','SD_soil','SD_9','SD_lags','SD_lag30','SD_extra_day',
     'SD_ndvi','S9_D','S_D9','S_no_cover','D9','MSWEP_decay','SD_MSWEP','SD_safe','S9_safe','SD_9_safe')
METHODS=PRIOR+NEW


def pool9(x,tile):
    v=np.empty_like(x)
    for k in np.unique(tile):
        v[...,tile==k]=x[...,tile==k].mean(-1,keepdims=True)
    return v


def detail(x,tile):
    return x-pool9(x,tile)


def rain_data(base,name,dates,land):
    tx=name=='r101c218'
    src=np.load(base/('mrms.npz' if tx else f'pti_{name}.npz'))
    end=pd.to_datetime(src['end'].astype(str),format='%Y%m%d')
    p=src['rain'][:,land].astype(float)
    assert (end==pd.date_range(end[0],end[-1])).all()
    assert np.isfinite(p).all() and p.min()>=0
    ii=end.get_indexer(dates)
    ref=np.flatnonzero(end.year==dates[0].year-1)
    assert ii.min()>=HORIZON+30 and ref.min()>=HORIZON and len(ref)>=365 and ref.max()<ii.min()
    return p,ii,ref


def calc(base,network,rc):
    name='r%03dc%03d'%rc
    prev=base.parent/'spatial_transfer'
    reg,year=('NA',2022) if network=='TxSON' else ('EU',2023)
    folder=base.parent/'pilot_1km'/network/name
    p=loadmat(folder/'daily_1km.mat',simplify_cells=True)
    phi=loadmat(folder/'coarse.mat',simplify_cells=True)['phi']
    dates=pd.to_datetime(p['dates'].astype(str),format='%Y%m%d')
    np.testing.assert_allclose([p['x0'],p['y0']],corner(*rc),rtol=0,atol=.001)
    land=p['land'].astype(bool)
    parent=p['coarse'].astype(float)
    assert (p['source']>0).all() and np.isfinite(parent).all()
    i,j=np.nonzero(land)
    group=(i//9)*4+j//9
    assert len(np.unique(group))==16
    m=model(prev,reg,year)
    tau,beta=chosen(reg,year)
    old=np.load(prev/(name+'_aux.npz'))
    f=old['fixed'][land]
    anchor=fixed_contrasts(f)@m['soil_elev']
    assert abs(detail(anchor,group)).max()<1.e-9
    # The previous 9 km prediction anchors the large scales. Only finer contrasts enter.
    v=np.load(base/(name+'_land.npz'))
    x=np.column_stack([v['clay'][land],v['sand'][land],1-v['bdod'][land]/2.65,
                       f[:,3],v['elevation'][land],v['relief'][land],v['cover'][land]])
    assert x.shape[1]==len(m['static'])
    land_term=detail((x[:,6:]@m['static'][6:]),group)
    local=detail((x[:,:6]@m['static'][:6]),group)
    soil=detail((x[:,:5]@m['soil_elev']),group)
    S=anchor+local+land_term
    assert np.max(abs(pool9(S,group)-anchor))<1.e-9

    rain,ii,ref=rain_data(base,name,dates,land)
    def event(values):
        a=centered(storage(values,tau))
        return beta*(a-a[ref].mean(0))
    history=event(rain)
    D=history[ii]
    pooled_history=event(pool9(rain,group))
    D9=pooled_history[ii]
    # Additional safety window where the end hour of Spanish totals is uncertain.
    safe=ii-1 if network=='REMEDHUS' else ii
    assert abs(detail(D9,group)).max()<1.e-9
    # Align the old three lags to the end-dated new precipitation.
    l=rain_features(rain)[1:]
    lag=(l[ii]-l[ref].mean(0))@m['rain']
    ms=old['rain'][:,land].astype(float)
    ix=DATES.get_indexer(dates)
    assert ix.min()>=HORIZON
    w=centered(storage(ms,tau))
    prior=(DATES.year<year).sum()
    msd=beta*(w[ix-1]-w[HORIZON-1:prior-1].mean(0))
    vi=loadmat(folder/'vi.mat',simplify_cells=True)
    assert np.array_equal(vi['dates'][-len(dates):],p['dates'])
    hls_slope=pd.read_csv(HERE.parent/'spatial_transfer/results/fine_slope.csv').coefficient.iloc[0]
    hls=centered(vi['vi'][land][:,-len(dates):].T.astype(float))*hls_slope
    departures=dict(S=S,D=D,SD=S+D,SD_no_cover=anchor+local+D,SD_soil=anchor+soil+D,
                    SD_9=anchor+D9,SD_lags=S+lag,SD_lag30=S+history[ii-30],
                    SD_extra_day=S+history[ii-1],SD_ndvi=S+D+hls,S9_D=anchor+D,
                    S_D9=S+D9,S_no_cover=anchor+local,D9=D9,MSWEP_decay=anchor+msd,
                    SD_MSWEP=S+msd,SD_safe=S+history[safe],S9_safe=anchor+history[safe],
                    SD_9_safe=anchor+pooled_history[safe])
    assert tuple(departures)==NEW
    archive=base/'maps'/name
    archive.mkdir(exist_ok=True,parents=True)
    out={}
    checks=[]
    for k,a in departures.items():
        z=constrain(a,parent,phi)+parent[:,None]
        full=np.full((len(parent),36,36),np.nan,dtype='f4')
        full[:,land]=z
        err=abs(full[:,land].mean(1,dtype=float)-parent).max()
        assert err<5.e-8
        if k=='SD_9':
            assert np.max(abs(detail(z,group)))<1.e-9
        checks.append(dict(parent=name,method=k,days=len(parent),land_cells=land.sum(),
                           max_abs_error=err,minimum=z.min(),maximum=z.max(),phi=phi,
                           projected_days=(np.max(abs(z-parent[:,None]-a),axis=1)>1.e-9).sum(),
                           flat_fallback=(parent>=phi).sum()))
        out[k]=full
        if k in ('S','D','SD','SD_no_cover','SD_9','SD_ndvi','S9_D'):
            geotiff(archive/(k+'.tif'),dict(fine=full.transpose(1,2,0),source=p['source'],
                    x0=p['x0'],y0=p['y0']),dates)
    # The wet label follows the previous 5 mm control, defined before scoring.
    np.savez_compressed(archive/'maps.npz',ymd=p['dates'],flag=p['source'],rain_max=rain[ii].max(1),
                        rain_mean=rain[ii].mean(1),rain_sd=rain[ii].std(1),**out)
    areas=dict(parent=name,year=dates[0].year,land_cells=land.sum(),tau=tau,beta=beta,
               rain_mean_mm=rain[ii].mean(),rain_max_mm=rain[ii].max(),
               wet_days=(rain[ii].max(1)>=5).sum(),soil_low_coverage=(v['clay_coverage'][land]<.5).sum(),
               soil_filled=(v['clay_coverage'][land]==0).sum(),
               sigma_anchor=anchor.std(),sigma_local=local.std(),sigma_cover=land_term.std(),
               sigma_event=D.std(),sigma_event_detail=detail(D,group).std())
    print(areas,flush=True)
    return checks,areas


if __name__=='__main__':
    base=Path(sys.argv[1])
    checks,areas=[],[]
    for network,cells in reversed(list(CELLS.items())):
        for rc in cells:
            if len(sys.argv)>2 and network!=sys.argv[2]:continue
            log,area=calc(base,network,rc)
            checks.extend(log)
            areas.append(area)
    if len(areas)==3:
        pd.DataFrame(checks).to_csv(OUT/'conservation.csv',index=False,float_format='%.10g')
        pd.DataFrame(areas).to_csv(OUT/'inputs.csv',index=False,float_format='%.10g')
