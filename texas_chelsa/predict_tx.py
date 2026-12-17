"""Generate all maps under a frozen soil-moisture model before station matching."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from tx_inputs import OUT, EVAL, RAIN_DATES, PARENT, TILE, X, Y, load_rain, PRODUCTS
from decay import storage, chosen, HORIZON
from models import model, fixed_contrasts, centered, constrain
from validate import geotiff

NEW=['S9',*PRODUCTS,'P1_lag2','P3_lag2']
PRIOR=['coarse','fine','fixed_rain']
METHODS=[*PRIOR,*NEW]


def archive(base):
    p=base.parent/'pilot_1km'/'TxSON'/PARENT
    raw=loadmat(p/'daily_1km.mat',simplify_cells=True)
    assert raw['land'].all() and np.isin(raw['source'],[1,2]).all()
    np.testing.assert_array_equal(raw['dates'],EVAL.strftime('%Y%m%d').astype(int).values)
    np.testing.assert_allclose([raw['x0'],raw['y0']],[X,Y],atol=.001,rtol=0)
    phi=loadmat(p/'coarse.mat',simplify_cells=True)['phi']
    return raw,phi


def response(rain,days,tau,beta,lag=1):
    ix=RAIN_DATES.get_indexer(days-pd.Timedelta(days=lag))
    cal=pd.date_range('2021-01-01','2021-12-31')
    ref=RAIN_DATES.get_indexer(cal-pd.Timedelta(days=lag))
    assert ref.min()>=HORIZON-1 and ref.max()<ix.min()
    # Evaluate a finite causal storage model for the labelled rain dates.
    a=centered(storage(rain,tau))
    return beta*(a[ix]-a[ref].mean(0))


def predict(base):
    raw,phi=archive(base)
    ref=base.parent/'spatial_transfer'
    fields=load_rain(base)
    y=raw['coarse'].astype(float)
    assert y.shape==(365,) and np.isfinite(y).all()
    m=model(ref,'NA',2022)
    tau,beta=chosen('NA',2022)
    f=np.load(ref/(PARENT+'_aux.npz'))['fixed'].reshape(-1,5)
    static=fixed_contrasts(f)@m['soil_elev']
    assert all(np.ptp(static[TILE==j])==0 for j in range(16))
    root=base/'maps'
    root.mkdir(exist_ok=True)
    reports=[]
    maps={}
    for key in NEW:
        lag=2 if key.endswith('lag2') else 1
        z=np.zeros((365,1296)) if key=='S9' else response(fields[key.removesuffix('_lag2')],EVAL,tau,beta,lag)
        departures=static+z
        a=constrain(departures,y,phi)+y[:,None]
        if key in ['S9','P3','P3_lag2','MRMS9']:
            assert max(np.ptp(a[:,TILE==j],axis=1).max() for j in range(16))<1.e-12
        maps[key]=a.reshape(365,36,36).astype('f4')
        err=np.max(np.abs(maps[key].mean((1,2),dtype=float)-y))
        assert err<5.e-8 and a.min()>=-1.e-9 and a.max()<=phi+1.e-9
        reports.append(dict(method=key,days=len(a),tau_days=tau,beta=beta,lag_days=lag,
            max_mean_error=err,minimum=a.min(),maximum=a.max(),phi=phi,
            projected_days=(abs(a-y[:,None]-departures).max(1)>1.e-9).sum()))
        geotiff(root/(key+'.tif'),dict(fine=maps[key].transpose(1,2,0),x0=X,y0=Y,
                                      source=raw['source']),EVAL)
    # Exact replay of both previously archived MRMS treatments on all 365 maps.
    prior=base.parent/'fine_recovery'/'maps'/PARENT/'maps.npz'
    with np.load(prior) as saved:
        for k,old in [('P2','S9_D'),('MRMS9','SD_9')]:
            np.testing.assert_array_equal(maps[k],saved[old])
    wet=fields['P2'][RAIN_DATES.get_indexer(EVAL-pd.Timedelta(days=1))].max(1)>=5
    np.savez_compressed(base/'soil_1km.npz',days=raw['dates'],sm=y,flag=raw['source'],wet=wet,**maps)
    pd.DataFrame(reports).to_csv(OUT/'conservation.csv',index=False,float_format='%.12g')
    print('Reproduced both earlier MRMS map stacks. Max mean error',max(a['max_mean_error'] for a in reports))


if __name__=='__main__':
    predict(Path(sys.argv[1]))
