"""Independent checks of timing, transfer splits, spatial support and map identities."""
import sys
from inventory import Path,pd,np,OUT,location
from evaluate import labels,read,publish
from reconstruct import KEYS,inputs,forward
from catalog import select,TX
from screen import DAYS


def verify(base):
    d=labels(base)
    records=[]
    stations=pd.read_csv(base/'subset'/'inventory_private.csv')
    for f in stations.itertuples():
        assert location(f.lon,f.lat)==(f.cell,f.pixel,f.tile)
    audit=pd.read_csv(OUT/'donors.csv')
    for a in audit.itertuples():
        assert a.site.rsplit(' ',1)[0] not in a.donors.split('+')
        if a.training=='old_networks':assert set(a.donors.split('+'))<={'TxSON','REMEDHUS'}
    for a in d.itertuples():
        c=a.cell
        g=inputs(base,c)
        items=select(base,c)
        z=np.load(base/f'obs_{c}_private.npz')
        stamps=pd.DatetimeIndex([pd.Timestamp(i['when']).tz_convert(None) for i in items])
        am=DAYS[g['ix']]+pd.to_timedelta(z['seconds'][g['ix']],unit='s')
        assert np.all(stamps[stamps.year<a.year]<am[0])
        idx=np.array([np.flatnonzero(stamps<t)[-1] for t in am])
        age=(am-stamps[idx])/pd.Timedelta(days=1)
        np.testing.assert_allclose(age,g['age'],atol=1.e-8)
        assert np.min(age)>0
        r=g['detail'].reshape(-1,4,9,4,9)
        assert np.abs(r.mean(axis=(2,4))).max()<1.e-12
        assert np.abs(g['detail'][age>6]).max()==0.
        if c==TX:continue
        m=dict(np.load(base/f'maps_{c}.npz'))
        p,y,v,meta=read(base,c)
        assert np.all(DAYS[m['ix']].year==2024)
        same=np.isfinite(y).sum(1)>=3
        keep=m['good']
        err=[]
        offset=dict(np.load(base/f'offset_maps_{c}.npz'))
        for pred in [m[k] for k in KEYS]+list(offset.values()):
            assert np.all(np.isnan(pred[~keep]))
            assert pred[keep].min()>=0 and pred[keep].max()<=g['phi']
            err.append(np.max(abs(pred[keep].mean(1)-m['m'][keep])))
        assert max(err)<1.e-12
        # Non-anticipation of the time loop and the stored spatial map.
        ix=np.where(np.isin(g['ix'],m['ix']))[0]
        gain=pd.read_csv(OUT/'calibration.csv').slope.item()
        x=g['common']+gain*g['detail']
        x[96:]+=np.linspace(-.03,.03,1296)
        trial=forward(g,x)
        np.testing.assert_allclose(trial[ix[ix<96]],m['vv'][ix<96],atol=1.e-11,rtol=0,equal_nan=True)
        records.append(dict(site=a.site,role=a.role,parents_days=int(same.sum()),pixel_days=int(np.isfinite(y[same]).sum()),
                excluded_mean=int((~keep).sum()),min_age_days=float(g['age'][ix].min()),max_error=max(err)))
    frame=pd.DataFrame(records)
    a=frame[frame.role=='external']
    assert a.parents_days.sum()==1078 and a.pixel_days.sum()==5145 and a.excluded_mean.sum()==1
    cmp=pd.read_csv(OUT/'comparisons.csv')
    decomp=pd.read_csv(OUT/'decomposition.csv')
    for row in decomp[decomp.method=='vv'].itertuples():
        q=cmp[(cmp.group==row.group)&(cmp.scope==row.scope)&(cmp.subset==row.subset)&
              (cmp.model=='vv')&(cmp.reference=='common')]
        assert abs(q.skill.item()-row.stable_gain-row.varying_gain)<1.e-9
    hist=pd.read_csv(OUT/'history.csv')
    cross=pd.read_csv(OUT/'offset_transfer.csv')
    for row in hist.itertuples():
        q=cross[(cross.group==row.group)&(cross.scope==row.scope)]
        assert (q.pixel_days==row.pixel_days).all() and (q.ref_rmse==row.ref_rmse).all()
    publish(frame,'checks')
    print('Verified',len(a),'new parents, conservation, timing, donors, variance decompositions and paired support.')


if __name__=='__main__':verify(Path(sys.argv[1]))
