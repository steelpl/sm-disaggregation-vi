"""Post-hoc diagnostics only. No station-based adjustment enters the maps."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from score import calendar, COLS
from decay import storage, chosen, OUT
from models import centered

COMPS=[('SD','SD_no_cover'),('SD_no_cover','S9_D'),('SD','S9_D'),
       ('S9_D','SD_9'),('S9_D','soil_elev'),('SD_ndvi','SD'),('D','coarse')]


def contrasts(p,cols,change):
    if change:
        q=p.sort_values(['parent','station','date']).copy()
        g=q.groupby(['parent','station','i','j'])
        ok=g.date.diff()==pd.Timedelta(days=1)
        q[cols]=g[cols].diff()
        p=q[ok].copy()
    by=['parent','date','tile']
    a=p.groupby(by+['i','j'],as_index=False)[cols].mean()
    a=a[a.groupby(by)['observed'].transform('size')>=2].copy()
    a[cols]=a[cols]-a.groupby(by)[cols].transform('mean')
    return a


def components(p):
    rows=[]
    for change,scale in [(False,'within9'),(True,'change9')]:
        c=contrasts(p,COLS,change)
        for key,ref in COMPS:
            x=c[key]-c[ref]
            y=c.observed-c[ref]
            q=c[['parent','date','tile']].copy()
            q['x2']=x*x
            q['y2']=y*y
            q['xy']=x*y
            daily=q.groupby(['parent','date','tile']).mean().groupby(['parent','date']).mean()
            agg=daily.groupby('parent').mean()
            agg.loc['all_parents']=agg.mean()
            for name,(xx,yy,xy) in agg.iterrows():
                pred=xx/yy
                aligned=2*xy/yy
                # Oracle bounds evaluate the archived map increment, with no new fitting or export.
                if pred>1.e-10:
                    oracle=np.clip(xy/xx,0.,1.)
                    ceiling=oracle*aligned-oracle**2*pred
                else:
                    oracle=ceiling=np.nan
                rows.append(dict(scale=scale,parent=name,method=key,reference=ref,
                        pred_rms=np.sqrt(xx),residual_rms=np.sqrt(yy),
                        alignment=aligned,power=pred,gain=aligned-pred,
                        oracle_factor=oracle,oracle_gain=ceiling))
    out=pd.DataFrame(rows)
    check=pd.read_csv(OUT/'paired.csv')
    check=check[check.subset=='all'].merge(out,on=['scale','parent','method','reference'])
    assert len(check)>=32
    np.testing.assert_allclose(check.skill,check.gain,atol=2.e-8)
    out.to_csv(OUT/'decomposition.csv',index=False,float_format='%.10g')
    print(out[out.parent=='all_parents'].round(6).to_string(index=False))


def timing(base,p):
    # The prior-year mean is constant in time and cancels under differencing.
    # Compare only first differences. No fresh amplitude or climatology fit.
    g=p[p.parent=='r101c218'].copy()
    offsets=(pd.to_datetime(g.target_utc)-g.date).dt.total_seconds()/3600
    assert set(offsets.unique())=={12.,13.5} and offsets.min()>11
    tau,beta=chosen('NA',2022)
    for filename,hour in [('mrms',0),('mrms11',11)]:
        a=np.load(base/(filename+'.npz'))
        end=pd.to_datetime(a['end'].astype(str),format='%Y%m%d')
        if 'hour' in a:
            assert (a['hour']==hour).all()
        assert (end==pd.date_range(end[0],end[-1])).all()
        t=end.get_indexer(g.date)
        assert t.min()>=30
        p0=a['rain'].astype(float)
        assert np.isfinite(p0).all() and p0.min()>=0
        x=beta*centered(storage(p0.reshape(len(end),-1),tau))
        g['end'+str(hour)]=x[t,g.i.to_numpy()*36+g.j.to_numpy()]
    c=contrasts(g,['observed','coarse','D','end0','end11'],True)
    np.testing.assert_allclose(c.D,c.end0,rtol=0,atol=8.e-8)
    cols=['coarse','end0','end11']
    c[cols]=c[cols].sub(c.observed,axis=0)**2
    d=c.groupby(['date','tile'])[cols].mean().groupby('date').mean()
    rows=[]
    w=calendar()[2022][:,d.index.day_of_year.to_numpy()-1]
    for key,ref in [('end0','coarse'),('end11','coarse'),('end11','end0')]:
        skill=1-(w@d[key].values)/(w@d[ref].values)
        lo,hi=np.percentile(skill[1:],[2.5,97.5])
        rows.append(dict(parent='r101c218',scale='change9',days=len(d),method=key,reference=ref,
                         rmse=np.sqrt(d[key].mean()),skill=skill[0],lo=lo,hi=hi))
    s=pd.DataFrame(rows)
    s.to_csv(OUT/'timing.csv',index=False,float_format='%.10g')
    print(s.to_string(index=False))


if __name__=='__main__':
    base=Path(sys.argv[1])
    p=pd.read_csv(base/'ismn_private.csv.gz',parse_dates=['date'])
    components(p)
    if '--timing' in sys.argv:
        timing(base,p)
