"""Paired ISMN analysis with spatial and station time-series metrics."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from predict_tx import METHODS, PRIOR, NEW
from tx_inputs import HERE, PARENT, OUT, EVAL
from metrics_tx import gain
import validate as old

TESTS=[('P1','P3'),('P1','P0'),('P1','P2'),('P1','S9'),('P1','MSWEP_center'),
       ('P2','P0'),('P2','MRMS9'),('P2','S9'),('P0','S9'),('P3','S9'),('P3','P0'),
       ('P1_lag2','P3_lag2'),('P1_lag2','P1'),('P0','MSWEP_center')]


def match(base):
    a=np.load(base/'soil_1km.npz')
    g=pd.read_csv(base.parent/'fine_recovery'/'ismn_private.csv.gz',parse_dates=['date'])
    g=g[(g.parent==PARENT)&(g.network=='TxSON')].copy()
    assert len(g)==9599 and g.station.nunique()==36
    assert not g.duplicated(['date','station']).any()
    assert len(g[['i','j']].drop_duplicates())==32 and g.date.nunique()==311
    t=EVAL.get_indexer(g.date)
    assert (t>=0).all() and (a['flag'][t]==g.flag).all() and (a['wet'][t]==g.wet).all()
    np.testing.assert_allclose(a['sm'][t],g.coarse,rtol=0,atol=1.e-12)
    for k in NEW:
        g[k]=a[k][t,g.i.to_numpy(),g.j.to_numpy()].astype(float)
    np.testing.assert_allclose(g.P2,g.S9_D,atol=1.e-12,rtol=0)
    np.testing.assert_allclose(g.MRMS9,g.SD_9,atol=1.e-12,rtol=0)
    cols=['network','station','parent','i','j','tile','date','flag','wet','nearest_days','observed',*METHODS]
    assert np.isfinite(g[['observed',*METHODS]].values).all()
    g[cols].to_csv(base/'matches_private.csv.gz',index=False)
    return g[cols].copy()


def errors(g,scale):
    cols=['observed',*METHODS]
    if scale=='change9':
        q=g.sort_values(['station','date']).copy()
        by=q.groupby(['station','i','j'])
        use=by.date.diff()==pd.Timedelta(days=1)
        q[cols]=by[cols].diff()
        g=q.loc[use].copy()
    keys=['date','flag','wet']
    pixels=g.groupby(keys+['tile','i','j'],as_index=False)[cols].mean()
    group=keys if scale=='parent36' else keys+['tile']
    min_n=3 if scale=='parent36' else 2
    p=pixels[pixels.groupby(group)['observed'].transform('size')>=min_n].copy()
    y=p[cols]-p.groupby(group)[cols].transform('mean')
    p[list(METHODS)]=y[list(METHODS)].sub(y.observed,axis=0)**2
    mse=p.groupby(group,as_index=False)[list(METHODS)].mean()
    d=mse.groupby(keys,as_index=False)[list(METHODS)].mean()
    d['areas']=mse.groupby(keys).size().to_numpy()
    d['scale']=scale
    return d,mse


def temporal(base,g):
    old.METHODS=tuple(METHODS)
    stations=old.temporal(g)
    stations.to_csv(base/'temporal_private.csv.gz',index=False)
    rows=[]
    for s in ['all','SMAP','PGMN']:
        a=stations[stations.subset==s].set_index(['method','station']).sort_index()
        for k,ref in [(k,'coarse') for k in METHODS]+TESTS:
            x,y=a.loc[k],a.loc[ref]
            assert x.n.equals(y.n)
            du=x.ubrmse-y.ubrmse
            dr=x.r-y.r
            rows.append(dict(subset=s,method=k,reference=ref,stations=len(x),pairs=x.n.sum(),
                   median_ubrmse=x.ubrmse.median(),median_rmse=x.rmse.median(),median_r=x.r.median(),
                   median_bias=x.bias.median(),median_delta_ubrmse=du.median(),better_ubrmse=(du< -1.e-8).sum(),
                   median_delta_r=dr.median(),better_r=(dr>1.e-8).sum()))
    summary=pd.DataFrame(rows)
    summary.to_csv(OUT/'soil_temporal.csv',index=False,float_format='%.10g')
    print(summary[(summary.subset=='all')&(summary.reference=='coarse')][
          ['method','median_ubrmse','median_rmse','median_r','better_ubrmse']].round(6).to_string(index=False))


def evaluate(base):
    g=match(base)
    rows,days,omit=[],[],[]
    prev=pd.read_csv(HERE.parent/'fine_recovery/results/spatial.csv')
    for scale in ('parent36','within9','change9'):
        day,tiles=errors(g,scale)
        days.append(day)
        if scale=='within9':
            tiles.to_csv(base/'tile_scores_private.csv.gz',index=False)
            assert tiles.tile.nunique()==4 and len(tiles)==1232
            for j,t in enumerate(sorted(tiles.tile.unique()),1):
                m=tiles[tiles.tile!=t].groupby('date')[list(METHODS)].mean().mean()
                for k,ref in [('P1','P3'),('P1','P0'),('P2','MRMS9')]:
                    omit.append(dict(omitted_area=j,method=k,reference=ref,skill=1-m[k]/m[ref]))
        for subset,sel in [('all',day.flag>0),('SMAP',day.flag==1),('PGMN',day.flag==2),
                           ('wet',day.wet),('other',~day.wet)]:
            q=day[sel]
            idx=q.date.dt.day_of_year.to_numpy()-1
            for k,ref in [(k,'coarse') for k in METHODS]+TESTS:
                vals=gain(q[k],q[ref],idx)
                rows.append(dict(scale=scale,subset=subset,method=k,reference=ref,days=len(q),
                         area_days=q.areas.sum(),rmse=np.sqrt(q[k].mean()),
                         reference_rmse=np.sqrt(q[ref].mean()),**vals))
                if ref=='coarse' and k in ['P2','MRMS9',*PRIOR]:
                    key={'P2':'S9_D','MRMS9':'SD_9'}.get(k,k)
                    test=prev[(prev.parent==PARENT)&(prev.scale==scale)&(prev.subset==subset)&(prev.method==key)]
                    assert len(test)==1
                    z=test.iloc[0]
                    np.testing.assert_allclose([len(q),q.areas.sum(),np.sqrt(q[k].mean()),vals['skill'],vals['lo'],vals['hi']],
                       [z.days,z.group_days,z.rmse,z.skill,z.lo,z.hi],atol=2.e-8,rtol=1.e-7)
    pd.concat(days).to_csv(base/'soil_daily_private.csv.gz',index=False)
    pd.DataFrame(omit).to_csv(OUT/'soil_omissions.csv',index=False,float_format='%.10g')
    s=pd.DataFrame(rows)
    s[s.reference=='coarse'].to_csv(OUT/'soil_spatial.csv',index=False,float_format='%.10g')
    s[s.reference!='coarse'].to_csv(OUT/'soil_paired.csv',index=False,float_format='%.10g')
    print(s[(s.subset=='all')&(s.reference=='coarse')].pivot(index='method',columns='scale',values='skill').round(6))
    print(s[(s.subset=='all')&(s.method=='P1')&(s.reference.isin(['P0','P3']))].round(6).to_string(index=False))
    temporal(base,g)
    print('Stage 2 complete. Previous benchmarks reproduced.')


if __name__=='__main__':
    evaluate(Path(sys.argv[1]))
