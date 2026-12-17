"""Paired ISMN audit at 36 and 9 km support. Public outputs are aggregates only."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from maps import OUT, HERE, PRIOR, NEW, METHODS
import validate as old

COMPARISONS=[(k,'coarse') for k in METHODS]+[
    ('SD','fixed_rain'),('SD','SD_9'),('SD','S'),('SD','SD_lags'),
    ('SD','S_D9'),('SD','S9_D'),('SD','SD_no_cover'),('SD','SD_lag30'),
    ('SD_ndvi','SD'),('D','D9'),('S9_D','fixed_rain'),('SD_soil','fixed_rain'),
    ('SD_no_cover','fixed_rain'),('SD_no_cover','S_no_cover'),
    ('SD','SD_MSWEP'),('MSWEP_decay','fixed_rain'),('S9_D','SD_9'),('SD_9','fixed_rain'),
    ('S9_D','MSWEP_decay'),('SD_no_cover','S9_D'),('SD_extra_day','SD'),
    ('SD_safe','SD'),('S9_safe','S9_D'),('S9_safe','SD_9_safe'),('S9_safe','fixed_rain')]
COLS=['observed',*METHODS]


def match(base):
    prev=base.parent/'spatial_transfer'
    original=pd.read_csv(prev/'fine_matches_private.csv.gz',parse_dates=['date'])
    results=[]
    rows=[]
    for name,g in original.groupby('parent'):
        a=np.load(base/'maps'/name/'maps.npz')
        dates=pd.to_datetime(a['ymd'].astype(str),format='%Y%m%d')
        t=dates.get_indexer(g.date)
        assert (t>=0).all() and (g.flag==a['flag'][t]).all()
        i,j=g.i.to_numpy(),g.j.to_numpy()
        g=g.copy()
        for k in NEW:
            g[k]=a[k][t,i,j].astype(float)
        g['wet']=a['rain_max'][t]>=5
        g['tile']=(i//9)*4+j//9
        v=np.load(base/(name+'_land.npz'))
        hours=(pd.to_datetime(g.target_utc)-g.date).dt.total_seconds()/3600
        rows.append(dict(parent=name,earliest_utc_hour=hours.min(),latest_utc_hour=hours.max(),
            pairs_before_07=(hours<7).sum(),stations=g.station.nunique(),pairs=len(g),
            unique_pixels=len(g.drop_duplicates(['i','j'])),soil_min_coverage=v['clay_coverage'][i,j].min(),
            max_water_fraction=v['cover'][i,j,-1].max(),min_date=g.date.min(),max_date=g.date.max()))
        results.append(g)
    p=pd.concat(results,ignore_index=True)
    assert len(p)==15604 and np.isfinite(p[COLS].values).all()
    assert not p.duplicated(['network','station','date']).any()
    p.to_csv(base/'ismn_private.csv.gz',index=False)
    pd.DataFrame(rows).to_csv(OUT/'support.csv',index=False,float_format='%.8g')
    return p


def daily(p,scale):
    # Use the very same stations on consecutive days to isolate changes.
    if scale=='change9':
        q=p.sort_values(['parent','station','date']).copy()
        group=q.groupby(['parent','station','i','j'])
        allowed=group.date.diff()==pd.Timedelta(days=1)
        q[COLS]=group[COLS].diff()
        p=q[allowed].copy()
    keys=['parent','date','flag','wet']
    pixels=p.groupby(keys+['tile','i','j'],as_index=False)[COLS].mean()
    by=keys+([] if scale=='parent36' else ['tile'])
    need=3 if scale=='parent36' else 2
    q=pixels[pixels.groupby(by)['observed'].transform('size')>=need].copy()
    c=q[COLS]-q.groupby(by)[COLS].transform('mean')
    err=c[list(METHODS)].sub(c.observed,axis=0)
    q[list(METHODS)]=err**2
    tiles=q.groupby(by,as_index=False)[list(METHODS)].mean()
    summary=tiles.groupby(keys,as_index=False)[list(METHODS)].mean()
    counts=tiles.groupby(keys).size().reset_index(name='groups')
    return summary.merge(counts,on=keys,validate='1:1'),tiles


def calendar():
    rng=np.random.default_rng(20261217)
    out={}
    for yr,n in [(2022,365),(2024,366)]:
        s=rng.integers(n,size=(5000,13))
        ix=((s[:,:,None]+np.arange(30))%n).reshape(5000,-1)[:,:n]
        w=np.zeros((5001,n))
        w[0,:]=1.
        np.add.at(w,(np.arange(1,5001)[:,None],ix),1.)
        out[yr]=w
    return out


def intervals(days,scale,w):
    output=[]
    for subset,flag in [('all',days.flag>0),('SMAP',days.flag==1),('PGMN',days.flag==2),
                        ('wet',days.wet),('other',~days.wet)]:
        stats={}
        support={}
        for name,g in days[flag].groupby('parent'):
            z=w[g.date.dt.year.iloc[0]][:,g.date.dt.day_of_year.to_numpy()-1]
            assert len(g)>=10 and not g.date.duplicated().any()
            denom=z.sum(1)
            with np.errstate(invalid='ignore'):
                stats[name]=(z@g[list(METHODS)].to_numpy())/denom[:,None]
            support[name]=(len(g),g.groups.sum())
        assert len(stats)==3
        stats['all_parents']=np.mean(list(stats.values()),axis=0)
        support['all_parents']=np.sum(list(support.values()),axis=0)
        for name,v in stats.items():
            for k,ref in COMPARISONS:
                val=v[:,METHODS.index(k)]
                gain=1-val/v[:,METHODS.index(ref)]
                ok=np.isfinite(gain[1:])
                assert ok.sum()>=4800
                lo,hi=np.percentile(gain[1:][ok],[2.5,97.5])
                n,groups=support[name]
                output.append(dict(scale=scale,parent=name,subset=subset,method=k,reference=ref,
                       days=n,group_days=groups,rmse=np.sqrt(val[0]),skill=gain[0],
                       lo=lo,hi=hi,draws=ok.sum()))
    return pd.DataFrame(output)


def omit(tiles):
    # Drop one entire 9 km group, keeping the parent weights fixed where possible.
    def estimates(t):
        return t.groupby(['parent','date'])[list(METHODS)].mean().groupby('parent').mean().mean()
    rows=[]
    for parent,g in tiles.groupby('parent'):
        for label,k in enumerate(sorted(g.tile.unique()),1):
            if g.tile.nunique()==1:continue
            h=tiles[~((tiles.parent==parent)&(tiles.tile==k))]
            totals=estimates(h)
            for key in ['SD','S','D','SD_no_cover','SD_9','fixed_rain','S9_D']:
                rows.append(dict(omitted_parent=parent,omitted_group=label,method=key,
                                 skill=1-totals[key]/totals.coarse))
    for parent in tiles.parent.unique():
        totals=estimates(tiles[tiles.parent!=parent])
        for key in ['SD','S','D','SD_no_cover','SD_9','fixed_rain','S9_D']:
            rows.append(dict(omitted_parent=parent,omitted_group='all',method=key,
                             skill=1-totals[key]/totals.coarse))
    pd.DataFrame(rows).to_csv(OUT/'omissions.csv',index=False,float_format='%.9g')


def reproduce(df):
    root=HERE.parent/'spatial_transfer/results'
    for scale,file,index,subset in [('parent36','ismn_summary',['subset','method'],'all_parents'),
                                     ('within9','within_9km',['parent','method'],'all')]:
        prev=pd.read_csv(root/(file+'.csv'))
        prev=prev[prev.method.isin(PRIOR)].set_index(index)
        g=df[(df.scale==scale)&(df.reference=='coarse')]
        g=g[g.parent==subset] if scale=='parent36' else g[g.subset==subset]
        cols=['days','rmse','skill']+(['lo','hi'] if scale=='parent36' else ['group_days'])
        np.testing.assert_allclose(g.set_index(index).loc[prev.index,cols],prev[cols],atol=1.e-8,rtol=1.e-7)


def temporal(base,pairs):
    old.METHODS=METHODS
    station=pd.concat([old.temporal(q) for _,q in pairs.groupby('network')],ignore_index=True)
    station.to_csv(base/'station_scores_private.csv.gz',index=False)
    scores=old.summarize(station)
    for i,r in scores.iterrows():
        q=station[(station.network==r.network)&(station.subset==r.subset)]
        a=q[q.method==r.method].set_index('station')
        ref=q[q.method=='coarse'].set_index('station')
        for k in ('ubrmse','rmse','r'):
            d=a[k]-ref[k]
            scores.at[i,'better_'+k]=((d>1.e-8) if k=='r' else (d< -1.e-8)).sum()
    scores.to_csv(OUT/'temporal.csv',index=False,float_format='%.10g')
    prev=pd.read_csv(HERE.parent/'spatial_transfer/results/ismn_temporal.csv')
    ix=['network','subset','method']
    ref=prev[prev.method.isin(PRIOR)].set_index(ix)
    cols=['pairs','stations','median_ubrmse','median_rmse','median_r']
    np.testing.assert_allclose(scores.set_index(ix).loc[ref.index,cols],ref[cols],atol=1.e-8)


def audit(base):
    pairs=match(base)
    w=calendar()
    rows=[]
    for scale in ('parent36','within9','change9'):
        d,t=daily(pairs,scale)
        d.to_csv(base/(scale+'_daily_private.csv.gz'),index=False)
        if scale=='within9':
            t.to_csv(base/'tile_days_private.csv.gz',index=False)
            omit(t)
        rows.append(intervals(d,scale,w))
    scores=pd.concat(rows,ignore_index=True)
    reproduce(scores)
    scores[scores.reference=='coarse'].to_csv(OUT/'spatial.csv',index=False,float_format='%.10g')
    scores[scores.reference!='coarse'].to_csv(OUT/'paired.csv',index=False,float_format='%.10g')
    view=scores[(scores.reference=='coarse')&(scores.subset=='all')]
    print(view[view.parent=='all_parents'].pivot(index='method',columns='scale',values='skill').round(6))
    print(view[view.scale=='within9'].pivot(index='method',columns='parent',values='skill').round(6))
    temporal(base,pairs)
    print('All controls reproduced')


if __name__=='__main__':
    audit(Path(sys.argv[1]))
