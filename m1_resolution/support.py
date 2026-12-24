"""Can two disjoint location samples see the same nested soil moisture contrast?"""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from maps import DAYS, TEXAS, block, fields, save
from inference import draws

BANDS = {'1':(3,1,0), '3':(9,3,1), '9':(36,9,3), '3_coords':(9,3,0)}
REFERENCE = ['same','random','xy','power','time_xy','time_power','gap2','pooled2']
ERRORS = ['prior','live','prior_pool','live_pool','prior_hit','live_hit']


def candidates(px, band):
    """Return all nested child pairs and all admissible pairs of locations per child."""
    outer,fine,inner = BANDS[band]
    parent,child = block(px,outer),block(px,fine)
    units = block(px,inner) if inner else np.arange(len(px))
    for group in np.unique(parent):
        subsets = {}
        for j in np.unique(child[parent==group]):
            pairs = [(i,k) for i,k in combinations(np.flatnonzero(child==j),2) if units[i]!=units[k]]
            if pairs:
                subsets[j] = np.asarray(pairs)
        for i,j in combinations(subsets,2):
            yield group,i,j,subsets[i],subsets[j]


def select(valid,left,right):
    # All membership choices depend only on geometry and coincident data availability.
    a = valid[left].all(axis=1).astype(np.int16)
    b = valid[right].all(axis=1).astype(np.int16)
    overlap = a@b.T
    i,j = np.unravel_index(overlap.argmax(),overlap.shape)
    positions = np.r_[left[i],right[j]]
    days = valid[positions].all(0)
    assert len(set(positions))==4 and days.sum()==overlap[i,j]
    return positions,days


def moments(v):
    """Use both matchings of two positions on each side. Ties have half weight."""
    a = v[0]-v[[2,3]]
    b = v[1]-v[[3,2]]
    u,w = a-a.mean(1,keepdims=True),b-b.mean(1,keepdims=True)
    sa,sb = np.sign(a),np.sign(b)
    return dict(same=(1+(sa*sb).mean())/2,random=(1+sa.mean(1)@sb.mean(1)/2)/2,
                xy=(a*b).mean(),power=((a*a+b*b)/2).mean(),time_xy=(u*w).mean(),
                time_power=((u*u+w*w)/2).mean(),gap2=((a-b)**2).mean(),
                pooled2=(((a+b)/2)**2).mean())


def model_errors(v,old,live):
    y = v[[0,0,1,1]]-v[[2,3,2,3]]
    out = {}
    for label,x in [('prior',old),('live',live)]:
        out[label] = ((y-x)**2).mean()
        out[label+'_pool'] = ((y.mean(0)-x)**2).mean()
        out[label+'_hit'] = (1+np.sign(y*x).mean())/2
        for i,e in enumerate(((y-x)**2).mean(1)):
            out[label+str(i)] = e
    np.testing.assert_allclose(out['prior']-out['live'],out['prior_pool']-out['live_pool'],atol=1e-15)
    return out


def collect(data,meta,px,year,v,band,model=None):
    for group,i,j,left,right in candidates(px,band):
        p,days = select(np.isfinite(v),left,right)
        row = dict(**meta,year=year,band=band,group=group,i=i,j=j,days=days.sum(),
                   **{f'index{k}':s for k,s in enumerate(p)})
        if days.sum()>=60:
            z = v[p][:,days]
            row.update(moments(z))
            if model is not None:
                old,live = model
                x = live[days,i]-live[days,j]
                assert np.isfinite(x).all()
                row.update(model_errors(z,old[i]-old[j],x))
        data.append(row)


def location_study(root,known,used):
    base = root/'scale_support'
    cat = pd.read_csv(root/'physical_order'/'catalog_private.csv',dtype={'station':str})
    t = cat[cat.bottom.between(.049,.051)&cat.top.between(0,.051)]
    pts = t.drop_duplicates(['network','lat','lon'])
    print('ISMN files, locations, networks and parents:',len(t),len(pts),pts.network.nunique(),pts.cell.nunique())
    rows = []
    for (net,c),g in pts.groupby(['network','cell']):
        if len(g)<4:
            continue
        px = g.pixel.to_numpy()
        if not any(next(candidates(px,band),None) for band in BANDS):
            continue
        with np.load(base/'parents'/f'{net}_{c}.npz') as f:
            points,px,y = f['points'],f['px'],f['v']
        assert np.all(np.diff(points)>0) and len(g)==len(points)
        np.testing.assert_array_equal(sorted(g.pixel),sorted(px))
        assert y.shape[:2]==(len(px),11)
        tag = dict(network=net,cell=c,m1=c in known,previous=c in used)
        for year,v in enumerate(y.transpose(1,0,2),2015):
            for band in BANDS:
                collect(rows,tag,px,year,v,band)
    return pd.DataFrame(rows)


def common(rows,stations,positions,prior,current):
    # Exploratory comparison on the union of the three sets of sampled pixels.
    eligible = [r for r in rows if r['days']>=60]
    if len({r['band'] for r in eligible})!=3:
        return []
    px = np.unique(positions)
    chosen = set()
    for r in eligible:
        ids = positions if r['band']=='1' else px
        chosen.update(ids[r[f'index{k}']] for k in range(4))
    use = np.isin(positions,sorted(chosen))
    daily = stations.iloc[:,use].dropna()
    if len(daily)<60:
        return []
    obs = daily.T.groupby(positions[use]).mean().T
    days = stations.index.get_indexer(daily.index)
    def error(x):
        residual = x-obs.to_numpy()
        return residual.var(1).mean()
    uniform = error(0.)
    out = []
    for k in [9,3,1]:
        j = block(obs.columns.to_numpy(),k)
        fixed = error(prior[k][:,j])
        live = error(current[k][days][:,j])
        out.append(dict(cell=rows[0]['cell'],year=rows[0]['year'],km=k,days=len(days),
                        stations=daily.shape[1],pixels=len(chosen),uniform_rmse=np.sqrt(uniform),
                        prior_rmse=np.sqrt(fixed),daily_rmse=np.sqrt(live),
                        fixed_skill=1-fixed/uniform,daily_skill=1-live/uniform,daily_vs_prior=1-live/fixed))
    return out


def model_study(root,known):
    archive = root/'m2_transfer'
    inv = pd.read_csv(archive/'inventory_private.csv',dtype={'station':str})
    data,matched = [],[]
    for c in sorted(known):
        if c==TEXAS:
            tx = root/'texas_m1'
            with np.load(tx/'fields11_private.npz') as f:
                dates = pd.DatetimeIndex(pd.to_datetime(f['date']))
                maps = f['m1']
                valid = np.ones(len(dates),bool)
            z = pd.read_csv(tx/'match_11_level_private.csv.gz',parse_dates=['date'])
            stations = z.pivot(index='date',columns='station',values='observed').reindex(dates)
            loc = pd.read_csv(root/'scale_support'/'files_private.csv',dtype={'station':str})
            loc = loc[loc.cell==TEXAS].copy()
            loc['station'] = loc.station.str.replace('-','_',regex=False)
            px0 = z.groupby('station').px.first().loc[stations.columns].to_numpy()
            assert z.groupby('station').px.nunique().max()==1
            net = 'TxSON'
        else:
            dates = DAYS
            with np.load(archive/f'states_{c}_private.npz') as f:
                maps,valid = f['m1'],f['keep']
            with np.load(archive/f'obs_{c}_private.npz') as f:
                np.testing.assert_array_equal(f['date'],dates.strftime('%Y%m%d').astype(int))
                stations = pd.DataFrame(f['y'],index=dates,columns=f['station'].astype(str))
                px0 = f['pixel']
            loc = inv[inv.cell==c]
            net = loc.network.unique().item()
        # The additional 1 km check needs distinct coordinates within the same pixel.
        coords = loc[['station','lat','lon','pixel']].drop_duplicates().set_index('station')
        assert coords.index.is_unique
        coords = coords.loc[stations.columns]
        np.testing.assert_array_equal(coords.pixel,px0)
        assert stations.columns.is_unique and not coords.duplicated(['lat','lon']).any()
        stations.loc[~valid,:] = np.nan
        obs = stations.T.groupby(px0).mean().T
        px = obs.columns.to_numpy()
        for year in ([2022] if c==TEXAS else [2023,2024]):
            season = dates.month.isin([6,7,8,9])
            test = season&(dates.year==year)
            past = season&(dates.year==year-1)&valid
            assert test.sum()==122 and past.sum()>=60
            prior = fields(maps[past].mean(0,keepdims=True))
            current = fields(maps[test])
            start = len(data)
            for band in ['1','3','9']:
                k = int(band)
                source,positions = (stations,px0) if k==1 else (obs,px)
                collect(data,dict(cell=c,network=net),positions,year,source.loc[test].to_numpy().T,
                        band,(prior[k][0],current[k]))
            matched.extend(common(data[start:],stations.loc[test],px0,prior,current))
    save('split_common',matched)
    return pd.DataFrame(data)


def ratio(num,den):
    return num/den if den>1e-20 else np.nan


def summarize(t,model):
    names = REFERENCE + (ERRORS+[v+str(i) for v in ('prior','live') for i in range(4)] if model else [])
    u = t.groupby(['cell','year','group'])[names].mean()
    u = u.groupby(level=[0,1]).mean().groupby(level=0).mean()
    z = u.mean()
    n = len(u)
    timing = u.same-u.random
    bounds = np.quantile(draws(n)@timing.to_numpy(),[.025,.975]) if n>=6 else [np.nan]*2
    res = dict(parents=n,pair_summers=len(t),pair_days=t.days.sum(),same=z.same,random=z.random,
               extra=timing.mean(),lo=bounds[0],hi=bounds[1],agreement=ratio(z.xy,z.power),
               varying=ratio(z.time_xy,z.time_power),rms_gap=np.sqrt(z.gap2),rms_pooled=np.sqrt(z.pooled2))
    if model:
        res.update(prior_skill=1-ratio(z.prior,z.power),daily_skill=1-ratio(z.live,z.power),
                   daily_vs_prior=1-ratio(z.live,z.prior),pooled_prior=1-ratio(z.prior_pool,z.pooled2),
                   pooled_daily=1-ratio(z.live_pool,z.pooled2),prior_hit=z.prior_hit,daily_hit=z.live_hit,
                   **{f'gain_view{i}':1-ratio(z[f'live{i}'],z[f'prior{i}']) for i in range(4)})
    return res


def results(t,model):
    rows,sites = [],[]
    for band,x in t.groupby('band'):
        if model:
            groups = {'texas':x.cell==TEXAS,'transfer':x.cell!=TEXAS}
        else:
            groups = {'all':x.year>0,'outside_m1':~x.m1,'new':~x.m1&~x.previous,
                      'summer_2025':x.year==2025,'outside_m1_2025':~x.m1&(x.year==2025)}
        for key,mask in groups.items():
            raw = x[mask]
            q = raw[raw.days>=60]
            row = dict(band=band,sample=key,geometry=raw.cell.nunique(),parents=0,pair_summers=0,pair_days=0)
            if len(q):
                row.update(summarize(q,model))
            rows.append(row)
        for (c,net),g in x.groupby(['cell','network']):
            q = g[g.days>=60]
            r = dict(band=band,network=net,cell=c,peak_days=g.days.max(),pair_summers=0,pair_days=0)
            if not model:
                r.update(m1=g.m1.iloc[0],previous=g.previous.iloc[0])
            if len(q):
                r.update(first=q.year.min(),last=q.year.max(),**summarize(q,model))
            sites.append(r)
    prefix = 'split_model' if model else 'split_reference'
    save(prefix,rows)
    save(prefix+'_sites',sites)
    print(pd.DataFrame(rows).round(5).to_string(index=False))


def main(root):
    known = set(pd.read_csv(root/'m2_transfer'/'inventory_private.csv').cell)|{TEXAS}
    assert len(known)==24
    panels = ['simple_offsets/panel','s1_holdout/sites','physical_order/test','scale_support/main',
              'independent_recovery/support']
    used = set().union(*(set(pd.read_csv(root/(p+'_private.csv')).cell) for p in panels))
    for model,df in [(False,location_study(root,known,used)),(True,model_study(root,known))]:
        assert not df.duplicated(['network','cell','band','year','group','i','j']).any()
        q = df[df.days>=60]
        np.testing.assert_allclose(q.gap2,2*(q.power-q.xy),atol=1e-14)
        np.testing.assert_allclose(q.pooled2,(q.power+q.xy)/2,atol=1e-14)
        results(df,model)


if __name__=='__main__':
    main(Path(sys.argv[1]))
