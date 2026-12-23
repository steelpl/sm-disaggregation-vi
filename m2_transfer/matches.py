"""Compute spatial contrasts using exactly the same observed pixels in all runs."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from archive import DATES, OUT, save
from screen import summer
from model import MODELS

SCALES = {'local3':3,'local2':2,'parent':3}
METRICS = ('level','anomaly','earlier','earlier_common','change')
YEARS = (2023,2024)


def paired_obs(b,c):
    with np.load(b/f'obs_{c}_private.npz') as obs, np.load(b/f'states_{c}_private.npz') as sim:
        np.testing.assert_array_equal(obs['date'],DATES.strftime('%Y%m%d').astype(int))
        px, y, keep = obs['pixel'],obs['y'].copy(),sim['keep']
        y[~keep] = np.nan
        x = np.stack([np.broadcast_to(sim['target'][:,None],y.shape)]+
                     [sim[key][:,px] for key in MODELS[1:]],axis=2)
    return y,x,px,keep


def reference(y,x,keep,ix,paired):
    ref = ix[keep[ix]]
    mask = np.isfinite(y[ref])
    n = mask.sum(0)
    p = x[ref,:,0]
    base = p[:,0].mean()
    measured = np.nansum(y[ref]-p,0)/np.maximum(n,1)+base
    measured[n<60] = np.nan
    if paired:
        departures = (x[ref]-p[:,:,None])*mask[:,:,None]
        pred = departures.sum(0)/np.maximum(n[:,None],1)+base
    else:
        pred = x[ref].mean(0)
    return measured,pred


def frames(b,c):
    y,x,px,keep = paired_obs(b,c)
    for year in YEARS:
        ix = DATES.get_indexer(summer(year))
        for metric in METRICS:
            if metric=='level':
                v,w = y[ix],x[ix]
            elif metric=='change':
                v,w = y[ix]-y[ix-1],x[ix]-x[ix-1]
            else:
                begin = 2022 if metric.startswith('earlier') else year-1
                ref = np.concatenate([DATES.get_indexer(summer(a)) for a in range(begin,year)])
                a,d = reference(y,x,keep,ref,metric=='earlier')
                v,w = y[ix]-a,x[ix]-d
            t,j = np.where(np.isfinite(v))
            frame = pd.DataFrame(dict(day=t,station=j,pixel=px[j],observed=v[t,j]))
            frame[MODELS] = w[t,j]
            yield year,metric,frame


def split(data):
    # Exact time-mean vs varying components of the spatial residual.
    n = data.groupby('day').pixel.transform('size')
    cols = ['observed']+MODELS
    z = data[cols]-data.groupby('day')[cols].transform('mean')
    error = z[MODELS].sub(z.observed,axis=0)
    w = 1/n
    fixed = error.mul(w,axis=0).groupby(data.pixel).transform('sum').div(
        w.groupby(data.pixel).transform('sum'),axis=0)
    total = error.pow(2).groupby(data.day).mean()
    bias = fixed.pow(2).groupby(data.day).mean()
    spread = (error-fixed).pow(2).groupby(data.day).mean()
    np.testing.assert_allclose(total.mean(),bias.mean()+spread.mean(),atol=1.e-13,rtol=0)
    np.testing.assert_allclose(total.uniform,z.observed.pow(2).groupby(data.day).mean(),
                               atol=1.e-13,rtol=0)
    return total,bias.mean(),spread.mean()


def main(b):
    support, units, losses = [],[],[]
    for g in pd.read_csv(OUT/'depth.csv').itertuples():
        if g.status not in ('complete','supplement'):
            continue
        for year,metric,frame in frames(b,g.cell):
            cols = ['observed']+MODELS
            px = frame.groupby(['day','pixel'],as_index=False)[cols].mean()
            px['tile'] = px.pixel//36//9*4+px.pixel%36//9
            for scale,minimum in SCALES.items():
                sets = [(0,px)] if scale=='parent' else list(px.groupby('tile'))
                tag = dict(network=g.network,cell=g.cell,map_set=g.status,year=year,metric=metric,
                           scale=scale)
                kept, longest = 0,0
                for tile,v in sets:
                    data = v[v.groupby('day').pixel.transform('size')>=minimum].copy()
                    n = data.day.nunique()
                    longest = max(longest,n)
                    if n<60:
                        continue
                    kept += 1
                    daily,bias,var = split(data)
                    if scale!='parent' and metric!='earlier':
                        # Paired-date secondary references can differ by station.
                        np.testing.assert_allclose(daily.m9,daily.uniform,rtol=0,atol=1.e-13)
                    used = frame.merge(data[['day','pixel']],on=['day','pixel'],validate='many_to_one')
                    label = dict(**tag,unit=kept,days=n,pixel_days=len(data),pixels=data.pixel.nunique(),
                                 stations=used.station.nunique(),station_days=len(used))
                    unit = dict(**label,**daily.mean().to_dict())
                    if metric=='level':
                        for k in MODELS:
                            unit[k+'_mean'] = bias[k]
                            unit[k+'_vary'] = var[k]
                    units.append(unit)
                    losses.append(daily.reset_index().assign(id=len(units)-1))
                support.append(dict(**tag,qualifying=kept,max_days=longest))
    a = pd.DataFrame(units)
    pd.concat(losses).to_csv(b/'daily_private.csv.gz',index=False)
    a.to_csv(b/'units_private.csv',index=False)
    save('support',support)
    print(a.groupby(['metric','scale']).size())
    print('Computed',len(a),'unit-summers',flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
