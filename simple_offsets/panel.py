"""Fix support by geometry and ISMN availability. No field capacity or errors here."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0, str(HERE.parent/'l4_downscale'))
from score import daily
from shared import DAYS, GROUP, calendar, sample, project
from study import extent, DX
from windows import station_data
sys.path.insert(0, str(HERE))


def save(rows, name):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/(name+'.csv'), index=False, float_format='%.11g')


def summer(year):
    return DAYS.get_indexer(calendar(year)[31:])


def eligible(m, phi, flags):
    return (flags > 0) & np.isfinite(m) & (m >= 0) & (m <= phi)


def extra(b, excluded, out):
    src = b.parent/'brf36'
    table = pd.read_csv(src/'inventory_private.csv', dtype={'station':str})
    pos = pd.read_csv(b.parent/'independent_recovery'/'inventory_private.csv', dtype={'station':str})
    meta = table.join(pos.set_index('path')[['pixel','tile','top','bottom','cell','lat']]
                      .rename(columns={'cell':'cell_check'}), on='path', validate='1:1')
    assert (meta.cell == meta.cell_check).all()
    assert (GROUP[meta.pixel] == meta.tile).all()
    meta = meta[meta.bottom.between(.049,.051) & (meta.top <= .051) &
                (meta.lat.abs() < 60) & ~meta.cell.isin(excluded)]
    with np.load(src/'sm_private.npz') as f:
        s = dict(f)
    summary, rows = [], []
    ix = summer(2024)
    for (net,c), g in meta.groupby(['network','cell']):
        p = np.sort(g.pixel.unique())
        if len(p) < 2:
            continue
        info = dict(network=net, cell=c, possible=len(p), days2=0, days3=0, local=0)
        summary.append(info)
        j, = np.where(s['cells'] == c)[0]
        flag, m, phi = s['flag'][:,j], s['sm'][:,j], s['phi'][j]
        good = eligible(m, phi, flag)
        sec = s['sec'][:,j].astype(float)
        prior = sec[(flag==1) & (DAYS.year<2024)]
        if good[ix].sum() < 60 or not len(prior):
            continue
        sec[flag!=1] = np.median(prior)
        obs, stations = [], 0
        for u in p:
            a = station_data(src, g[g.pixel==u], sec)
            stations += np.isfinite(a[:,ix][:,good[ix]]).any(axis=1).sum()
            n = np.isfinite(a).sum(0)
            obs.append(np.nansum(a,axis=0)/np.where(n>0,n,np.nan))
        y = np.stack(obs,axis=1)
        y[~good] = np.nan
        ok = np.isfinite(y[ix])
        local = np.any([ok[:,GROUP[p]==k].sum(1)>=2 for k in np.unique(GROUP[p])],axis=0)
        info.update(days2=int((ok.sum(1)>=2).sum()), days3=int((ok.sum(1)>=3).sum()),
                    local=int(local.sum()))
        if info['days2'] < 60:
            continue
        rows.append(dict(network=net,cell=c,role='extension',site=f'{net} E{len(rows)+1:02}',
                         stations=int(stations),year=2024))
        np.savez_compressed(out/f'obs_{c}_private.npz', parent=m, phi=phi, flag=flag,
                            seconds=sec, pix=p, y=y)
    screened = pd.DataFrame(summary)
    screened.to_csv(b/'screen_private.csv',index=False)
    report = screened.assign(candidates=1, days2=screened.days2.ge(60),
                             days3=screened.days3.ge(60), local=screened.local.ge(60))
    save(report.groupby('network')[['candidates','days2','days3','local']].sum().reset_index(),
         'screen')
    return pd.DataFrame(rows)


def panel(b):
    return pd.read_csv(b/'panel_private.csv').itertuples(index=False)


def observations(b,s):
    d = b/'extension' if s.role=='extension' else b.parent/'independent_recovery'
    with np.load(d/f'obs_{s.cell}_private.npz') as z:
        ix = summer(s.year)
        p, v = z['pix'], z['y'].copy()
        m, flag, phi = z['parent'], z['flag'], z['phi'].item()
        good = eligible(m, phi, flag)
        v[~good] = np.nan
        assert len(np.unique(p)) == len(p)
        return ix, p, v, m[ix], flag[ix], phi, good[ix]


if __name__ == '__main__':
    b = Path(sys.argv[1])
    out = b/'extension'
    out.mkdir(parents=True, exist_ok=True)
    ref = sample(b)[['network','cell','role','site','stations','year']]
    ext = extra(b, ref.cell, out)
    table = pd.concat([ref, ext], ignore_index=True)
    assert table.cell.is_unique and table.site.is_unique
    table.to_csv(b/'panel_private.csv',index=False)
    print(table.groupby('role').agg({'network':'nunique','cell':'size','stations':'sum'}))
    print(pd.read_csv(OUT/'screen.csv').sum(numeric_only=True))
