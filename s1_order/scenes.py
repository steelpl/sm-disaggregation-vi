"""Choose one Sentinel-1 relative orbit for three pre-validation summers."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import json
import time
import requests
import numpy as np
import pandas as pd
from matplotlib.path import Path as Polygon

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0,str(HERE.parent/'independent_recovery'))
from catalog import extent, API, INVERSE, DX


def targets(b):
    return pd.read_csv(b.parent/'simple_offsets'/'panel_private.csv').itertuples(index=False)


def query(b,s,early=False):
    prefix = 'early_' if early else ''
    first,last = (2019,2020) if early else (s.year-3,s.year-1)
    path = b/'catalog'/f'{prefix}{s.cell}.json'
    if path.exists():
        return json.loads(path.read_text())
    x,y = extent(s.cell)
    lon,lat = INVERSE.transform(x+DX/2,y-DX/2)
    params = dict(collections='sentinel-1-rtc',bbox=f'{lon-.004},{lat-.004},{lon+.004},{lat+.004}',
                  datetime=f'{first}-06-01T00:00:00Z/{last}-09-30T23:59:59Z',limit=1000)
    for i in range(5):
        try:
            a = requests.get(API+'/stac/v1/search',params=params,timeout=70)
            a.raise_for_status()
            obj = a.json()
            assert not any(q['rel']=='next' for q in obj['links'])
            break
        except (requests.RequestException, ValueError):
            if i==4:
                raise
            time.sleep(2**i)
    xx,yy = np.meshgrid(np.linspace(x,x+DX,13),np.linspace(y,y-DX,13))
    pts = np.column_stack(INVERSE.transform(xx.ravel(),yy.ravel()))
    rows = []
    for it in obj['features']:
        p = it['properties']
        dt = pd.Timestamp(p['datetime'])
        if not 6<=dt.month<=9 or 'vv' not in it['assets'] or '_IW_' not in it['id']:
            continue
        assert first<=dt.year<=last
        g = it['geometry']
        polygons = [g['coordinates']] if g['type']=='Polygon' else g['coordinates']
        cov = np.any([Polygon(np.asarray(k[0])[:,:2]).contains_points(pts) for k in polygons],axis=0)
        rows.append(dict(id=it['id'], when=p['datetime'], track=p['sat:relative_orbit'],
                         direction=p['sat:orbit_state'], day=dt.strftime('%Y-%m-%d'),year=dt.year,
                         href=it['assets']['vv']['href'].split('?')[0], fraction=float(cov.mean())))
    path.write_text(json.dumps(rows))
    return rows


def choose(rows,year):
    d = pd.DataFrame([v for v in rows if year-3<=v['year']<year])
    if d.empty:
        return []
    d = d.sort_values(['fraction','id']).drop_duplicates(['track','direction','day'],keep='last')
    best, items = (-1,), []
    for (track,direction),g in d.groupby(['track','direction']):
        for cut in [.95,.8,.5]:
            h = g[g.fraction>=cut]
            n = h.groupby('year').size().reindex(range(year-3,year),fill_value=0)
            if n.min()<3:
                continue
            key = (cut, n.min(), n.sum(), direction=='descending', -int(track))
            if key>best:
                best = key
                items = h.sort_values('day').to_dict('records')
    return items


def plan(b,s):
    recent = query(b,s)
    earlier = query(b,s,True) if s.year==2024 else []
    all_rows = earlier+recent
    windows = {str(y):choose(all_rows,y) for y in range(2022,s.year+1)}
    main = windows[str(s.year)]
    assert main
    if earlier:
        track = main[0]
        pre = [v for v in earlier if v['track']==track['track'] and
               v['direction']==track['direction'] and v['fraction']>=.5]
        unique = {v['day']:v for v in sorted(pre,key=lambda z:(z['fraction'],z['id']))}
        windows['five'] = sorted(unique.values(),key=lambda z:z['day'])+main
    return windows


def main(b):
    (b/'catalog').mkdir(exist_ok=True,parents=True)
    panel = list(targets(b))
    queue = {}
    plans = {}
    with ThreadPoolExecutor(5) as pool:
        for s,windows in zip(panel,pool.map(lambda s:plan(b,s),panel)):
            print(s.site,{y:len(v) for y,v in windows.items()},flush=True)
            plans[s.cell] = {}
            for y,items in windows.items():
                plans[s.cell][y] = [z['id'] for z in items]
                for z in items:
                    cells = queue.setdefault(z['id'],[z,[]])[1]
                    if s.cell not in cells:
                        cells.append(s.cell)
    (b/'windows_private.json').write_text(json.dumps(plans))
    (b/'queue_private.json').write_text(json.dumps(list(queue.values())))
    print('unique',len(queue))


if __name__=='__main__':
    main(Path(sys.argv[1]))
