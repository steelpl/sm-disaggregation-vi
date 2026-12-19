"""Select the existing single-orbit IW VV recipe and adjoining frames before scoring."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys, json, time
import requests
import numpy as np
import pandas as pd
from matplotlib.path import Path as Polygon

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'s1_order'))
from scenes import API, DX, extent, INVERSE, choose
from collect import main as download


def read_year(b,c,yr):
    path = b/'stac'/f'{c}_{yr}.json'
    if path.exists():
        return json.loads(path.read_text())
    x,y = extent(c)
    west,south = INVERSE.transform(x,y-DX)
    east,north = INVERSE.transform(x+DX,y)
    params = dict(collections='sentinel-1-rtc',bbox=f'{west},{south},{east},{north}',
                  datetime=f'{yr}-06-01T00:00:00Z/{yr}-09-30T23:59:59Z',limit=1000)
    for attempt in range(5):
        try:
            res = requests.get(API+'/stac/v1/search',params=params,timeout=70)
            res.raise_for_status()
            obj = res.json()
            break
        except (requests.RequestException,ValueError):
            if attempt==4:
                raise
            time.sleep(2**attempt)
    assert not any(q['rel']=='next' for q in obj['links'])
    xx,yy = np.meshgrid(np.linspace(x,x+DX,13),np.linspace(y,y-DX,13))
    pts = np.column_stack(INVERSE.transform(xx.ravel(),yy.ravel()))
    rows = []
    for it in obj['features']:
        p = it['properties']
        dt = pd.Timestamp(p['datetime'])
        if 'vv' not in it['assets'] or '_IW_' not in it['id']:
            continue
        assert dt.year==yr and 6<=dt.month<=9
        geom = it['geometry']
        polygons = [geom['coordinates']] if geom['type']=='Polygon' else geom['coordinates']
        hits = np.any([Polygon(np.asarray(k[0])[:,:2]).contains_points(pts) for k in polygons],axis=0)
        if not hits.any():
            continue
        rows.append(dict(id=it['id'],when=p['datetime'],track=p['sat:relative_orbit'],
                         direction=p['sat:orbit_state'],day=dt.strftime('%Y-%m-%d'),year=yr,
                         href=it['assets']['vv']['href'].split('?')[0],fraction=float(hits.mean()),
                         center=bool(hits[84])))
    path.write_text(json.dumps(rows))
    return rows


def plan(b,c):
    rows = [z for yr in range(2021,2025) for z in read_year(b,c,yr)]
    plans = {}
    centers = [u for u in rows if u['center']]
    for y in [2025,2024]:
        chosen = choose(centers,y)
        passes = []
        for v in chosen:
            neighbors = []
            if v['fraction']<.99:
                for u in rows:
                    if (u['track']==v['track'] and u['direction']==v['direction']
                        and u['id'][:3]==v['id'][:3] and u['day']==v['day']):
                        dt = abs((pd.Timestamp(v['when'])-pd.Timestamp(u['when'])).total_seconds())
                        if 5<dt<=65:
                            neighbors.append(u['id'])
            passes.append([v['id']]+sorted(neighbors))
        plans[y] = passes
    return plans,{v['id']:v for v in rows}


def main(b):
    (b/'stac').mkdir(exist_ok=True)
    sites = pd.read_csv(b/'sites_private.csv').drop_duplicates('cell')
    plans,objects = {},{}
    with ThreadPoolExecutor(6) as pool:
        for s,(p,scenes) in zip(sites.itertuples(),pool.map(lambda c:plan(b,int(c)),sites.cell)):
            plans[s.cell] = p
            for passes in p.values():
                for group in passes:
                    for k in group:
                        cells = objects.setdefault(k,[scenes[k],[]])[1]
                        if s.cell not in cells:
                            cells.append(s.cell)
            print(s.site,len(p[2025]),len(p[2024]),len(objects),flush=True)
    (b/'windows_private.json').write_text(json.dumps(plans))
    (b/'queue_private.json').write_text(json.dumps(list(objects.values())))
    print('Distinct frames',len(objects),flush=True)


if __name__=='__main__':
    b = Path(sys.argv[1])
    main(b)
    download(b,12)
