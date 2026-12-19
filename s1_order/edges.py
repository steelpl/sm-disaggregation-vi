"""Complete partial footprints using only adjacent frames on the same pass."""
import sys
import time
import requests
from concurrent.futures import ThreadPoolExecutor
from scenes import Path, json, targets, INVERSE, extent, DX, API, query, pd, np, Polygon
from collect import main as collect


def request(b,s):
    c=s.cell; x,y=extent(c)
    l,south=INVERSE.transform(x,y-DX);east,north=INVERSE.transform(x+DX,y)
    u=b/'catalog'/f'edge_{c}.json'
    if not u.exists():
        scenes = []
        for year in range(2019,2024):
            params = dict(collections='sentinel-1-rtc',bbox=f'{l},{south},{east},{north}',
                          datetime=f'{year}-06-01T00:00:00Z/{year}-09-30T23:59:59Z',limit=1000)
            a = requests.get(API+'/stac/v1/search',params=params,timeout=80)
            a.raise_for_status()
            obj = a.json()
            assert not any(i['rel']=='next' for i in obj['links'])
            scenes.extend(obj['features'])
        rows=[]
        for it in scenes:
            p = it['properties']
            dt = pd.Timestamp(p['datetime'])
            if not 6<=dt.month<=9 or 'vv' not in it['assets'] or '_IW_' not in it['id']:continue
            rows.append(dict(id=it['id'], when=p['datetime'], track=p['sat:relative_orbit'],direction=p['sat:orbit_state'], day=dt.strftime('%Y-%m-%d'),year=dt.year,href=it['assets']['vv']['href'].split('?')[0],geometry=it['geometry']))
        u.write_text(json.dumps(rows))
    cat=json.loads(u.read_text())
    return cat


def neighbors(b,s):
    for step in range(4):
        try:
            return request(b,s)
        except (requests.RequestException,ValueError):
            if step==3:
                raise
            time.sleep(2**step)


def supplement(b,s,scenes):
    c = s.cell
    # Coverage is specific to a parent even when it shares a frame with another parent.
    local = query(b,s)+(query(b,s,True) if s.year==2024 else [])
    frac = {z['id']:z['fraction'] for z in local}
    rows = [z for z,cs in scenes if c in cs and frac[z['id']]<.99]
    if not rows:
        return {}
    cat = neighbors(b,s)
    x,y = extent(c)
    xx,yy = np.meshgrid(x+DX*(np.arange(36)+.5)/36,y-DX*(np.arange(36)+.5)/36)
    pts = np.column_stack(INVERSE.transform(xx.ravel(),yy.ravel()))
    out = {}
    for v in rows:
        for u in cat:
            if (u['track']!=v['track'] or u['direction']!=v['direction'] or u['day']!=v['day']
                or u['id'][:3]!=v['id'][:3] or u['id']==v['id']):
                continue
            dt = abs((pd.Timestamp(v['when'])-pd.Timestamp(u['when'])).total_seconds())
            if not 5<dt<=65:
                continue
            g = u['geometry']
            poly = [g['coordinates']] if g['type']=='Polygon' else g['coordinates']
            if any(Polygon(np.asarray(part[0])[:,:2]).contains_points(pts).any() for part in poly):
                out.setdefault(v['id'],[]).append(u)
    return out


def main(b):
    d = b/'edges'
    d.mkdir(exist_ok=True)
    scenes = json.loads((b/'queue_private.json').read_text())
    q,ids = {},{}
    panel = list(targets(b))
    with ThreadPoolExecutor(4) as pool:
        for s,links in zip(panel,pool.map(lambda s:supplement(b,s,scenes),panel)):
            ids[s.cell] = {}
            for k,items in links.items():
                ids[s.cell][k] = sorted([u['id'] for u in items])
                for u in items:
                    cs = q.setdefault(u['id'],[u,[]])[1]
                    if s.cell not in cs:
                        cs.append(s.cell)
            if links:
                print(s.site,len(links),flush=True)
    (d/'queue_private.json').write_text(json.dumps(list(q.values())))
    (d/'links_private.json').write_text(json.dumps(ids))
    collect(d,8)


if __name__=='__main__':
    main(Path(sys.argv[1]))
