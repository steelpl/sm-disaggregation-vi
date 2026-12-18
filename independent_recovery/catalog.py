"""Find Sentinel-1 RTC passes. Select by footprint and time, without soil moisture values."""
import json,sys,time
from concurrent.futures import ThreadPoolExecutor
from inventory import Path,np,pd,DX,INVERSE
from matplotlib.path import Path as Polygon
import requests

API='https://planetarycomputer.microsoft.com/api'
TX=101218


def extent(cell):
    r,c=divmod(int(cell),1000)
    return (c-483)*DX,(204-r)*DX


def search(base,cell):
    f=base/f'stac_{cell}_private.json'
    if f.exists():return json.loads(f.read_text())
    x,y=extent(cell)
    lon,lat=INVERSE.transform(x+DX/2,y-DX/2)
    yr=2022 if cell==TX else 2024
    params=dict(collections='sentinel-1-rtc',bbox=f'{lon-.004},{lat-.004},{lon+.004},{lat+.004}',
                datetime=f'{yr-1}-01-01T00:00:00Z/{yr}-12-31T23:59:59Z',limit=1000)
    for attempt in range(4):
        try:
            a=requests.get(API+'/stac/v1/search',params=params,timeout=75)
            a.raise_for_status()
            obj=a.json()
            assert not any(i['rel']=='next' for i in obj['links'])
            break
        except (requests.RequestException,ValueError):
            if attempt==3:raise
            time.sleep(3*(attempt+1))
    xx,yy=np.meshgrid(np.linspace(x,x+DX,11),np.linspace(y,y-DX,11))
    pts=np.column_stack(INVERSE.transform(xx.ravel(),yy.ravel()))
    rows=[]
    for it in obj['features']:
        g=it['geometry']
        polygons=[g['coordinates']] if g['type']=='Polygon' else g['coordinates']
        frac=np.any([Polygon(np.asarray(k[0])[:,:2]).contains_points(pts) for k in polygons],axis=0).mean()
        p=it['properties']
        if 'vv' not in it['assets']:continue
        rows.append(dict(id=it['id'],when=p['datetime'],track=p['sat:relative_orbit'],direction=p['sat:orbit_state'],
                         href=it['assets']['vv']['href'].split('?')[0],fraction=float(frac)))
    f.write_text(json.dumps(rows))
    return rows


def select(base,cell):
    rows=search(base,cell)
    if not rows:return []
    d=pd.DataFrame(rows)
    d['t']=pd.to_datetime(d.when,utc=True,format='mixed')
    yr=2022 if cell==TX else 2024
    d=d[(d.fraction>=.95)&((d.t.dt.year==yr-1)|d.t.dt.month.between(5,10))]
    d=d.sort_values(['fraction','id']).drop_duplicates(['track','when'],keep='last')
    best=(-1,)
    chosen=[]
    for k,g in d.groupby(['track','direction']):
        g=g.sort_values('fraction').drop_duplicates('t',keep='last')
        a=(g.t.dt.year==yr-1).sum()
        l=((g.t.dt.year==yr)&g.t.dt.month.between(6,9)).sum()
        val=(min(a,20),l,k[1]=='descending',a,-int(k[0]))
        if a>=10 and l>=5 and val>best:
            best=val
            chosen=g.sort_values('t').drop(columns='t').to_dict('records')
    return chosen


if __name__=='__main__':
    base=Path(sys.argv[1])
    z=np.load(base/'subset'/'sm_private.npz')
    cells=z['cells'][np.isfinite(z['sm'][-366:]).sum(0)>=100]
    def task(cell):
        scenes=select(base,cell)
        print(cell,len(search(base,cell)),len(scenes),[(v['track'],v['direction']) for v in scenes[:1]],flush=True)
    with ThreadPoolExecutor(4) as ex:list(ex.map(task,cells))
