"""Get hourly ERA5 precipitation for the independent radar comparison only."""
from census import Path, sys, np, pd, INVERSE, DX
from hand import corners
import requests, time, json
from collections import defaultdict

API = 'https://archive-api.open-meteo.com/v1/archive'


def grid(c,p):
    x,y = corners(c)
    tile = p//324*4+p%36//9
    lon,lat = INVERSE.transform(x+(tile%4+.5)*DX/4,y-(tile//4+.5)*DX/4)
    # Nearest 0.25 degree ERA5 grid point to the 9 km tile centre.
    return tile,round(lat*4)/4,round(lon*4)/4


def registry(b):
    win = json.loads((b/'windows_private.json').read_text())
    pairs = pd.read_csv(b/'pairs_private.csv')
    jobs = defaultdict(set)
    for t in pairs.itertuples():
        if not win.get(f'{t.cell}_{t.year}'):
            continue
        for p in [t.i,t.j]:
            tile,lat,lon = grid(t.cell,p)
            jobs[t.cell,t.year].add((tile,lat,lon))
    return jobs


def filename(b,y,lat,lon):
    return b/'era5'/f'{y}_{lat:.2f}_{lon:.2f}.npz'


def collect(b,y,coords):
    hours = pd.date_range(f'{y}-05-25',f'{y}-09-30 23:00',freq='h')
    params = dict(latitude=','.join(str(a) for a,_ in coords),longitude=','.join(str(x) for _,x in coords),
                  elevation=','.join(['nan']*len(coords)),cell_selection='nearest',timezone='GMT',
                  start_date=f'{y}-05-25',end_date=f'{y}-09-30',hourly='precipitation',models='era5')
    for k in range(6):
        try:
            r = requests.get(API,params=params,timeout=60)
            r.raise_for_status()
            obj = r.json()
            break
        except (requests.RequestException,ValueError):
            if k==5:
                raise
            time.sleep(15*(k+1))
    if isinstance(obj,dict):
        obj = [obj]
    assert len(obj)==len(coords)
    for z,(lat,lon) in zip(obj,coords):
        assert abs(z['latitude']-lat)<.001 and abs(z['longitude']-lon)<.001
        assert z['utc_offset_seconds']==0 and z['hourly_units']['precipitation']=='mm'
        assert pd.DatetimeIndex(z['hourly']['time']).equals(hours)
        v = np.asarray(z['hourly']['precipitation'],dtype=float)
        assert len(v)==len(hours) and np.isfinite(v).any() and np.nanmin(v)>=0
        np.savez_compressed(filename(b,y,lat,lon),hours=hours.to_numpy(),precip=v)


def main(b):
    (b/'era5').mkdir(exist_ok=True)
    need = defaultdict(set)
    for (c,y),items in registry(b).items():
        for _,a,x in items:
            for yr in range(y-3,y):
                if not filename(b,yr,a,x).exists():
                    need[yr].add((a,x))
    total = sum(map(len,need.values()))
    print('New grid summers',total,flush=True)
    n = 0
    for y,g in sorted(need.items()):
        for i in range(0,len(g),6):
            coords = sorted(g)[i:i+6]
            collect(b,y,coords)
            n += len(coords)
            print(y,n,'of',total,flush=True)
            time.sleep(1.1)


if __name__=='__main__':
    main(Path(sys.argv[1]))
