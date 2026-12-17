"""Select real NASA HLS-VI v2 scenes and cache the NDVI and matching Fmask COGs."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import datetime as dt
from pathlib import Path
import threading
import time

import rasterio
import requests

CMR = 'https://cmr.earthdata.nasa.gov/search/granules.json'
AREAS = dict(TxSON=(2020, 2022, '-98.97,30.14,-98.58,30.49', ['T14RNU']),
             REMEDHUS=(2022, 2024, '-5.61,40.86,-5.22,41.63',
                       ['T30TTL', 'T30TTM', 'T30TUL', 'T30TUM']))
local = threading.local()


def catalog(area, sensor, year):
    _, _, bbox, tiles = AREAS[area]
    p = dict(short_name=f'HLS{sensor}_VI', version='2.0', bounding_box=bbox,
             temporal=f'{year}-01-01T00:00:00Z,{year}-12-31T23:59:59Z',
             page_size=2000)
    for k in range(4):
        try:
            r = requests.get(CMR, params=p, timeout=90)
            r.raise_for_status()
            data = r.json()['feed']['entry']
            assert len(data) == int(r.headers['CMR-Hits']) > 0
            break
        except (requests.RequestException, ValueError, AssertionError):
            if k == 3:
                raise
            time.sleep(2**k)
    rows = []
    for item in data:
        name = item['title']
        tile, stamp = name.split('.')[2:4]
        if tile not in tiles:
            continue
        links = [a['href'] for a in item['links']
                 if a['href'].startswith('https://data.lpdaac.earthdatacloud.nasa.gov/')]
        urls = {key: next(u for u in links if u.endswith('.'+key+'.tif'))
                for key in ('NDVI', 'Fmask')}
        day = dt.datetime.strptime(stamp[:7], '%Y%j').date()
        if day.year == year:
            rows.append(dict(scene=name, tile=tile, sensor=sensor, date=str(day),
                             cloud=float(item.get('cloud_cover') or 100), **urls))
    print('catalog', sensor, year, len(rows), flush=True)
    return rows


def choose(area, path):
    if path.exists():
        with path.open() as f:
            return list(csv.DictReader(f))
    a, b, _, tiles = AREAS[area]
    with ThreadPoolExecutor(3) as pool:
        jobs = [pool.submit(catalog, area, s, y)
                for y in range(a, b+1) for s in ('L30', 'S30')]
        rows = [x for j in jobs for x in j.result()]
    picks = []
    # Two half-month intervals per month. Independent selection per tile.
    for year in range(a, b+1):
        for month in range(1, 13):
            for half in (0, 1):
                for tile in tiles:
                    def inside(x):
                        d = dt.date.fromisoformat(x['date'])
                        return (x['tile'] == tile and (d.year, d.month, d.day > 15)
                                == (year, month, half))
                    can = [x for x in rows if inside(x)]
                    if can:
                        target = 8 + 15*half
                        best = min(can, key=lambda x: (x['cloud'],
                                   abs(int(x['date'][-2:])-target), x['scene']))
                        picks.append(best)
    assert picks and all(any(x['tile'] == t for x in picks) for t in tiles)
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=picks[0].keys())
        w.writeheader()
        w.writerows(picks)
    return picks


def retrieve(url, folder):
    dest = folder / url.rsplit('/', 1)[1]
    if dest.exists():
        return 0
    tmp = dest.with_suffix('.part')
    for attempt in range(6):
        try:
            if not hasattr(local, 'client'):
                local.client = requests.Session()  # Earthdata Login via existing .netrc
            with local.client.get(url, stream=True, timeout=(30, 100)) as r:
                if r.status_code != 200:
                    raise OSError(f'HTTP {r.status_code}')
                with tmp.open('wb') as f:
                    for chunk in r.iter_content(512 * 1024):
                        f.write(chunk)
                if int(r.headers.get('Content-Length', tmp.stat().st_size)) != tmp.stat().st_size:
                    raise OSError('incomplete transfer')
            with rasterio.open(tmp) as ds:
                assert ds.count == 1 and ds.crs and ds.width == ds.height == 3660
                ds.read(1, window=((0, 1), (0, 1)))
            tmp.replace(dest)
            return dest.stat().st_size
        except Exception as exc:
            local.client.close()
            del local.client
            status = str(exc) if str(exc).startswith('HTTP ') else type(exc).__name__
            print('retry', attempt+1, dest.name, status, flush=True)
            if attempt < 5:
                time.sleep(min(15, 2**attempt))
    raise RuntimeError(f'Cannot acquire {dest.name}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('base', type=Path)
    ap.add_argument('area', choices=AREAS)
    ap.add_argument('--workers', type=int, default=5)
    args = ap.parse_args()
    folder = args.base / args.area
    cache = folder / 'hls'
    cache.mkdir(parents=True, exist_ok=True)
    picks = choose(args.area, folder/'scenes.csv')
    manifest = Path(__file__).parent/'results'/'hls_scenes.csv'
    if manifest.exists():
        with manifest.open() as f:
            expected = sorted(r['scene'] for r in csv.DictReader(f) if r['network'] == args.area)
        if sorted(r['scene'] for r in picks) != expected:
            raise ValueError('Selected scenes differ from the archived HLS-VI manifest.')
    urls = list(dict.fromkeys(x[key] for x in picks for key in ('Fmask', 'NDVI')))
    print('files', len(urls), flush=True)
    t0 = time.monotonic()
    size = 0
    errors = []
    with ThreadPoolExecutor(args.workers) as pool:
        tasks = [pool.submit(retrieve, u, cache) for u in urls]
        for i, job in enumerate(as_completed(tasks), 1):
            try:
                size += job.result()
            except RuntimeError as exc:
                errors.append(str(exc))
            if i % 10 == 0 or i == len(urls):
                print(f'{i}/{len(urls)} {size/1e6:.1f} MB {time.monotonic()-t0:.1f}s',
                      'errors', len(errors), flush=True)
    if errors:
        raise RuntimeError(errors)


if __name__ == '__main__':
    main()
