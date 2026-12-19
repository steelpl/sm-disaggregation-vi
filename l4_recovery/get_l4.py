"""NASA SPL4SMGP.008. Read the surface layer by authenticated range requests on the data host."""
import io
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import h5py
import numpy as np
import requests

CMR = 'https://cmr.earthdata.nasa.gov/search/granules.json'
SESSION = None


def catalog(folder, year):
    path = folder / f'catalog_{year}_private.txt'
    if path.exists():
        return path.read_text().splitlines()
    start = f'{year}-05-01T00:00:00Z'
    end = f'{year}-09-30T23:59:59Z'
    for attempt in range(6):
        try:
            q = requests.get(CMR, params=dict(short_name='SPL4SMGP', version='008',
                temporal=f'{start},{end}', page_size=2000), timeout=120)
            q.raise_for_status()
            entries = q.json()['feed']['entry']
            assert len(entries) == int(q.headers['CMR-Hits'])
            urls = sorted(x['href'] for e in entries for x in e['links']
                          if x['href'].startswith('https://data.nsidc.earthdatacloud.nasa.gov/')
                          and re.search(fr'gph_{year}0[5-9]\d\dT(0730|1330)00_.*\.h5$', x['href']))
            assert len(urls) == len(set(urls)) == 306, len(urls)
            path.write_text('\n'.join(urls)+'\n')
            return urls
        except Exception:
            if attempt == 5:
                raise
            time.sleep(2**attempt)


class Ranges(io.RawIOBase):
    """Read only HDF metadata and the requested dataset. No redirect URL is persisted."""
    def __init__(self, url):
        self.pos = 0
        self.size = None
        self.cache = {}
        self.url = url
        self.get(0, 65536)

    def get(self, offset, n):
        last = offset+n-1
        if self.size is not None:
            last = min(self.size-1, last)
        with SESSION.get(self.url, headers={'Range':f'bytes={offset}-{last}'},
                         stream=True, timeout=(20, 60)) as resp:
            if resp.status_code != 206:
                raise IOError(str(resp.status_code))
            head, size = resp.headers['Content-Range'].split('/')
            assert head == f'bytes {offset}-{last}'
            assert self.size is None or self.size == int(size)
            self.size = int(size)
            self.url = resp.url
            data = resp.content
            assert len(data) == last-offset+1
        self.cache[offset] = data
        return data

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, self.size)[whence]+offset
        return self.pos

    def readinto(self, buf):
        p, n = self.pos, len(buf)
        if p >= self.size:
            return 0
        n = min(n, self.size-p)
        for st, data in self.cache.items():
            if st <= p and p+n <= st+len(data):
                break
        else:
            # Group nearby object headers, including those immediately before p.
            st = max(0, p-32768) if n < 65536 else p
            data = self.get(st, max(n+p-st, 98304))
        buf[:n] = data[p-st:p-st+n]
        self.pos += n
        return n


def fetch(task):
    global SESSION
    folder, url = task
    name = url.split('/')[-1]
    dest = folder / (name+'.npy')
    if dest.is_file():
        return name, 0
    for attempt in range(6):
        try:
            if SESSION is None:
                SESSION = requests.Session()
            with Ranges(url) as remote, h5py.File(remote, 'r') as f:
                d = f['Geophysical_Data/sm_surface']
                assert d.shape == (1624, 3856) and d.fillvalue == -9999
                # A single compressed global chunk. Retain the study-region rectangle.
                field = d[240:440, 640:2000].astype('f4')
                field[field == -9999] = np.nan
                assert np.isfinite(field).sum() > 25000
                assert 0 <= np.nanmin(field) and np.nanmax(field) <= 1
                size = sum(map(len, remote.cache.values()))
            with dest.with_suffix('.part').open('wb') as stream:
                np.save(stream, field, allow_pickle=False)
            dest.with_suffix('.part').replace(dest)
            return name, size
        except Exception as exc:
            if SESSION is not None:
                SESSION.close()
                SESSION = None
            print('retry', name, attempt+1, type(exc).__name__, flush=True)
            time.sleep(min(2**attempt, 25))
    return name, -1


def main(base, workers=8):
    folder = base/'l4'
    folder.mkdir(exist_ok=True, parents=True)
    tasks = [(folder, url) for year in [2024, 2023] for url in catalog(folder, year)]
    print(len(tasks), 'granules', flush=True)
    t0 = time.monotonic()
    total = 0
    failed = []
    with ProcessPoolExecutor(int(workers)) as pool:
        for i, job in enumerate(as_completed([pool.submit(fetch, t) for t in tasks]), 1):
            name, n = job.result()
            if n == -1:
                failed.append(name)
            total += max(n, 0)
            if i % 20 == 0 or i <= 3 or i == len(tasks):
                print(i, len(tasks), name, round(total/1e6), 'MB', round(time.monotonic()-t0),
                      's', len(failed), 'failures', flush=True)
    if failed:
        raise RuntimeError(f'Retry {len(failed)} missing granules')


if __name__ == '__main__':
    main(Path(sys.argv[1]), *sys.argv[2:])
