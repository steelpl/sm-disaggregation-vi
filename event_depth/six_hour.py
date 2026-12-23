"""Extract MRMS Pass 2 six-hour totals at 1 km and their aligned 9 km averages."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import os
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0,str(HERE.parent/'m2_transfer'))
from archive import source
from radar import unpack

YEARS = (2021,2022,2023,2024)
TIMES = {y:pd.date_range(f'{y}-05-29 05:00',f'{y}-10-03 11:00',freq='6h') for y in YEARS}


def save(key, rows):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/f'{key}.csv',index=False,float_format='%.11g')


def get(args):
    b,t,cells = args
    fn = b/'crops'/f'{t:%Y%m%d%H}.npz'
    if fn.exists():
        with np.load(fn) as d:
            np.testing.assert_array_equal(d['cells'],cells)
            return d['rain'],int(d['periods'])
    f = source(b,t,6,True)
    if f:
        r = unpack(f,t,6,cells)
        n = 1
    else:
        r = 0.
        for end in [t-pd.Timedelta(hours=3),t]:
            f = source(b,end,3,True)
            if not f:
                return np.full((len(cells),36,36),np.nan,'f4'),0
            r = r+unpack(f,end,3,cells)
        n = 2
    r = r.astype('f4')
    with fn.with_suffix('.part').open('wb') as stream:
        np.savez_compressed(stream,rain=r,cells=cells,periods=n)
    fn.with_suffix('.part').replace(fn)
    return r,n


def main(b):
    for key in ['mrms','crops']:
        (b/key).mkdir(exist_ok=True,parents=True)
    prev = b.parent/'m2_transfer'
    inv = pd.read_csv(prev/'inventory_private.csv')
    cells = sorted(inv.cell.unique().tolist())
    n = len(TIMES[2021])
    assert all(len(t)==n for t in TIMES.values())
    rows = []
    with ProcessPoolExecutor(max_workers=int(os.environ.get('QPE_JOBS','12'))) as pool:
        for year,times in TIMES.items():
            r = np.empty((n,len(cells),36,36),'f4')
            periods = []
            for i,(v,k) in enumerate(pool.map(get,[(b,t,cells) for t in times])):
                r[i] = v
                periods.append(k)
                if i%50==0 or k!=1:
                    print(year,i,times[i],k,'missing',periods.count(0),flush=True)
            for j,c in enumerate(cells):
                field = r[:,j].reshape(n,1296)
                np.savez_compressed(b/f'rain_{c}_{year}_private.npz',rain=field,periods=periods)
                rows.append(dict(cell=c,year=year,intervals=n,rebuilt=periods.count(2),
                                 unavailable=periods.count(0),missing_values=np.isnan(field).sum()))
            print('Year',year,'done',flush=True)
    save('rain',rows)


if __name__=='__main__':
    main(Path(sys.argv[1]))
