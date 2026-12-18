"""Preceding 24 h MRMS Pass 2, ending 11 UTC. Keep all grids off Git."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'fine_recovery'))
from mrms import one, sum_shorter

DATES = pd.date_range('2021-01-01','2022-11-07')
RC = 'r101c218'
OUT = HERE/'results'


def extend(base):
    repo = base.parent/'fine_recovery'
    folder = base/'mrms'
    folder.mkdir(exist_ok=True,parents=True)
    dst = base/'mrms11.npz'
    prev = np.load(repo/'mrms11.npz')
    assert (prev['hour']==11).all()
    old = pd.to_datetime(prev['end'].astype(str),format='%Y%m%d')
    before = DATES[DATES<old[0]]+pd.Timedelta(hours=11)
    assert DATES.equals(before.normalize().append(old))
    def read(d):
        return one(d,folder)
    with ThreadPoolExecutor(6) as pool:
        grids = []
        for i,grid in enumerate(pool.map(read,before)):
            grids.append(grid)
            if i%30==0:
                print(i,before[i],flush=True)
    a = np.stack(grids)
    missed = ~np.isfinite(a).all((1,2))
    for i in np.flatnonzero(missed):
        try:
            a[i] = sum_shorter(before[i],folder)
        except (AssertionError,ValueError):
            print('Unusable date', before[i],flush=True)
    data = np.concatenate([a,prev['rain']]).astype('f4')
    assert data.shape==(len(DATES),36,36)
    np.savez_compressed(dst,rain=data,date=DATES.strftime('%Y%m%d').astype(int).values,
                        rebuilt=np.r_[missed,prev['reconstructed']])
    print('Rebuilt or missing',missed.sum()+prev['reconstructed'].sum(),
          'unavailable',DATES[~np.isfinite(data).all((1,2))])


if __name__=='__main__':
    extend(Path(sys.argv[1]))
