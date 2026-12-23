"""Try contiguous shorter intervals for missing six-hour windows. Leave real gaps missing."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import numpy as np
import pandas as pd
from six_hour import TIMES,source,unpack,save


def shorter(b,dt,cells):
    def piece(t):
        f = source(b,t,1,True)
        return f
    with ThreadPoolExecutor(3) as pool:
        ends = pd.date_range(end=dt,periods=6,freq='h')
        a = list(pool.map(piece,ends))
    if any(z is None for z in a):
        return None
    return sum(unpack(f,d,1,cells) for f,d in zip(a,ends)).astype('f4')


def main(b):
    cells = sorted(pd.read_csv(b.parent/'m2_transfer'/'inventory_private.csv').cell.unique().tolist())
    rows = []
    for year,ends in TIMES.items():
        first = b/f'rain_{cells[0]}_{year}_private.npz'
        if not (b/f'rain_{cells[-1]}_{year}_private.npz').is_file():
            continue
        with np.load(first) as f:
            periods = f['periods']
        change = {}
        for i in np.flatnonzero(periods==0):
            dt = ends[i]
            fn = b/'crops'/f'{dt:%Y%m%d%H}.npz'
            v = shorter(b,dt,cells)
            print('Hourly recovery',dt,v is not None,flush=True)
            if v is not None:
                np.savez_compressed(fn,rain=v,cells=cells,periods=6)
                change[i] = v
                periods[i] = 6
        for j,c in enumerate(cells):
            path = b/f'rain_{c}_{year}_private.npz'
            with np.load(path) as f:
                x = f['rain']
            if change:
                for i,v in change.items():
                    x[i] = v[j].ravel()
                np.savez_compressed(path,rain=x,periods=periods)
            rows.append(dict(year=year,cell=c,intervals=len(ends),three_hour=(periods==2).sum(),
                             one_hour=(periods==6).sum(),unavailable=(periods==0).sum(),
                             missing_values=np.isnan(x).sum()))
    save('coverage',rows)
    print(len(rows),'cell-years processed')


if __name__=='__main__':
    main(Path(sys.argv[1]))
