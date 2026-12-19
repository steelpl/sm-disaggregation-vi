"""The earlier parent grid, forcing, and truth are frozen in sibling archives."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0,str(HERE.parent/'l4_recovery'))
from study import (DAYS, labels, source, inputs, down, expand, center, forward, tile, project,
                   clock, index)
from base import TX

GROUP = tile(np.arange(1296))
ORDER = np.argsort(GROUP,kind='stable').reshape(16,81)
assert np.array_equal(down(np.arange(1296)),np.arange(1296)[ORDER].mean(axis=1))


def sample(b):
    d = labels(b).sort_values(['network','cell']).reset_index(drop=True)
    assert len(d)==12 and d.cell.is_unique and (d.role=='external').sum()==9
    assert (d[d.cell!=TX].year==2024).all() and d[d.cell==TX].year.item()==2022
    d.loc[d.cell==TX,'role'] = 'texas'
    return d


def calendar(year):
    return pd.date_range(f'{year}-05-01',f'{year}-09-30')


def write(rows,name):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False,float_format='%.11g')


def monthly(b,c,year):
    v = np.load(b.parent/'local_bias'/f'enhanced_{c}.npz')
    if c==TX:
        block = v['v'][:34]
        start = 2020
    else:
        curr = np.load(b.parent/'l4_recovery'/f'vi_{c}.npz')
        block = np.vstack([v['v'],curr['v']])
        start = 2021
    months = pd.date_range(f'{start}-01-01',f'{year}-10-01',freq='MS')+pd.Timedelta(days=14)
    assert len(block)==len(months)
    return pd.DataFrame(block,index=months)
