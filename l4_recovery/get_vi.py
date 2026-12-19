"""Extend the earlier QA-filtered NDVI archive through October 2024 for interpolation."""
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'local_bias'))
from base import labels
from scenes import query, tiles
from supplement import coverage
from acquire import main as acquire, assets
from optics import geometry, value


def select(b, cells):
    (b/'cmr').mkdir(exist_ok=True)
    tasks = {}
    for c in cells:
        for k in tiles(c):
            for sensor in ['S30', 'L30']:
                tasks.setdefault((k, (2024,), sensor), []).append(c)
    with ThreadPoolExecutor(4) as pool:
        parts = []
        for k, rows in zip(tasks, pool.map(lambda t: query(b, t), tasks)):
            d = pd.DataFrame(rows)
            d['parents'] = '|'.join(map(str, tasks[k]))
            parts.append(d)
        table = pd.concat(parts, ignore_index=True)
        jobs = [(t,s,2024,2024) for t,s in table.groupby(['tile','sensor']).groups]
        footprints = pd.concat(list(pool.map(lambda t: coverage(b,t), jobs)))
    d = table.merge(footprints, on='scene', validate='one_to_one')
    assert len(d) == len(table)
    d['month'] = d.date.str[:7]
    d['distance'] = (d.date.str[-2:].astype(int)-15).abs()
    d['quality'] = d.footprint*(1-d.cloud/100.)
    d = d[d.month <= '2024-10'].sort_values(['tile','month','quality','distance','scene'],
                                              ascending=[True,True,False,True,True])
    selected = d.drop_duplicates(['tile','month'])
    assert len(selected) == 10*d.tile.nunique()
    selected.to_csv(b/'scenes_private.csv',index=False)
    print('Selected',len(selected),'scenes')


def main(b):
    cells = labels(b).query("role != 'donor'").cell
    if not (b/'scenes_private.csv').exists():
        select(b,cells)
    acquire(b)
    d = pd.read_csv(b/'scenes_private.csv',dtype={'parents':str})
    cache = assets(b)
    d[['scene','date','tile','sensor','cloud','footprint']].to_csv(
        HERE/'results'/'hls.csv',index=False)
    for c in cells:
        group = d[d.parents.str.split('|',regex=False).map(lambda ids:str(c) in ids)]
        routes,counts = geometry(c,group,cache)
        v = np.zeros((10,1296))
        assigned = np.zeros_like(v)
        with ThreadPoolExecutor(3) as pool:
            for month,a,k in pool.map(lambda row: value(row,cache,routes),group.itertuples()):
                i = int(month[-2:])-1
                v[i] += a
                assigned[i] += k
        assert (assigned == 1).all() and v.max() <= 1
        v[v == 0] = np.nan
        np.savez_compressed(b/f'vi_{c}.npz',v=v,counts=counts)
        print(c,'valid May-Sep',np.round(np.isfinite(v[4:9]).mean(1),2))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
