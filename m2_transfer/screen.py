"""Freeze the eligible geometry without inspecting any model errors."""
from pathlib import Path
import os
import sys

import numpy as np
import pandas as pd
from pyproj import Transformer

from archive import DATES, save

DX = 36032.220840584
GRID = Transformer.from_crs(4326,6933,always_xy=True)
ALL = pd.date_range('2020-01-01','2024-12-31')
IX = ALL.get_indexer(DATES)
TEXAS = 101218


def corner(c):
    return ((c%1000)-483)*DX, (204-c//1000)*DX


def summer(year):
    return pd.date_range(f'{year}-06-01',f'{year}-09-30')


def folders(b):
    return [b.parent/'brf36', b.parent/'independent_recovery'/'subset']


def inventory(b):
    inv = pd.read_csv(b.parent/'independent_recovery'/'inventory_private.csv',
                      dtype={'station':str})
    inv = inv[inv.bottom.between(.049,.051)&(inv.top<=.051)&inv.lat.between(24,49)&
              inv.lon.between(-125,-66)&(inv.network!='TxSON')&(inv.cell!=TEXAS)].copy()
    x,y = GRID.transform(inv.lon.to_numpy(),inv.lat.to_numpy())
    r = np.floor(203-y/DX).astype(int)
    c = np.floor(482+x/DX).astype(int)
    px = np.floor((203-y/DX-r)*36).astype(int)*36+np.floor((482+x/DX-c)*36).astype(int)
    np.testing.assert_array_equal((r+1)*1000+c+1,inv.cell)
    np.testing.assert_array_equal(px,inv.pixel)
    np.testing.assert_array_equal(px//36//9*4+px%36//9,inv.tile)
    return inv


def main(b):
    inv = inventory(b)
    physics = {}
    for f in folders(b):
        with np.load(f/'physics_private.npz') as z:
            for c, seen in zip(z['cells'],z['seen']):
                physics[int(c)] = max(physics.get(int(c),0),int(seen))
    rows, selected = [], []
    for (net,c),g in inv.groupby(['network','cell']):
        tiles = g.groupby('tile').pixel.nunique()
        if tiles.max()<2:
            continue
        status = 'candidate' if physics.get(c,0)>0 else 'no_archived_wbm'
        rows.append(dict(network=net, cell=c, pixels=g.pixel.nunique(), tiles2=(tiles>=2).sum(),
                         tiles3=(tiles>=3).sum(), max_pixels=tiles.max(), status=status))
        if status=='candidate':
            selected.append(g)
    meta = pd.concat(selected).sort_values(['cell','station','path'])
    assert meta.path.is_unique and meta.groupby('cell').network.nunique().max()==1
    assert meta.groupby(['cell','station']).pixel.nunique().max()==1
    assert all((Path(os.environ['ISMN_ROOT'])/p).is_file() for p in meta.path)
    meta.to_csv(b/'inventory_private.csv',index=False)
    save('screen',rows)
    print(pd.DataFrame(rows).groupby(['status','network'])[['pixels','tiles2','tiles3']].sum())
    print('Parent count',meta.cell.nunique(),'files',len(meta))


if __name__=='__main__':
    main(Path(sys.argv[1]))
