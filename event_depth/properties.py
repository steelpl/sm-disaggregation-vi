"""Area-average SoilGrids mineral texture and bulk density, and recheck M2 depth."""
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'local_bias'))
from land_cache import land, soil


def main(b):
    prev = b.parent/'m2_transfer'
    meta = pd.read_csv(prev/'inventory_private.csv')
    cells = sorted(meta.cell.unique())
    grids = {c:{} for c in cells}
    for key in ('clay','sand','bdod'):
        legacy = b.parent/'local_bias'
        files = soil(legacy,cells,key)
        def obtain(f):
            if f.exists():
                return f
            rel = f.relative_to(legacy)
            url = land.SOIL+rel.as_posix()
            return land.fetch(url,b/rel)
        paths = sorted({f for group in files.values() for f in group})
        with ThreadPoolExecutor(4) as pool:
            m = dict(zip(paths,pool.map(obtain,paths)))
        for c in cells:
            raw,avg = land.patch([m[f] for f in files[c]],divmod(int(c),1000))
            data = avg(raw).ravel()/(100 if key=='bdod' else 1000)
            q = meta.loc[meta.cell==c,'pixel'].unique()
            assert np.isfinite(data[q]).all() and min(data[q])>=0
            assert max(data[q])<(2.7 if key=='bdod' else 1.001)
            grids[c][key] = data
        print('Verified',key,len(m),'tiles',flush=True)
    for c in cells:
        v = loadmat(prev/f'loss_{c}_private.mat',simplify_cells=True)
        with np.load(prev/f'depth_{c}_private.npz') as d:
            deficit = v['phi']-d['retention']
            gain = deficit/deficit.mean()
            np.testing.assert_allclose(d['depth'],v['Z']/gain,atol=1.e-10,rtol=0)
            assert d['mask'][meta.loc[meta.cell==c,'pixel']].all()
            grids[c].update(retention=d['retention'],deficit=deficit,Z2=d['depth'],
                            gain=gain,Z0=v['Z'],phi=v['phi'],complete=d['mask'].all())
        np.savez_compressed(b/f'soil_{c}_private.npz',**grids[c])


if __name__=='__main__':
    main(Path(sys.argv[1]))
