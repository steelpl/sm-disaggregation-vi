"""Screen the ISMN archive for new cells using metadata only."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys, os, re
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(1,str(HERE.parent/'independent_recovery'))
from inventory import location, INVERSE, DX


def add_record(f):
    with f.open('rb') as fp:
        a = fp.readline().split()
        if len(a)<15:
            return
        fp.seek(max(0,f.stat().st_size-4096))
        z = fp.read().strip().splitlines()[-1].split()
    lat,lon = map(float,a[7:9])
    if not (0<float(a[11])<=.06 and 0<=float(a[10])<=.06 and abs(lat)<85):
        return
    c,p,t = location(lon,lat)
    return dict(network=f.parent.parent.name,station=f.parent.name,path=str(f.relative_to(f.parents[2])),
                cell=c,pixel=p,tile=t,lat=lat,lon=lon,top=float(a[10]),bottom=float(a[11]),
                start=a[0].decode(),end=z[0].decode())


def catalog(b):
    raw = Path(os.environ['ISMN_ROOT'])
    src = b.parent/'independent_recovery'
    old = pd.read_csv(src/'inventory_private.csv',dtype={'station':str})
    prior = set(old.path)
    path = b/'catalog_private.csv'
    if not path.exists():
        jobs = []
        for net in sorted(raw.iterdir()):
            if net.is_dir():
                for f in net.glob('*/*_sm_*.stm'):
                    m = re.search(r'_sm_([0-9.]+)_([0-9.]+)_',f.name)
                    if m and 0<float(m[2])<=.06 and str(f.relative_to(raw)) not in prior:
                        jobs.append(f)
        print('Additional headers',len(jobs),flush=True)
        with ThreadPoolExecutor(8) as pool:
            extra = [v for v in pool.map(add_record,jobs) if v is not None]
        full = pd.concat([old[old.bottom<=.06],pd.DataFrame(extra)],ignore_index=True)
        assert full.path.is_unique
        full.to_csv(path,index=False)
    return pd.read_csv(path,dtype={'station':str})


def exclude(b,d):
    a = pd.read_csv(b.parent/'simple_offsets'/'panel_private.csv')
    h = pd.read_csv(b.parent/'s1_holdout'/'sites_private.csv')
    blocked = set(a.cell)|set(h.cell)
    assert len(blocked)==116
    prev = d[d.cell.isin(blocked)]
    ids = set(zip(prev.network,prev.station))
    xy = set(zip(prev.lat,prev.lon))
    g = d[[v.cell not in blocked and (v.network,v.station) not in ids
           and (v.lat,v.lon) not in xy for v in d.itertuples()]].copy()
    other = set()
    for folder in ['brf36','independent_recovery/subset','s1_holdout']:
        t = pd.read_csv(b.parent/folder/'inventory_private.csv',dtype={'station':str})
        other.update(zip(t.network,t.station))
    g['other_inventory'] = [k in other for k in zip(g.network,g.station)]
    g['five'] = g.bottom.between(.049,.051)
    return g,blocked


def main(b):
    b.mkdir(exist_ok=True,parents=True)
    OUT.mkdir(exist_ok=True)
    d = catalog(b)
    g,blocked = exclude(b,d)
    cand = g[g.groupby(['cell','network']).pixel.transform('nunique')>=2].copy()
    cand = cand.sort_values(['cell','network','pixel','station','path']).reset_index(drop=True)
    cand.to_csv(b/'candidates_private.csv',index=False)
    print('Excluded',len(blocked),'candidate files',len(cand),flush=True)
    for v in [cand[cand.five],cand]:
        counts = v.groupby(['network','cell','tile']).pixel.nunique()
        t = counts[counts>=2].reset_index(name='n')
        t['pairs'] = t.n*(t.n-1)//2
        print(t.groupby('network').agg(cells=('cell','nunique'),tiles=('tile','size'),
              pairs=('pairs','sum')).to_string(),flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
