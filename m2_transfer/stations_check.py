"""Read raw ISMN times as bytes for an independent check of the station cache."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import sys
import numpy as np
import pandas as pd
from archive import DATES, save

HOUR = {f'{i:02d}:00'.encode():i for i in range(11,18)}
D = {d.strftime('%Y/%m/%d').encode():i for i,d in enumerate(DATES)}


def read(item):
    file, times = item
    v = np.full((len(D),24),np.nan)
    with file.open('rb') as src:
        for line in src:
            if line[:10] not in D or line[11:16] not in HOUR:
                continue
            tokens = line.split()
            if tokens[13]==b'G' and 0<=float(tokens[12])<=1:
                v[D[tokens[0]],HOUR[tokens[1]]] = float(tokens[12])
    out = np.full(len(D),np.nan)
    for sec in np.unique(times):
        ix = times==sec
        h = int(sec//3600)
        assert h in HOUR.values()
        if sec%3600==0:
            out[ix] = v[ix,h]
        else:
            w = (sec%3600)/3600
            out[ix] = v[ix,h]*(1-w)+v[ix,h+1]*w
    return out


def main(b):
    raw = Path(os.environ['ISMN_ROOT'])
    meta = pd.read_csv(b/'inventory_private.csv',dtype={'station':str})
    results = []
    with ThreadPoolExecutor(6) as pool:
        for c,g in meta.groupby('cell'):
            with np.load(b/f'obs_{c}_private.npz') as z:
                t,y,sites = z['sec'],z['y'],z['station']
            ref = np.stack(list(pool.map(read,[(raw/f,t) for f in g.path])))
            avg = pd.DataFrame(ref,index=g.station).groupby(level=0).mean().loc[sites].to_numpy().T
            np.testing.assert_allclose(y,avg,atol=1.e-12,rtol=0,equal_nan=True)
            results.append(dict(cell=c,files=len(g),stations=len(sites),matches=np.isfinite(y).sum(),
                                max_error=np.max(np.nan_to_num(abs(y-avg)))))
    save('stations_check',results)
    print('Raw station files checked',len(meta))


if __name__=='__main__':
    main(Path(sys.argv[1]))
