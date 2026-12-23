"""Fit the primary coefficient only in Texas, with no transfer outcomes loaded."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from amplitude import MOM, TEXAS, spatial, slopes, resample, save, interval, loss, summer


def texas(base,metric='level'):
    b = base.parent/'texas_m1'
    t = pd.read_csv(b/f'match_11_{metric}_private.csv.gz',parse_dates=['date'])
    assert set(t.date.dt.year)=={2022}
    t = t[t.date.isin(summer(2022))].copy()
    assert t.date.isin(summer(2022)).all()
    t['day'] = summer(2022).get_indexer(t.date)
    t['pixel'] = t.px
    assert (t.tile==t.pixel//324*4+t.pixel%36//9).all()
    assert not t.duplicated(['day','station']).any()
    # No M2 state is needed in the fit.
    t['z1'] = t.m1
    z = spatial(t).assign(year=2022,cell=TEXAS)
    return z,t


def main(b):
    t,frame = texas(b)
    assert t.tile.nunique()>1
    by = t.groupby('tile')[MOM].mean()
    m = by.mean().to_numpy()
    raw,alpha = slopes(m)
    log = []
    data = dict(alpha=alpha,raw=raw)
    for length in (7,30,60):
        z = np.mean([resample(g,length) for _,g in t.groupby('tile')],axis=0)
        _,coeffs = slopes(z)
        low,high = interval(coeffs)
        data['block'+str(length)] = coeffs
        used = frame.merge(t[['day','tile']],on=['day','tile'])
        log.append(dict(cell=TEXAS,year=2022,block_days=length,tiles=len(by),tile_days=len(t),
                        stations=used.station.nunique(),pixels=used.pixel.nunique(),
                        pixel_days=t.pixel_days.sum(),station_days=t.station_days.sum(),
                        unconstrained=raw,alpha=alpha,lo=low,hi=high,
                        mass_zero=np.nanmean(coeffs==0),mass_one=np.nanmean(coeffs==1),
                        M1_rmse=np.sqrt(m[-1]),uniform_rmse=np.sqrt(m[0]),
                        scaled_rmse=np.sqrt(loss(m,alpha))))
    np.savez_compressed(b/'texas_private.npz',**data)
    save('fit',log)
    checks = []
    for i,key in enumerate(by.index):
        a = by.drop(key).mean().to_numpy()
        u,v = slopes(a)
        checks.append(dict(omitted_tile=i+1,unconstrained=u,alpha=v))
    save('training_omissions',checks)
    print(log[1],flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
