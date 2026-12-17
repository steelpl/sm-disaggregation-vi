"""Fit once per regional fold and cutoff without using the held-out outcomes."""
from pathlib import Path
import sys
import numpy as np
from models import data, calibrate, rain_features, DATES, OUT


def train(base):
    d=data(base)
    # An isolated storm can enter only after the labelled date.
    pulse=np.zeros((16,3))
    pulse[7,0]=8
    x=rain_features(pulse)
    assert np.array_equal(np.where(x[:,0,0]>0)[0],[8])
    assert np.array_equal(np.where(x[:,0,1]>0)[0],[9,10])
    assert np.array_equal(np.where(x[:,0,2]>0)[0],[11,12,13,14])
    for year in [2023,2022]:
        d['sm'][:,DATES.year>=year]=np.nan
        d['sm'][:9]=np.nan
        models=calibrate(base,d,year)
        for name,m in models.items():
            assert all(np.isfinite(v).all() for v in m.values())
            print(year,name,'MSWEP',np.round(m['rain'],6),flush=True)


if __name__=='__main__':
    train(Path(sys.argv[1]))
