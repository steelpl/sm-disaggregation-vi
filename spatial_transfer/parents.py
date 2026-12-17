"""Create parent-only inputs for the optional 2024 inversion benchmark."""
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy.io import savemat

from models import NEW, SITES, data, DATES, YMD


def prepare(base,data_root):
    prod = data_root/'PGMN_Gapfill_EASE36'/'product_training_v1'
    d=data(base)
    with h5py.File(prod/'SM_SMAP_am_PGMN.mat') as pg:
        assert np.array_equal(pg['dateYMD'][0],YMD)
        start=int((DATES.year<2023).sum())
        for name,(r,c,*_) in NEW.items():
            k=list(SITES).index(name)
            section=np.s_[start:,c-1:c+2,r-1:r+2]
            sm=pg['sm_all'][section].transpose(0,2,1).reshape(-1,9)/1000
            flag=pg['source_flag'][section].transpose(0,2,1).reshape(-1,9)
            assert np.isin(flag,[1,2]).all(), (name,int((flag==0).sum()))
            valid=d['valid'][k,start:]
            np.testing.assert_array_equal((flag==1).all(1),valid)
            np.testing.assert_allclose(sm[valid],d['sm'][k,start:][valid],atol=1.e-12,rtol=0)
            parent=sm.mean(1)
            assert np.all((parent>0)&(parent<d['phi'][k]))
            savemat(base/'optical'/(name+'_parent.mat'),dict(sm=parent,phi=d['phi'][k],ymd=YMD[start:]))
            print(name,len(sm),'days; native',valid.sum(),flush=True)


if __name__=='__main__':
    prepare(Path(sys.argv[1]), Path(sys.argv[2]))
