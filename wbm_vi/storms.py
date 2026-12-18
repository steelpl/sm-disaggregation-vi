"""Evaluate local offsets and effective drying rates at the Texas overpass."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from inputs import TILES,OUT
from dynamics import terms


def main(base):
    folder=base.parent/'texas_drydown'
    events=pd.read_csv(folder/'events_private.csv.gz').query("year==2022 and case=='primary'")
    tx=dict(np.load(base/'Texas_drivers.npz'))
    with np.load(folder/'series_private.npz') as z:
        np.testing.assert_array_equal(tx['date'],z['stamp'])
        y=z['y']
    rate=np.full_like(tx['x'][:,:,0],np.nan)
    bias=rate.copy()
    with np.load(base/'heldout_private.npz') as z:
        pred=z['joint']
    for tile in events.tile.unique():
        fp=base/f'tile_{tile:02d}_private.npz'
        params=np.load(fp if fp.is_file() else base/'parameters_private.npz')['joint']
        j=TILES==tile
        b,a,_=terms(tx['x'][:,j],tx['w'],params,'joint')
        rate[:,j]=-np.log(a)
        bias[:,j]=b
    rows=[]
    for (t,pix),v in events.groupby(['event','pixel']):
        # Match the actual parent clock at both ends with identical sites.
        ids=v.sid.to_numpy(int)
        ref=y[[t,t+4]][:,ids]
        keep=np.isfinite(ref).all(0)
        if not keep.any():continue
        y0,y4=ref[:,keep].mean(1)
        p0,p4=pred[[t-365,t+4-365],pix]
        assert min(y0,y4,p0,p4)>0
        rows.append(dict(storm=t,pixel=pix,initial=y0,decline=y0-y4,lograte=np.log(y0/y4)/4,
             estimated=p0,drop=p0-p4,implied=np.log(p0/p4)/4,offset=bias[t,pix],
             rate=rate[t+1:t+5,pix].mean()))
    results=[]
    data=pd.DataFrame(rows)
    data=data[data.groupby('storm').pixel.transform('size')>=6].copy()
    for k,target in [('estimated','initial'),('offset','initial'),('drop','decline'),
                     ('implied','lograte'),('rate','lograte')]:
        z=data[[k,target]]-data.groupby('storm')[[k,target]].transform('mean')
        x,g=z[k],z[target]
        moments=pd.DataFrame(dict(error=(x-g)**2,zero=g*g,sim=x*x,xy=x*g))
        a=moments.groupby(data.storm).mean()
        err,baseline,sim,cov=a.mean()
        idx=np.random.default_rng(20261218).integers(len(a),size=(5000,len(a)))
        draws=1-a.error.values[idx].sum(1)/a.zero.values[idx].sum(1)
        lo,hi=np.quantile(draws,[.025,.975])
        results.append(dict(target=target,estimate=k,storms=len(a),pixel_events=len(data),
                     pixels=data.pixel.nunique(),rmse=np.sqrt(err),ref_rmse=np.sqrt(baseline),
                     skill=1-err/baseline,lo=lo,hi=hi,r=cov/np.sqrt(sim*baseline),
                     rms_ratio=np.sqrt(sim/baseline),improved=int((a.error<a.zero).sum())))
    df=pd.DataFrame(results)
    df.to_csv(OUT/'storms.csv',index=False,float_format='%.10g')
    print(df.round(5).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
