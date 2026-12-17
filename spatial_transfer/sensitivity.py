"""Secondary check of the HLS donor choice on 2024 Spain stations only."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from sites import HERE,OUT
from models import centered,constrain
import validate as old


def check(base):
    prior = pd.read_csv(HERE.parent/'pilot_108to36'/'results'/'slopes.csv')
    texas = prior[(prior.block=='ES_W') & (prior.method=='one_slope')].iloc[0]
    assert texas.donors=='TX_W+TX_E'
    south = pd.read_csv(OUT/'fine_slope.csv').coefficient.iloc[0]
    matches = pd.read_csv(base/'fine_matches_private.csv.gz',parse_dates=['date'])
    matches = matches[matches.network=='REMEDHUS'].copy()
    frames=[]
    for parent,pairs in matches.groupby('parent'):
        folder=base.parent/'pilot_1km'/'REMEDHUS'/parent
        p=loadmat(folder/'daily_1km.mat',simplify_cells=True)
        phi=loadmat(folder/'coarse.mat',simplify_cells=True)['phi']
        v=loadmat(folder/'vi.mat',simplify_cells=True)
        dates=pd.to_datetime(p['dates'].astype(str))
        assert (dates.year==2024).all()
        t=dates.get_indexer(pairs.date)
        land=p['land'].astype(bool)
        h=centered(v['vi'][land][:,-len(dates):].T.astype(float))
        ix=np.full(land.shape,-1)
        ix[land]=np.arange(land.sum())
        pos=ix[pairs.i,pairs.j]
        assert (pos>=0).all() and (t>=0).all()
        for key,beta in [('south_2021',south),('texas_2022_23',texas.single)]:
            maps=constrain(h*beta,p['coarse'],phi)+p['coarse'][:,None]
            pairs[key]=maps[t,pos]
        np.testing.assert_allclose(pairs.south_2021,pairs.single,atol=4.e-8,rtol=0)
        frames.append(pairs)
    whole=pd.concat(frames)
    old.METHODS=('coarse','south_2021','texas_2022_23')
    _,spatial=old.spatial(whole)
    scores=old.summarize(old.temporal(whole))
    both=spatial.merge(scores[['method','subset','median_ubrmse','median_rmse']],on=['method','subset'])
    both['slope']=both.method.map({'coarse':0.,'south_2021':south,'texas_2022_23':texas.single})
    both.to_csv(OUT/'spain_donor.csv',index=False,float_format='%.10g')
    print(both[both.subset=='all'][['parent','method','slope','spatial_skill','median_ubrmse']].to_string(index=False))


if __name__=='__main__':
    check(Path(sys.argv[1]))
