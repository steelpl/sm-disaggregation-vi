"""Independent checks on clock, cumulative rainfall, grids, public scores and privacy."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import rasterio
from scipy.io import loadmat
from decay import storage, TAUS, HORIZON, OUT
from models import rain_features
from inputs import corner, RES

def check(base):
    rng=np.random.default_rng(335)
    p=rng.uniform(0,20,(75,4))
    for tau in TAUS:
        out=storage(p,tau)
        for t in (0,29,30,51,74):
            offsets=np.arange(min(t+1,HORIZON))
            expected=np.log1p(np.exp(-offsets/tau)@p[t-offsets])
            np.testing.assert_allclose(out[t],expected,atol=1.e-12,rtol=0)
        q=p.copy()
        q[52:]=2*p[52:]
        np.testing.assert_array_equal(storage(q,tau)[:52],out[:52])
    actual=rain_features(p)[1:]
    for j,(start,end) in enumerate([(0,1),(1,3),(3,7)]):
        a=np.log1p(p[36-end:36-start].sum(0))
        np.testing.assert_allclose(actual[35,:,j],a-a.mean(),atol=1.e-12,rtol=0)
    # Check co-registration against the earlier independent elevation source.
    for r,c,network in [(101,218,'TxSON'),(69,468,'REMEDHUS'),(70,468,'REMEDHUS')]:
        name='r%03dc%03d'%(r,c)
        dem=np.load(base/(name+'_land.npz'))['elevation']
        f=np.load(base.parent/'spatial_transfer'/(name+'_aux.npz'))['fixed']
        old=f[::9,::9,4].ravel()
        new=dem.reshape(4,9,4,9).mean((1,3)).ravel()
        print(name,'elevation correlation',np.corrcoef(old,new)[0,1],'mean offset',np.mean(new-old))
        assert np.corrcoef(old,new)[0,1]>.75
        a=loadmat(base.parent/'pilot_1km'/network/name/'daily_1km.mat',simplify_cells=True)
        n=0
        for file in (base/'maps'/name).glob('*.tif'):
            with rasterio.open(file) as ds:
                assert ds.crs.to_epsg()==6933 and ds.count==len(a['dates'])
                assert ds.transform.almost_equals(rasterio.transform.from_origin(*corner(r,c),RES,RES))
                assert np.array_equal([int(s.replace('-','')) for s in ds.descriptions],a['dates'])
                x=ds.read()
                assert np.array_equal(np.isfinite(x),np.broadcast_to(a['land'].astype(bool),x.shape))
                np.testing.assert_allclose(np.nanmean(x,axis=(1,2),dtype=float),a['coarse'],atol=5.e-8,rtol=0)
                n+=1
        assert n==7
    # Verify within-area spatial skill by the pairwise identity, independent of demeaning.
    g=pd.read_csv(base/'ismn_private.csv.gz')
    names=['observed','coarse','fixed_rain','SD','S9_D','SD_9','SD_no_cover']
    g=g.groupby(['parent','date','tile','i','j'],as_index=False)[names].mean()
    rows=[]
    for (parent,date,tile),q in g.groupby(['parent','date','tile']):
        n=len(q)
        if n<2:continue
        v=q[names].to_numpy()
        residual=v[:,1:]-v[:,0,None]
        ii,jj=np.triu_indices(n,k=1)
        rows.append([parent,date,*(((residual[ii]-residual[jj])**2).sum(0)/n**2)])
    mean=pd.DataFrame(rows,columns=['parent','date',*names[1:]])
    q=mean.groupby(['parent','date']).mean().groupby('parent').mean().mean()
    scores=pd.read_csv(OUT/'spatial.csv')
    ref=scores[(scores.scale=='within9')&(scores.parent=='all_parents')&(scores.subset=='all')]
    np.testing.assert_allclose(1-q/q.coarse,ref.set_index('method').loc[q.index,'skill'],atol=1.e-9,rtol=0)
    for path in OUT.glob('*.csv'):
        header=path.read_text().splitlines()[0].split(',')
        assert set(header).isdisjoint({'station','observed','lat','lon','i','j','target_utc'})
    print('Verified 21 GeoTIFFs, rainfall indexing, public column checks and',len(rows),'area-days')


if __name__=='__main__':
    check(Path(sys.argv[1]))
