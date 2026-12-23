"""Cross-check the Texas slope, stored daily maps and matched baseline errors."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import numpy as np
import pandas as pd
from amplitude import DATES, OUT, TRANSFER, depth_table, save


def texas_fit(b):
    d = pd.read_csv(b.parent/'texas_m1'/'match_11_level_private.csv.gz')
    d = d[d.date.between('2022-06-01','2022-09-30')]
    px = d.groupby(['tile','date','px'])[['m1','observed']].mean()
    pairs = []
    for (tile,date),q in px.groupby(level=[0,1]):
        if len(q)<2:
            continue
        x,y = q.to_numpy().T
        i,j = np.triu_indices(len(x),1)
        xx,yy = x[i]-x[j],y[i]-y[j]
        pairs.append((tile,date,(xx@yy)/len(x)**2,(xx@xx)/len(x)**2))
    u = pd.DataFrame(pairs,columns=['tile','date','xy','xx'])
    k = u[u.groupby('tile').date.transform('size')>=60].groupby('tile')[['xy','xx']].mean().mean()
    return np.clip(k.xy/k.xx,0,1)


def direct(args):
    b,c,a = args
    old = b.parent/'m2_transfer'
    with np.load(old/f'obs_{c}_private.npz') as f:
        pixel,tile,y,parent,date = (f[k] for k in ['pixel','tile','y','parent','date'])
    with np.load(old/f'states_{c}_private.npz') as f:
        m1,m2,keep = (f[k] for k in ['m1','z1','keep'])
    with np.load(b/f'scaled_{c}_private.npz') as f:
        fields,valid,phi = f['water'],f['keep'],float(f['phi'])
        ix = np.searchsorted(date,f['date'])
        np.testing.assert_array_equal(date[ix],f['date'])
    np.testing.assert_array_equal(valid,keep[ix])
    assert np.isnan(fields[~valid]).all() and np.isfinite(fields[valid]).all()
    assert fields[valid].min()>=.02-1.e-12 and fields[valid].max()<=phi+1.e-12
    target = parent[ix[valid],None]
    check = (1-a)*target+a*m1[ix[valid]]
    max_error = abs(check-fields[valid]).max()
    assert max_error<1.e-12
    rows,counts = [],[]
    for year in [2023,2024]:
        s = (DATES[ix].year==year)&valid
        for t in np.unique(tile):
            ids = np.where(tile==t)[0]
            px = np.unique(pixel[ids])
            if len(px)<2:
                continue
            # Average independently by pixel using the original sensor matches.
            vals = y[ix[s]]
            mask = np.array([pixel==p for p in px],float)
            n = np.isfinite(vals).astype(float)@mask.T
            obs = (np.nan_to_num(vals)@mask.T)/np.where(n>0,n,np.nan)
            use = (n>0).sum(1)>=2
            if use.sum()<60:
                continue
            obs = obs[use]
            dates = ix[s][use]
            models = {'M1':m1[dates][:,px],'M2':m2[dates][:,px],
                      'scaled':fields[s][use][:,px],'uniform':parent[dates,None]}
            for name,v in models.items():
                err = v-obs
                mse = np.nanvar(err,axis=1).mean()
                ctr = err-np.nanmean(err,axis=1,keepdims=True)
                w = np.isfinite(ctr)/np.isfinite(ctr).sum(1,keepdims=True)/len(ctr)
                val = np.nan_to_num(ctr)
                mean = (w*val).sum(0)/np.where(w.sum(0)>0,w.sum(0),1)
                fixed = (w*mean**2).sum()
                varying = (w*(val-mean)**2).sum()
                assert abs(mse-fixed-varying)<1.e-13
                rows.append(dict(cell=c,year=year,tile=t,method=name,fixed=fixed,varying=varying,mse=mse))
            counts.append((int(use.sum()),int(np.isfinite(obs).sum()),int(n[use].sum())))
    return rows,dict(cell=c,max_map_error=max_error,tiles_seasons=len(counts),
                     tile_days=sum(x for x,_,_ in counts),pixel_days=sum(x for _,x,_ in counts),
                     station_days=sum(x for _,_,x in counts))


def main(b):
    a = texas_fit(b)
    with np.load(b/'texas_private.npz') as f:
        assert abs(float(f['alpha'])-a)<1.e-12
    checks,parts = [],[]
    with ThreadPoolExecutor(4) as pool:
        for rows,log in pool.map(direct,[(b,c,a) for c in depth_table().cell]):
            checks.append(log)
            parts.extend(rows)
    d = pd.DataFrame(parts)
    d.to_csv(b/'decomposition_private.csv',index=False)
    mse = d.groupby(['cell','year','method']).mse.mean().groupby(level=[0,2]).mean().groupby(level=1).mean()
    s = pd.read_csv(OUT/'summary.csv')
    main = s.query("sample=='expanded' and metric=='level' and scale=='local2' and method=='scaled'")
    for row in main.itertuples():
        assert abs(row.rmse**2-mse.scaled)<1.e-12
        assert abs(row.reference_rmse**2-mse[row.reference])<1.e-12
        for field,source in [('units','tiles_seasons'),('unit_days','tile_days'),('pixel_days','pixel_days'),
                             ('station_days','station_days')]:
            assert getattr(row,field)==sum(x[source] for x in checks)
    ref = pd.read_csv(TRANSFER/'results'/'summary.csv')
    ref = ref[(ref.method=='z1')&(ref.reference=='m1')&ref.metric.isin(['level','change','anomaly'])
              &ref['sample'].isin(['expanded','complete'])]
    verify = s[(s.method=='M2')&(s.reference=='M1')&(s.scale!='point')&(s.metric!='storm')&
               s['sample'].isin(['expanded','complete'])]
    keys = ['metric','scale','sample']
    joined = verify.merge(ref,on=keys,validate='one_to_one')
    assert len(joined)==len(verify)==len(ref)
    for k in ['rmse','reference_rmse','station_days','unit_days','pixel_days','parents']:
        np.testing.assert_allclose(joined[k+'_x'],joined[k+'_y'],atol=1.e-10,rtol=0)
    prev = pd.read_csv(TRANSFER.parent/'event_depth'/'results'/'daily_spatial.csv')
    old = prev.query("period=='2023_24' and model=='z1' and reference=='m1'").iloc[0]
    current = s.query("sample=='expanded' and metric=='storm' and method=='M2' and reference=='M1'").iloc[0]
    np.testing.assert_allclose([current.rmse,current.reference_rmse,current.unit_days],
                               [old.rmse,old.reference_rmse,old.tile_events],atol=1.e-10,rtol=0)
    save('audit',checks)
    print('Verified maps, Texas pairs, spatial errors,',len(joined),'transfer comparisons and storms')


if __name__=='__main__':
    main(Path(sys.argv[1]))
