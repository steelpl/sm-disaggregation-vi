"""Cross-check storm definition, raw response, soil scaling and paired scores."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from six_hour import TIMES,save,OUT
from hourly import HOURS


def check(args):
    b,c,meta,v = args
    with np.load(b/f'hours_{c}_private.npz') as a:
        x = a['x']
    with np.load(b.parent/'m2_transfer'/f'obs_{c}_private.npz') as o:
        names = o['station']
    with np.load(b/f'soil_{c}_private.npz') as a:
        f = a['retention']
        gain = (a['phi']-f)/(a['phi']-f.mean())
    err,water = 0.,0.
    lookup = {t:j for j,t in enumerate(HOURS)}
    for yr,g in v.groupby('year'):
        with np.load(b/f'rain_{c}_{yr}_private.npz') as r:
            rain = r['rain'].astype(float)
        ends = TIMES[yr]
        for row in g.itertuples():
            ix = np.where((ends>row.start)&(ends<=row.end))[0]
            assert len(ix)*6==row.duration
            r0,c0 = (row.tile//4)*9,(row.tile%4)*9
            block = rain.reshape(-1,36,36)[:,r0:r0+9,c0:c0+9].mean((1,2))
            local = rain[:,row.pixel]
            value = block if row.mode=='tile' else local
            assert value[ix[0]]>=.5 and value[ix[-1]]>=.5
            for before in [True,False]:
                t = slice(ix[0]-4,ix[0]) if before else slice(ix[-1]+1,ix[-1]+5)
                assert value[t].sum()<=1+1.e-10 and np.max(value[t])<.5+1.e-10
            water = max(water,abs(local[ix].sum()-row.P),abs(block[ix].sum()-row.P9))
            if row.core:
                assert 5<=row.P<=30 and row.duration<=24
            a,d = lookup[row.start],lookup[row.end]
            readings = []
            for z in x[meta.station.to_numpy()==names[row.station]]:
                if np.isfinite(z[a]) and np.isfinite(z[d]) and np.isnan(z[a:d+1]).sum()<=(d-a+1)/4:
                    readings.append(z[d]-z[a])
            assert readings
            err = max(err,abs(np.mean(readings)-row.delta),abs(row.delta/row.P-row.q),
                      abs(row.Z0/row.Z2-gain[row.pixel]))
            if row.delta>0:
                assert abs(row.z_app*row.delta-row.P)<1.e-8
            else:
                assert np.isnan(row.z_app)
    assert err<1.e-10 and water<1.e-9
    return dict(cell=c,matched_rows=len(v),max_depth_gain_or_response_error=err,max_rain_error_mm=water)


def main(b):
    a = pd.read_csv(b/'events_private.csv.gz',parse_dates=['start','end'],dtype={'delta':'str','q':'str'})
    a[['delta','q']] = a[['delta','q']].astype(float)
    inv = pd.read_csv(b.parent/'m2_transfer'/'inventory_private.csv',dtype={'station':str})
    jobs = [(b,c,inv[inv.cell==c],g) for c,g in a.groupby('cell')]
    with ThreadPoolExecutor(4) as pool:
        save('audit',list(pool.map(check,jobs)))
    s = a[(a['mode']=='pixel')&a.core]
    aa = s.groupby(['cell','station','year']).q.agg(['size','median']).reset_index()
    aa = aa[aa['size']>=3]
    table = aa.pivot(index=['cell','station'],columns='year',values='median').reindex(columns=[2021,2022,2023,2024]).to_numpy()
    u,v = table[:,:-1].ravel(),table[:,1:].ravel()
    ok = np.isfinite(u)&np.isfinite(v)
    z = pd.read_csv(OUT/'persistence.csv').query("test=='primary' and target=='signed_gain'").iloc[0]
    assert ok.sum()==z.n and abs(spearmanr(u[ok],v[ok]).statistic-z.rho)<1.e-9
    ref = pd.read_csv(OUT/'prediction.csv')
    for method,term in [('primary','delta'),('daily','native')]:
        d = s if method=='primary' else s.dropna(subset=['native']).drop_duplicates(['cell','station','first','last'])
        for k in ['1','9']:
            label = ('m2_' if method=='primary' else 'z')+k
            baseline = ('m1_' if method=='primary' else 'm')+k
            for period,start in [('all',2021),('2023_24',2023)]:
                part = d[d.year>=start].copy()
                w = 1/part.groupby(['cell','station','year']).year.transform('size')
                w /= part.groupby(['cell','station']).year.transform('nunique')
                w /= part.groupby('cell').station.transform('nunique')
                row = ref[(ref.test==method)&(ref.model==label)&(ref.reference==baseline)&(ref.period==period)].iloc[0]
                pred = part[label] if method=='daily' else part['P' if k=='1' else 'P9']/part.Z2
                assert abs(np.sqrt(np.average((pred-part[term])**2,weights=w))-row.rmse)<1.e-9
    # An independent identity for spatial MSE uses all pairwise differences.
    shared = a[(a['mode']=='tile')&a.core&(a.year>=2023)].copy()
    for daily in (True,False):
        methods = ['m1','z1','m9','z9'] if daily else ['m1_1','m2_1','m1_9','m2_9']
        if daily:
            group = shared.dropna(subset=['native'])
            keys = ['first','last']
            measure = 'native'
        else:
            group = shared.copy()
            for m,r,z in zip(methods,['P','P','P9','P9'],['Z0','Z2','Z0','Z2']):
                group[m] = group[r]/group[z]
            keys = ['start','end']
            measure = 'delta'
        losses = []
        for key,x in group.groupby(['cell','tile']+keys):
            if x.pixel.nunique()<2:
                continue
            y = x.groupby('pixel')[methods+[measure]].mean()
            e = y[methods].to_numpy()-y[[measure]].to_numpy()
            mse = ((e[:,None,:]-e[None,:,:])**2).mean((0,1))/2
            losses.append(dict(cell=key[0],**dict(zip(methods,mse))))
        table = pd.read_csv(OUT/('daily_spatial.csv' if daily else 'spatial.csv'))
        rmse = np.sqrt(pd.DataFrame(losses).groupby('cell').mean().mean())
        for row in table[table.period=='2023_24'].itertuples():
            assert row.tile_events==len(losses)
            assert abs(rmse[row.model]-row.rmse)<1.e-9
            if row.reference!='uniform':
                assert abs(rmse[row.reference]-row.reference_rmse)<1.e-9
    print('Storm identities, annual ranks and weighted M2 errors verified')


if __name__=='__main__':
    main(Path(sys.argv[1]))
