"""Rank a fixed out-of-sample panel and keep the reference and pair-level data private."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
BASE = ['retained','response','vv','soil']
ALL = BASE+['lift','loss_signed']
B = 20000
SEED = 19425


def mean_diff(x,minimum):
    ok = np.isfinite(x)
    return x[ok].mean() if ok.sum()>=minimum else np.nan


def assemble(b):
    sites = pd.read_csv(b/'sites_private.csv')
    panel = pd.read_csv(b.parent/'simple_offsets'/'panel_private.csv')
    support = pd.read_csv(b/'support_private.csv')
    rows = []
    for s in sites.itertuples():
        g = support[(support.network==s.network)&(support.cell==s.cell)]
        with np.load(b/'truth'/f'{s.network}_{s.cell}.npz') as f:
            val,pix = f['val'],f['pix']
            assert int(f['hour'])==s.hour
        index = {v:i for i,v in enumerate(pix)}
        distance = np.maximum(abs(panel.cell//1000-s.cell//1000),abs(panel.cell%1000-s.cell%1000)).min()
        assert distance>0
        for y in (2025,2024):
            with np.load(b/'maps'/f'{s.cell}_{y}.npz') as f:
                fields = {k:f[k] for k in ALL}
                count = f['counts']
            for q in g[g[f'd{y}']>=60].itertuples():
                i,j = q.i,q.j
                delta = val[:,:,index[i],:]-val[:,:,index[j],:]
                now = delta[y-2022]
                mornings = now[:,s.hour]
                previous = delta[y-2023,:,s.hour]
                joint = np.isfinite(mornings)&np.isfinite(previous)
                hours = np.isfinite(now).sum(1)
                daily = np.nansum(now,axis=1)/np.where(hours>=18,hours,np.nan)
                n = np.isfinite(mornings).sum()
                assert n==getattr(q,f'd{y}')
                nw,nm,nd = count[:,[i,j]].min(1)
                rows.append(dict(year=y,site=s.site,cell=s.cell,network=s.network,i=i,j=j,
                                 local=q.local,separated=distance>1,unlisted=not s.previous_inventory,
                                 days=n,nw=nw,nm=nm,nd=nd,obs=mean_diff(mornings,60),
                                 shared=joint.sum(),matched=mean_diff(mornings[joint],30),
                                 prior=mean_diff(previous[joint],30),
                                 full_days=np.isfinite(daily).sum(),daily=mean_diff(daily,60),
                                 **{k:v[i]-v[j] for k,v in fields.items()}))
    g = pd.DataFrame(rows).sort_values(['year','site','network','i','j'])
    assert not g.duplicated(['year','cell','network','i','j']).any()
    g['common'] = g[ALL].notna().all(axis=1)
    g.to_csv(b/'comparisons_private.csv',index=False)
    return g


def draws(z,h):
    # Resample parents, keeping every pair, network and prediction in a parent together.
    total = h.groupby(z.site).sum()
    n = z.groupby('site').size().reindex(total.index).to_numpy()
    if len(n)<2:
        return np.full((1,len(h.columns)),np.nan)
    rng = np.random.default_rng(SEED)
    w = rng.multinomial(len(n),np.full(len(n),1/len(n)),size=B)
    return (w @ total.to_numpy())/(w @ n[:,None])


def bounds(x):
    return np.quantile(x,[.025,.975])


def summarize(g):
    summary,parents,networks = [],[],[]
    def score(k,m,methods=BASE,reference='obs',report=False,boot=False):
        a = m[m[reference].abs()>1.e-12]
        z = a.dropna(subset=methods)
        info = dict(year=y,scope=scope,test=k,eligible=len(a),pairs=len(z),
                    parents=z.site.nunique(),networks=z.network.nunique())
        if z.empty:
            summary.extend(dict(**info,method=v) for v in methods)
            return
        h = (1+np.sign(z[methods].mul(z[reference],axis=0)))/2
        if boot:
            rep = draws(z,h)
        for j,v in enumerate(methods):
            d = h.retained-h[v]
            row = dict(**info,method=v,correct=h[v].sum(),ties=(h[v]==.5).sum(),
                       accuracy=h[v].mean(),parent_mean=h[v].groupby(z.site).mean().mean(),
                       network_mean=h[v].groupby(z.network).mean().mean(),
                       md_wins=(d>0).sum(),md_losses=(d<0).sum(),md_gain=d.mean())
            if boot:
                row['lo'],row['hi'] = bounds(rep[:,j])
                row['gain_lo'],row['gain_hi'] = bounds(rep[:,0]-rep[:,j])
                if z.site.nunique()>1:
                    left = (d.sum()-d.groupby(z.site).sum())/(len(d)-z.groupby('site').size())
                    row['omit_min'],row['omit_max'] = left.min(),left.max()
            summary.append(row)
        if report:
            for col,table in [('site',parents),('network',networks)]:
                for value,v in z.groupby(col):
                    table.append(dict(year=y,scope=scope,**{col:value},pairs=len(v),
                                      parents=v.site.nunique(),days=v.days.sum(),
                                      **h.loc[v.index].sum().to_dict()))
    keys = ['site','network','i','j']
    fixed = g[g.common&(g.obs.abs()>1.e-12)].groupby(keys).size()
    same = fixed[fixed==2].index
    for y in (2025,2024):
        for scope in ('tile9','parent36'):
            m = g[g.year==y]
            if scope=='tile9':
                m = m[m.local]
            score('common',m,ALL,report=True,boot=True)
            score('md_only',m,['retained'],boot=True)
            score('without_w',m,['retained','vv','soil'])
            score('w_unavailable',m[m.nw<2],['retained','vv','soil'])
            score('paired_dates',m,reference='matched')
            score('daily',m,reference='daily')
            score('buffer',m[m.separated])
            score('non_snotel',m[m.network!='SNOTEL'])
            score('unlisted',m[m.unlisted])
            score('min_three',m[m[['nw','nm','nd']].min(axis=1)>=3])
            score('same_pairs',m[m.set_index(keys).index.isin(same)])
            # Ground persistence is a diagnostic, never a deployable prediction.
            score('persistence',m[m.prior.abs()>1.e-12],BASE+['prior'],reference='matched')
            # Post hoc check on pairs whose ground order persisted across matched summers.
            score('stable_ground',m[(m.matched*m.prior>0)&(m.prior.abs()>1.e-12)],ALL,reference='matched')
    for name,rows in [('scores',summary),('parents',parents),('networks',networks)]:
        pd.DataFrame(rows).to_csv(OUT/f'{name}.csv',index=False,float_format='%.7g')
    t = pd.DataFrame(summary)
    print(t[t.test=='common'][['year','scope','method','eligible','pairs','parents','correct',
                                'accuracy','md_gain','gain_lo','gain_hi']].round(4).to_string(index=False))


if __name__=='__main__':
    summarize(assemble(Path(sys.argv[1])))
