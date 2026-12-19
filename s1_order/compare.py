"""Matched comparisons. The unit of a resampling draw is the whole 36 km parent."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'


def save(rows,name):
    pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False,float_format='%.9g')


def hit(pred,truth):
    return (1+np.sign(pred*truth))/2


def summary(d,bootstrap=False):
    z = d.copy()
    obs = z.observed
    z['s1'] = hit(z.vv,obs)
    z['sg'] = hit(z.soil,obs)
    z['gain'] = z.s1-z.sg
    parent = z.groupby(['network','site'])[['s1','sg','gain']].mean()
    net = parent.groupby(level=0).mean()
    n = len(parent)
    out = dict(parents=n,networks=len(net),pairs=len(z),pair_days=z.days.sum(),
               s1_hits=z.s1.sum(),soil_hits=z.sg.sum(),s1_rate=z.s1.mean(),soil_rate=z.sg.mean(),
               difference=z.gain.mean(),s1_only=(z.gain==1).sum(),soil_only=(z.gain==-1).sum(),
               both=((z.s1==1)&(z.sg==1)).sum(),neither=((z.s1==0)&(z.sg==0)).sum(),
               s1_ties=(z.s1==.5).sum(),s1_parent=parent.s1.mean(),soil_parent=parent.sg.mean(),
               s1_network=net.s1.mean(),soil_network=net.sg.mean(),prior_hits=(hit(z.prior,obs).sum()
               if z.prior.notna().all() else np.nan),s1_weighted=np.average(z.s1,weights=obs.abs()),
               soil_weighted=np.average(z.sg,weights=obs.abs()))
    if bootstrap and n>=5:
        g = z.groupby('site')[['s1','sg','gain']].sum()
        counts = z.groupby('site').size().to_numpy()
        rng = np.random.default_rng(123140)
        idx = rng.integers(0,n,(20000,n))
        total = counts[idx].sum(1)
        for key in ['s1','sg','gain']:
            a = g[key].to_numpy()
            draws = a[idx].sum(1)/total
            out[key+'_low'],out[key+'_high'] = np.quantile(draws,[.025,.975])
        leave = (z.gain.sum()-g.gain.to_numpy())/(len(z)-counts)
        out.update(omit_low=leave.min(),omit_high=leave.max())
    return out


def main(b):
    a = pd.read_csv(b/'pairs_private.csv')
    combined = a[a.group.isin(['extension','external'])].copy()
    combined['group'] = 'combined'
    scores, networks, checks, histories = [],[],[],[]
    for (group,year,ref),p in pd.concat([a,combined]).groupby(['group','year','reference']):
        for scope,g in [('within9',p[p.local]),('all_pairs',p)]:
            z = g.dropna(subset=['vv','soil'])
            if z.empty:
                continue
            key = dict(group=group,year=year,reference=ref,scope=scope)
            scores.append(dict(**key,eligible=len(g),**summary(z,True)))
            if group!='combined':
                continue
            for net,d in z.groupby('network'):
                other = z[z.network!=net]
                networks.append(dict(**key,network=net,**summary(d),
                                     omit_difference=summary(other)['difference'] if len(other) else np.nan))
            sync = z.dropna(subset=['simultaneous'])
            if len(sync):
                mutual = sync[sync.consistent & (sync.observed*sync.prior>0)]
                checks.append(dict(**key,pairs=len(sync),synchronous_hits=hit(sync.simultaneous,
                              sync.observed).sum(),usual_hits=hit(sync.vv,sync.observed).sum(),
                              order_changes=(np.sign(sync.vv)!=np.sign(sync.simultaneous)).sum(),
                              min_passes=sync.passes.min(),median_passes=sync.passes.median(),
                              jointly_stable=len(mutual) if ref=='matched' else np.nan,
                              stable_s1_hits=hit(mutual.vv,mutual.observed).sum() if ref=='matched' else np.nan,
                              stable_soil_hits=hit(mutual.soil,mutual.observed).sum() if ref=='matched' else np.nan,
                              consistent_pairs=sync.consistent.sum(),
                              consistent_hits=hit(sync[sync.consistent].vv,sync[sync.consistent].observed).sum()))
            if year==2024:
                h = z.dropna(subset=['single','vv','five'])
                if len(h):
                    histories.append(dict(**key,parents=h.site.nunique(),pairs=len(h),
                                     **{k+'_hits':hit(h[k],h.observed).sum()
                                        for k in ['single','vv','five','soil']}))
    save(scores,'scores')
    save(networks,'networks')
    save(checks,'passes')
    save(histories,'duration')
    selected = pd.DataFrame(scores).query("group=='combined' and reference=='matched'")
    print(selected[['year','scope','parents','eligible','pairs','s1_hits','soil_hits','difference',
                    'gain_low','gain_high']].round(4).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
