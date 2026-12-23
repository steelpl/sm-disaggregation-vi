"""Parent-weighted comparisons of unmodified, attenuated and uniform allocations."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from amplitude import OUT, MOM, UNIT, N, loss, interval, parent_moments, resample, save

PAIRS = [('scaled','M1'),('scaled','M2'),('scaled','uniform'),('M1','uniform'),
         ('M2','M1'),('M2','uniform'),('half','M1'),('half','uniform'),
         ('other_networks','M1'),('other_networks','uniform')]


def sample_means(g):
    if g.metric.iloc[0]=='storm':
        return g.groupby('cell')[MOM].mean()
    return parent_moments(g)


def weights(n):
    return np.random.default_rng(20261223).multinomial(n,np.full(n,1/n),size=N)/n


def errors(m,a,other=None):
    return dict(uniform=m[...,0],M1=m[...,4],M2=m[...,3],scaled=loss(m,a),
                half=loss(m,.5),other_networks=loss(m,other) if other is not None else None)


def evaluate(g,a,network_fit,label):
    means = sample_means(g)
    n = len(means)
    m = means.to_numpy()
    net = g.groupby('cell').network.first().reindex(means.index)
    coef = net.map(network_fit).to_numpy()
    e = pd.DataFrame(errors(m,a,coef),index=means.index)
    assert np.isfinite(e.to_numpy()).all() and e.min().min()>=-1.e-14
    v = e.mean()
    w = weights(n)
    trials = dict(zip(e.columns,(w@e.to_numpy()).T))
    spatial = g.scale.iloc[0]!='point'
    meta = dict(sample=label,metric=g.metric.iloc[0],scale=g.scale.iloc[0],
                parents=n,networks=net.nunique(),units=len(g[UNIT].drop_duplicates()),
                unit_days=len(g),station_days=g.station_days.sum(),
                pixel_days=g.pixel_days.sum() if spatial else np.nan)
    rows = []
    for name,ref in PAIRS:
        z = 1-trials[name]/trials[ref]
        lo,hi = interval(z,n)
        rows.append(dict(**meta,method=name,reference=ref,rmse=np.sqrt(v[name]),
                         reference_rmse=np.sqrt(v[ref]),skill=1-v[name]/v[ref],
                         lo=lo,hi=hi,improved=(e[name]<e[ref]-1.e-14).sum()))
    return rows,e


def nested(g,b):
    """Conditional on the one Texas site, draw days, refit and draw test parents."""
    out = []
    for length in (7,30,60):
        with np.load(b/'texas_private.npz') as z:
            coef = z['block'+str(length)]
        sample = []
        for _,c in g.groupby('cell'):
            years = []
            for _,s in c.groupby('year'):
                years.append(np.mean([resample(t,length) for _,t in s.groupby('tile')],axis=0))
            sample.append(np.mean(years,axis=0))
        w = weights(len(sample))
        d = np.einsum('bt,tbk->bk',w,np.stack(sample))
        e = errors(d,coef)
        for name,ref in PAIRS[:6]:
            ratios = 1-e[name]/e[ref]
            lo,hi = interval(ratios)
            out.append(dict(block_days=length,method=name,reference=ref,lo=lo,hi=hi,
                            valid=np.isfinite(ratios).sum()))
    return out


def main(b):
    with np.load(b/'texas_private.npz') as f:
        a = float(f['alpha'])
    coefs = pd.read_csv(OUT/'network_fit.csv').set_index('excluded_network').alpha
    t = pd.read_csv(b/'test_private.csv.gz',converters={k:float for k in MOM})
    summary,omits,by_cell,parts = [],[],[],[]
    for (kind,scale),g in t.groupby(['metric','scale']):
        for name,u in [('expanded',g),('complete',g[g.status=='complete']),
                       ('omit89184',g[g.cell!=89184]),('2023',g[g.year==2023]),
                       ('2024',g[g.year==2024])]:
            if not u.empty:
                records,e = evaluate(u,a,coefs,name)
                summary.extend(records)
        if kind!='level' or scale!='local2':
            continue
        save('joint_bootstrap',nested(g,b))
        _,e = evaluate(g,a,coefs,'expanded')
        net = g.groupby('cell').network.first()
        for cell in e.index:
            p = e.loc[cell]
            by_cell.append(dict(cell=cell,network=net[cell],days=(g.cell==cell).sum(),
                                **{k:np.sqrt(v) for k,v in p.items()}))
            v = e.drop(cell).mean()
            omits.append(dict(removed=cell,**{f'vs_{k}':1-v.scaled/v[k] for k in ['M1','M2','uniform']}))
        for netname,h in g.groupby('network'):
            records,_ = evaluate(h,a,coefs,netname)
            parts.extend(records)
        # Contrast covariance and power explain the difference from uniform.
        av = sample_means(g).mean()
        rows = []
        for label,k in [('M1',1.),('scaled',a),('half',.5)]:
            signal,xy,xx = av.signal,av.cross,av.power
            benefit = 2*k*xy/signal
            penalty = k*k*xx/signal
            assert abs(benefit-penalty-(1-e[label].mean()/signal))<1.e-11
            rows.append(dict(method=label,alpha=k,observed_rms=np.sqrt(signal),
                             estimate_rms=k*np.sqrt(xx),corr=xy/np.sqrt(xx*signal) if k>0 else np.nan,
                             covariance_term=benefit,power_term=penalty,vs_uniform=benefit-penalty))
        save('amplitude',rows)
    save('summary',summary)
    save('omissions',omits)
    save('parents',by_cell)
    save('network',parts)
    print('Weighted scores and paired intervals complete')


if __name__=='__main__':
    main(Path(sys.argv[1]))
