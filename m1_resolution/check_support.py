"""Check the station split by direct enumeration and alternative location choices."""
from itertools import product
from pathlib import Path
import sys
import numpy as np
import pandas as pd

from maps import save
from inference import draws
from support import candidates, select, moments, model_errors


def controls():
    day = np.arange(60)%2
    v = np.array([day,day,1-day,1-day],float)
    assert moments(v)['same']==1 and moments(v)['random']==.5
    assert moments(v[:,::2])['random']==1
    assert moments(v*0)['same']==.5 and moments(v*0)['power']==0
    assert moments(v[[0,2,1,3]])['same']==.25
    q = model_errors(v,0,v[0]-v[2])
    assert q['live']==0 and q['prior']==1
    valid = np.ones((5,60),bool)
    valid[0,0] = False
    left,right = np.array([[0,1],[1,2]]),np.array([[3,4]])
    points,keep = select(valid,left,right)
    assert keep.sum()==60 and list(points)==[1,2,3,4]
    assert select(valid,left[:1],right)[1].sum()==59


def agreement(x,y):
    # Direct all-date product rather than multiplication of marginal means.
    cross = (np.sign(x)[:,None]*np.sign(y)[None,:]+1)/2
    matched = cross.diagonal().mean()
    off = (cross.sum()-cross.trace())/(cross.size-len(x))
    return np.array([matched,cross.mean(),off])


def alternative(v):
    left,right = v[:2],v[2:]
    samples = [(left[0]-right[j],left[1]-right[1-j]) for j in range(2)]
    score = np.mean([agreement(x,y) for x,y in samples],axis=0)
    centred = np.mean([agreement(x-x.mean(),y-y.mean()) for x,y in samples],axis=0)
    return np.r_[score,centred[:2]]


def prospective(v):
    # Exploratory. Use the first 30 valid mornings for a fixed reference.
    test = v[:,30:]
    raw = alternative(test)
    recentred = alternative(test-v[:,:30].mean(1,keepdims=True))
    return dict(test_same=raw[0],test_null=raw[1],test_centered=recentred[0],test_centered_null=recentred[1])


def main(root):
    controls()
    rows = []
    numbers = 0
    for f in sorted((root/'scale_support'/'parents').glob('*.npz')):
        net,cell = f.stem.rsplit('_',1)
        with np.load(f) as a:
            px,obs = a['px'],a['v']
        for band in ['1','3','9']:
            for block,i,j,l,r in candidates(px,band):
                for yr,v in enumerate(obs.transpose(1,0,2),2015):
                    valid = np.isfinite(v)
                    p,days = select(valid,l,r)
                    # Lookup all fixed quartets by actual intersection of four date sets.
                    sets = [set(np.flatnonzero(d)) for d in valid]
                    best = -1
                    scores = []
                    for left,right in product(l,r):
                        keys = np.r_[left,right]
                        use = sorted(set.intersection(*(sets[k] for k in keys)))
                        if len(use)>best:
                            best = len(use)
                            winner = keys
                        if len(use)>=60:
                            scores.append(alternative(v[keys][:,use]))
                    assert best==days.sum() and np.array_equal(winner,p)
                    if best<60:
                        continue
                    numbers += len(scores)
                    chosen = alternative(v[p][:,days])
                    direct = moments(v[p][:,days])
                    np.testing.assert_allclose(chosen[:2],[direct['same'],direct['random']],atol=1e-14)
                    avg = np.mean(scores,axis=0)
                    rows.append(dict(cell=int(cell),year=yr,group=block,band=band,days=best,
                                 choices=len(scores),**prospective(v[p][:,days]),same=chosen[0],random=chosen[1],off=chosen[2],
                                 centered=chosen[3],centered_random=chosen[4],
                                 all_same=avg[0],all_random=avg[1]))
    x = pd.DataFrame(rows)
    ref = pd.read_csv(Path(__file__).parent/'results/split_reference.csv',dtype={'band':str})
    out,chronology = [],[]
    for band,t in x.groupby('band'):
        row = ref[(ref.band==band)&(ref['sample']=='all')].iloc[0]
        m = t.groupby(['cell','year','group']).mean(numeric_only=True)
        m = m.groupby(level=[0,1]).mean().groupby(level=0).mean()
        z = m.mean()
        np.testing.assert_allclose([len(m),len(t),t.days.sum(),z.same,z.random],
                                   [row.parents,row.pair_summers,row.pair_days,row.same,row.random],
                                   rtol=0,atol=1e-11)
        diff = m.same-m.random
        omit = (diff.sum()-diff)/(len(m)-1)
        desc = dict(band=band,parents=len(m),test_pair_days=t.days.sum()-30*len(t),
                    raw_test=z.test_same,raw_null=z.test_null,adjusted=z.test_centered,
                    adjusted_null=z.test_centered_null)
        for name,d in [('full',m.centered-m.centered_random),('raw',m.test_same-m.test_null),
                       ('adjusted',m.test_centered-m.test_centered_null),
                       ('change',m.test_centered-m.test_centered_null-m.test_same+m.test_null)]:
            desc[name+'_extra'] = d.mean()
            desc[name+'_positive'] = (d>0).sum()
            if len(m)>=6:
                desc[name+'_lo'],desc[name+'_hi'] = np.quantile(draws(len(m))@d.to_numpy(),[.025,.975])
        chronology.append(desc)
        out.append(dict(band=band,parents=len(m),choices=t.choices.sum(),extra=z.same-z.random,
                   no_same_day=z.same-z.off,all_choices=z.all_same-z.all_random,
                   centered=z.centered,centered_null=z.centered_random,
                   omitted_low=omit.min(),omitted_high=omit.max()))
    save('split_checks',out)
    save('split_timing',chronology)
    print(pd.DataFrame(chronology).round(6).to_string(index=False))
    print(pd.DataFrame(out).to_string(index=False))
    print(len(rows),'selected pairs and summers,',numbers,'eligible quartets checked')


if __name__=='__main__':
    import support
    import plot_support
    if not __debug__:
        raise RuntimeError('Use standard Python mode to keep the numerical checks enabled')
    base = Path(sys.argv[1])
    support.main(base)
    main(base)
    plot_support.main()
