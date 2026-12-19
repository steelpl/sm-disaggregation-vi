"""Exact expectations over disjoint sampling groups. Arrays are location by summer."""
from itertools import combinations
from functools import lru_cache
import numpy as np

EPS = 1.e-12
KEYS = ['same_early','same_late','within_year','repeat','replace','pooled_repeat',
        'unanimous','ties','abs_group_gap','abs_contrast','loss']


@lru_cache(None)
def selections(n,anchor,thin):
    if thin:
        i,j = np.triu_indices(n,1)
        if not anchor:
            i,j = np.r_[i,j],np.r_[j,i]
        return i,j
    rows = []
    for size in sorted({n//2,n-n//2}):
        for ix in combinations(range(n),size):
            if anchor and ix[0]!=0:
                continue
            x = np.zeros(n,dtype=bool)
            x[list(ix)] = True
            rows.append(x)
    a = np.stack(rows)
    return a,~a


def groups(values,anchor=False,thin=False):
    first,second = selections(len(values),anchor,thin)
    if thin:
        return values[first],values[second]
    return (first@values/first.sum(1,keepdims=True),
            second@values/second.sum(1,keepdims=True))


def signed(x):
    return (x>EPS).astype(np.int8)-(x< -EPS).astype(np.int8)


def evaluate(left,right,thin=False):
    # Removing the global A/B swap leaves every sign comparison unchanged.
    a,b = groups(left,anchor=True,thin=thin)
    c,d = groups(right,anchor=False,thin=thin)
    n = len(a)*len(c)
    size = max(1,400000//len(c))
    totals = np.zeros(6,dtype=np.int64)
    pooled = 0.
    magnitude = 0.
    if not thin:
        delta = left.mean(0)-right.mean(0)
        pooled = int(np.prod(signed(delta)))
        magnitude = np.abs(delta).mean()
    for start in range(0,len(a),size):
        sl = slice(start,start+size)
        def sign(x,y,j):
            return signed(x[sl,j,None]-y[None,:,j])
        a0,a1 = sign(a,c,0),sign(a,c,1)
        b0,b1 = sign(b,d,0),sign(b,d,1)
        totals[0] += (a0*b0).sum()
        totals[1] += (a1*b1).sum()
        totals[2] += (a0*a1+b0*b1).sum()
        totals[3] += (a0*b1+b0*a1).sum()
        totals[4] += np.sum((a0!=0)&(a0==b0)&(a0==a1)&(a0==b1))
        totals[5] += 4*a0.size - np.count_nonzero(a0)-np.count_nonzero(a1)-np.count_nonzero(b0)-np.count_nonzero(b1)
        if thin:
            delta = ((a[sl]+b[sl])[:,None,:]-(c+d)[None,:,:])/2
            pooled += np.prod(signed(delta),axis=2).sum()/n
            magnitude += np.abs(delta).sum()/(2*n)
    early,late = .5+.5*totals[:2]/n
    repeat,replace = .5+.25*totals[2:4]/n
    gap = (np.abs(a-b).mean()+np.abs(c-d).mean())/2
    return dict(partitions=n,same_early=early,same_late=late,within_year=(early+late)/2,
                repeat=repeat,replace=replace,pooled_repeat=.5+.5*pooled,unanimous=totals[4]/n,
                ties=totals[5]/(4*n),abs_group_gap=gap,abs_contrast=magnitude,loss=repeat-replace)


def fixed(points,vals,seed):
    # This reproducible example is archived to make daily estimates inspectable.
    # Published agreements marginalize over all partitions.
    order = np.random.default_rng(np.random.SeedSequence(seed)).permutation(len(points))
    a,b = np.array_split(order,2)
    means = np.stack([vals[a].mean(0),vals[b].mean(0)])
    assert not set(points[a])&set(points[b])
    return points[a],points[b],means
