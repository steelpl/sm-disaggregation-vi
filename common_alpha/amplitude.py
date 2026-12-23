"""Helpers for training and scoring one spatial multiplier on matched supports."""
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
TRANSFER = HERE.parent/'m2_transfer'
sys.path.insert(0,str(TRANSFER))
from archive import DATES
from screen import summer

N = 5000
TEXAS = 101218
MOM = ['signal','cross','power','M2','M1']
UNIT = ['cell','year','tile']


def save(name,rows):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/f'{name}.csv',index=False,float_format='%.12g')


def slopes(m):
    a = np.asarray(m)
    raw = a[...,1]/a[...,2]
    return raw,np.clip(raw,0,1)


def loss(m,alpha):
    a = np.asarray(m)
    return a[...,0]-2*alpha*a[...,1]+alpha**2*a[...,2]


def profile(x,y,z):
    # X is the M1 departure, Y the observed departure and Z the M2 departure.
    r = pd.DataFrame(dict(signal=y*y,cross=x*y,power=x*x,M2=(z-y)**2,M1=(x-y)**2))
    np.testing.assert_allclose(loss(r[MOM],1),r.M1,atol=2.e-16,rtol=0)
    return r


def spatial(frame,scale='local2',minimum=60):
    # One row per pixel-day after combining collocated stations.
    cols = ['observed','m1','z1']
    g = frame.groupby(['day','pixel'],as_index=False)[cols].mean()
    g['tile'] = (g.pixel//324*4+g.pixel%36//9) if scale!='parent' else -1
    keys = ['day','tile']
    g = g[g.groupby(keys).pixel.transform('size') >= (2 if scale=='local2' else 3)]
    g = g[g.groupby('tile').day.transform('nunique')>=minimum]
    h = g[cols]-g.groupby(keys)[cols].transform('mean')
    t = profile(h.m1,h.observed,h.z1)
    t[keys] = g[keys]
    v = t.groupby(keys,as_index=False)[MOM].mean()
    v['pixel_days'] = g.groupby(keys).size().to_numpy()
    q = frame.groupby(['day','pixel']).size()
    v['station_days'] = (g.assign(k=q.reindex(pd.MultiIndex.from_frame(g[['day','pixel']])).values)
                         .groupby(keys).k.sum().to_numpy())
    return v


def parent_moments(t):
    return (t.groupby(UNIT)[MOM].mean().groupby(level=[0,1]).mean().groupby(level=0).mean())


@lru_cache(None)
def blocks(year,length=30):
    # Circular blocks on the full June-September calendar, common across locations.
    rng = np.random.default_rng(210712+year)
    starts = rng.integers(122,size=(N,(121+length)//length))
    k = ((starts[:,:,None]+np.arange(length))%122).reshape(N,-1)[:,:122]
    w = np.zeros((N,122))
    np.add.at(w,(np.arange(N)[:,None],k),1.)
    return w


def resample(group,length=30):
    w = blocks(int(group.year.iloc[0]),length)[:,group.day.to_numpy(dtype=int)]
    denom = w.sum(axis=1,keepdims=True)
    return (w@group[MOM].to_numpy())/np.where(denom>0,denom,np.nan)


def interval(x,parents=None):
    valid = x[np.isfinite(x)]
    if len(valid)<.8*N or (parents is not None and parents<4):
        return np.nan,np.nan
    return tuple(np.quantile(valid,[.025,.975]))


def depth_table():
    tab = pd.read_csv(TRANSFER/'results'/'depth.csv')
    return tab[tab.status.isin(['complete','supplement'])].copy()
