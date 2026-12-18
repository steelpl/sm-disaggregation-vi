"""Numerical and independence checks for the archived Texas experiment."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from rain import OUT
from events import read, windows
from transfer_tx import predict


def verify(base):
    a,rain=read(base)
    assert rain.shape==(676,1296) and np.isfinite(rain).all()
    assert np.sum(np.isfinite(a['y']))==22138
    g=pd.read_csv(base/'events_private.csv.gz').query("case=='primary'")
    assert len(g)==576 and g.k.count()==443
    assert (np.diff(sorted(g.event.unique()))>=5).all()
    byevent={idx:(t,end) for idx,t,end in windows(rain)}
    assert set(g.event)==set(byevent)
    # Compare every retained fit to a dense independent profile search.
    grid=np.geomspace(.0001,4.,3001)
    for row in g.itertuples():
        t,end=byevent[row.event]
        assert rain[t,row.pixel]>5 and np.max(rain[t+1:end+1,row.pixel])<=2
        v=a['v3'][8*t:8*end+1,row.sid]
        np.testing.assert_allclose([v[0],v[0]-v[32]],[row.theta0,row.loss4],atol=1.e-12)
        if not np.isfinite(row.k):
            continue
        valid=np.isfinite(v)
        u=np.arange(len(v))[valid]/8.
        v=v[valid]
        sse=(1-row.r2)*np.sum((v-v.mean())**2)
        z=np.exp(-grid[:,None]*u)
        y=v-z*v[0]
        f=np.clip(((1-z)*y).sum(1)/((1-z)**2).sum(1),0.,min(v))
        assert sse<=np.min(((y-f[:,None]*(1-z))**2).sum(1))+1.e-10
    print('Grid check of all accepted recession fits passed')
    # Perturb every validation value without changing the membership mask.
    # No prediction, including those for other areas, may change.
    archive=pd.read_csv(base/'pred_private.csv.gz')
    tab=pd.read_csv(OUT/'transfer.csv')
    for target in ['theta0','k','logk','loss4']:
        h=g.copy()
        mask=h.year==2022
        h.loc[mask,target]=h.loc[mask,target]*-3+7
        test=predict(h,target)
        orig=archive[archive.target==target]
        keys=['event','pixel']
        old=orig.sort_values(keys)
        new=test.sort_values(keys)
        np.testing.assert_array_equal(old[keys].values,new[keys].values)
        cols=['land','rain','soil','terrain','vegetation','combined','site_history']
        np.testing.assert_allclose(old[cols],new[cols],atol=1.e-12,rtol=0)
        for scope in ['parent','local']:
            loss=[]
            for _,u in orig.groupby('event'):
                errors=[]
                for z in ([u] if scope=='parent' else [q for _,q in u.groupby('tile')]):
                    if len(z)<2:continue
                    pairs=np.triu_indices(len(z),1)
                    x=np.column_stack([z.value,z.combined-z.value])
                    errors.append(((x[pairs[0]]-x[pairs[1]])**2).sum(0)/len(z)**2)
                if errors:loss.append(np.mean(errors,axis=0))
            ref,mse=np.mean(loss,axis=0)
            row=tab[(tab.scope==scope)&(tab.target==target)&(tab.method=='combined')&(tab.reference=='zero')].iloc[0]
            np.testing.assert_allclose([row.skill,row.rmse,row.events],[1-mse/ref,np.sqrt(mse),len(loss)],atol=1.e-9)
    print('Held-out label perturbation and pairwise checks passed')
    daily=pd.read_csv(base/'parent_days_private.csv').pivot(index='event',columns='lag',values=['merged','ground'])
    e=(daily.merged-daily.ground).iloc[:,:5].values
    A=pd.read_csv(OUT/'anchor.csv').query("sample=='both' and method=='merged'").set_index('measure')
    np.testing.assert_allclose(A.loc[['level_d1_4','loss4','change'],'rmse'],
        [np.sqrt((e[:,1:]**2).mean()),np.sqrt(((e[:,0]-e[:,4])**2).mean()),
         np.sqrt((np.diff(e,axis=1)**2).mean())],atol=1.e-9)
    c=pd.read_csv(OUT/'clock_switch.csv').query("clock=='matched' and method=='merged' and sample=='all'").iloc[0]
    d=pd.read_csv(OUT/'step_pairs.csv').iloc[0]
    np.testing.assert_allclose([c.delta,c.lo,c.hi],[d.difference,d.lo,d.hi],atol=1.e-9)
    private={'lat','lon','latitude','longitude','sid','pixel','tile','station','site','event','date','stamp','i','j'}
    for file in OUT.glob('*.csv'):
        assert private.isdisjoint(pd.read_csv(file,nrows=0).columns)
    print('Event comparison, sign conventions and aggregate headers passed')


if __name__=='__main__':
    verify(Path(sys.argv[1]))
