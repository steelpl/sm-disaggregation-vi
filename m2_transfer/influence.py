"""Exploratory spatial sensitivity. No changes to the fitted model or main samples."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from archive import save
from compare import MODELS, PAIRS, metrics, pool, reps


def main(b):
    a = pd.read_csv(b/'units_private.csv')
    a = a[(a.map_set=='complete')&a.metric.isin(['level','anomaly'])]
    d = dict(tuple(pd.read_csv(b/'daily_private.csv.gz').groupby('id')))
    boot = reps(a,d,30)
    results, impact = [],[]
    for (target,scale),g in a.groupby(['metric','scale']):
        cells = np.sort(g.cell.unique())
        means = []
        for c in cells:
            x = g[g.cell==c]
            r = pool(x,boot)
            means.append(np.stack([r[key] for key in MODELS],axis=1))
        cube = np.stack(means)
        n = len(cells)
        rng = np.random.default_rng(20261223)
        # All selected sites share the same temporal draw for a given replicate.
        choice = rng.integers(n,size=(5000,n))
        draw = cube[choice,np.arange(1,5001)[:,None]].mean(axis=1)
        values = np.vstack([cube[:,0].mean(0),draw])
        scores = dict(zip(MODELS,values.T))
        for m,ref in PAIRS[:2]:
            j,k = MODELS.index(m),MODELS.index(ref)
            tag = dict(metric=target,scale=scale,parents=n)
            base, new = cube[:,0,k],cube[:,0,j]
            site_skills = 1-new/base
            results.append(dict(**tag,median_parent_skill=np.median(site_skills),
                                **metrics(m,ref,scores)))
            for ix,c in enumerate(cells):
                rest = pool(g[g.cell!=c],boot)
                contribution = (base[ix]-new[ix])/base.sum()
                r = metrics(m,ref,rest)
                row = dict(**tag,cell=c,method=m,reference=ref,parent_contribution=contribution,
                           remaining_skill=r['skill'],remaining_lo=r['lo'],remaining_hi=r['hi'])
                if target=='level':
                    q = g[g.cell==c]
                    for term in ('mean','vary'):
                        u,v = [q.groupby('year')[name+'_'+term].mean().mean() for name in (ref,m)]
                        row[term+'_contribution'] = (u-v)/base.sum()
                impact.append(row)
    save('location_resampling',results)
    save('influence',impact)
    print('Computed spatial sensitivity with 5000 joint draws')


if __name__=='__main__':
    main(Path(sys.argv[1]))
