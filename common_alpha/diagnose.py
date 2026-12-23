"""Post-evaluation error accounting. No predictions are adjusted here."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from amplitude import MOM, OUT, parent_moments, loss, save


def main(b):
    with np.load(b/'texas_private.npz') as f:
        a = float(f['alpha'])
    t = pd.read_csv(b/'test_private.csv.gz',converters={k:float for k in MOM})
    rows = []
    for (metric,scale),g in t.groupby(['metric','scale']):
        if scale=='point':
            continue
        v = (g.groupby('cell')[MOM].mean() if metric=='storm' else parent_moments(g)).mean()
        rho = v.cross/np.sqrt(v.signal*v.power)
        # Cauchy-Schwarz bound for one common multiplier, including the
        # conditional maximum squared-error reduction with an oracle slope.
        floor = v.signal*(1-rho*rho)
        assert floor<=min(v.M1,loss(v.to_numpy(),a))+1.e-12
        rows.append(dict(metric=metric,scale=scale,correlation=rho,
                         maximum_vs_uniform=rho*rho,maximum_vs_M1=1-floor/v.M1,
                         achieved_vs_M1=1-loss(v.to_numpy(),a)/v.M1))
    save('limits',rows)
    raw = pd.read_csv(b/'decomposition_private.csv')
    parts = []
    for subset,tab in [('expanded',raw),('omit89184',raw[raw.cell!=89184])]:
        comp = (tab.groupby(['cell','year','method'])[['fixed','varying']].mean()
                .groupby(level=[0,2]).mean().groupby(level=1).mean())
        full = comp.sum(axis=1)
        for method,row in comp.iterrows():
            parts.append(dict(sample=subset,method=method,rmse=np.sqrt(full[method]),
                              fixed_mse=row.fixed,varying_mse=row.varying,fixed_share=row.fixed/full[method],
                              fixed_gain_vs_M1=(comp.loc['M1','fixed']-row.fixed)/full.M1,
                              varying_gain_vs_M1=(comp.loc['M1','varying']-row.varying)/full.M1))
    save('decomposition',parts)
    print('Single-slope bound and fixed versus varying errors checked')


if __name__=='__main__':
    main(Path(sys.argv[1]))
