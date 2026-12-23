"""Compare apparent annual depths and relative response without a local refit."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from annual import ID,paired,annual
from statistics_ed import corr
from six_hour import save


def main(base):
    raw = pd.read_csv(base/'events_private.csv.gz')
    df = raw[(raw['mode']=='pixel')&raw.core]
    g = annual(df)
    p = paired(g)
    errors,controls = [],[]
    for name,x in [('all',g),('post',g[g.year>=2023]),('paired',p),('paired_post',p[p.year>=2023])]:
        d = x.dropna(subset=['Z','Z_past'] if name.startswith('paired') else ['Z'])
        for m in (['Z0','Z2','Z_past'] if name.startswith('paired') else ['Z0','Z2']):
            ratio = d[m]/d.Z
            errors.append(dict(test=name,model=m,n=len(d),parents=d.cell.nunique(),
                               stations=len(d[ID].drop_duplicates()),observed_median=d.Z.median(),
                               model_median=d[m].median(),median_ratio=ratio.median(),
                               median_factor=np.exp(np.log(ratio).abs().median()),
                               factor2=(np.log(ratio).abs()<=np.log(2)).mean(),
                               rho=corr(d,m,'Z')['rho']))
    for test,h in [('all',p),('post',p[p.year>=2023]),('original',paired(annual(df[df.original]))),
                   ('omit89184',p[p.cell!=89184])]:
        h = h.copy()
        h['M1'] = 1/h.Z0
        h['M2'] = 1/h.Z2
        for m in ['M1','M2','q_past']:
            controls.append(dict(test=test,model=m,**corr(h,m,'q')))
    save('depth_errors',errors)
    save('annual_predictions',controls)
    print('Compared apparent depths and prior-year gain')


if __name__=='__main__':
    main(Path(sys.argv[1]))
