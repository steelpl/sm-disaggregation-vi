"""Measure repetition of SMAP spatial structure. No history enters blind estimates."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from models import data, centered, constrain, DATES, OUT, SITES


def run(base):
    d=data(base)
    prep=[]
    for i in range(len(SITES),len(d['table'])):
        ok=d['valid'][i]
        before=centered(d['sm'][i,ok&(DATES.year<2023)]).mean(0)
        x=d['sm'][i,ok&(DATES.year>=2023)]
        y=centered(x)
        after=y.mean(0)
        r=np.corrcoef(before,after)[0,1] if np.ptp(before)>0 and np.ptp(after)>0 else np.nan
        p=constrain(before,x.mean(1),d['phi'][i])
        prep.append(dict(region=d['table'].region.iloc[i],r=r,mse=np.mean((y-p)**2),
                         stable=np.mean(after**2),energy=np.mean(y**2)))
    df=pd.DataFrame(prep)
    rows=[]
    for g,sub in [('ALL_BLOCKS',df),*df.groupby('region')]:
        rows.append(dict(scope=g,blocks=len(sub),defined=sub.r.count(),median_r=sub.r.median(),
             q25=sub.r.quantile(.25),q75=sub.r.quantile(.75),negative=(sub.r<0).sum(),
             static_share=sub.stable.mean()/sub.energy.mean(),history_skill=1-sub.mse.mean()/sub.energy.mean()))
    avg=df.groupby('region')[['mse','stable','energy']].mean().mean()
    rows.append(dict(scope='REGION_MEAN',blocks=len(df),static_share=avg.stable/avg.energy,
                     history_skill=1-avg.mse/avg.energy))
    out=pd.DataFrame(rows)
    print(out.round(5).to_string(index=False))
    out.to_csv(OUT/'persistence.csv',index=False,float_format='%.10g')


if __name__=='__main__':
    run(Path(sys.argv[1]))
