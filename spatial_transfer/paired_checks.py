"""Paired weather contrasts and removal of one HLS test site at a time."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from sites import NEW, OUT


def checks(base):
    bg=pd.read_csv(base/'metrics_by_block.csv.gz', keep_default_na=False)
    wet=set(bg[bg.subset=='wet'].block)
    other=set(bg[bg.subset=='other'].block)
    common=bg[bg.block.isin(wet & other)&bg.subset.isin(['wet','other'])]
    rows=[]
    for sub,g in common.groupby('subset'):
        x=g.groupby(['region','method']).mse.mean().groupby('method').mean()
        for k,a in x.items():
            rows.append(dict(subset=sub,method=k,blocks=g.block.nunique(),days=g[g.method==k].days.sum(),
               spatial_rmse=np.sqrt(a),skill=1-a/x.uniform,skill_vs_static=1-a/x.static))
    weather=pd.DataFrame(rows)
    weather.to_csv(OUT/'matched_weather.csv',index=False,float_format='%.9g')
    print(weather[weather.method=='static_rain'].to_string(index=False))
    q=pd.read_csv(OUT/'hls_scores.csv',keep_default_na=False)
    rows=[]
    for year in ('both','2024'):
        x=q[(q.period==year)&(q.site!='MEAN')]
        for omit in ['none',*NEW]:
            mse=x[x.site!=omit].groupby('method').mse.mean()
            for name in mse.index:
                rows.append(dict(period=year,omitted=omit,method=name,
                    skill=1-mse[name]/mse.uniform,
                    relative_to_static_rain=1-mse[name]/mse.static_rain,
                    rmse_reduction_vs_original=(1-np.sqrt(mse[name]/mse.original) if year=='2024' else np.nan)))
    s=pd.DataFrame(rows)
    s.to_csv(OUT/'leave_one_site.csv',index=False,float_format='%.9g')
    print(s[(s.method=='static_rain')|(s.method=='combined')].round(5).to_string(index=False))


if __name__=='__main__':
    checks(Path(sys.argv[1]))
