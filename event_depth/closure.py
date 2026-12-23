"""Last resort for exactly one missing six-hour bin inside a complete 24 h total."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from six_hour import TIMES,save


def main(b):
    old = b.parent/'m2_transfer'
    cells = sorted(pd.read_csv(old/'inventory_private.csv').cell.unique())
    rows = []
    for c in cells:
        with np.load(old/f'rain_{c}_private.npz') as s:
            dates = pd.to_datetime(s['dates'].astype(str),format='%Y%m%d')+pd.Timedelta(hours=11)
            totals = s['rain'].astype(float)
        for year,ends in TIMES.items():
            f = b/f'rain_{c}_{year}_private.npz'
            if not f.exists():
                continue
            with np.load(f) as z:
                x,p = z['rain'],z['periods']
            changed = False
            for i in np.where(p==0)[0]:
                j = np.searchsorted(dates,ends[i])
                if j>=len(dates):
                    continue
                days = ends.get_indexer(pd.date_range(end=dates[j],periods=4,freq='6h'))
                if days.min()<0 or (p[days]==0).sum()!=1:
                    continue
                other = days[days!=i]
                value = totals[j]-x[other].astype(float).sum(0)
                if not np.isfinite(value).all() or value.min() < -1.e-4:
                    continue
                x[i] = np.maximum(0,value)
                p[i] = -1
                changed = True
            if changed:
                np.savez_compressed(f,rain=x,periods=p)
            rows.append(dict(cell=c,year=year,intervals=len(p),direct=sum(p==1),three_hour=sum(p==2),
                             one_hour=sum(p==6),by_difference=sum(p==-1),missing=sum(p==0)))
    save('coverage',rows)
    print(pd.DataFrame(rows).groupby('year')[['direct','three_hour','one_hour','by_difference','missing']].min())


if __name__=='__main__':
    main(Path(sys.argv[1]))
