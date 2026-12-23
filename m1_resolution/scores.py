"""Within-block contrasts on reported children and on identical fine supports."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from maps import block,SIZES,STEPS,TEXAS,save

K = ['cell','network','year','metric']
DAY = K+['group','day']
UNIT = K+['group']
MOM = ['yy','xx','xy','mse']
COUNTS = ['children','pixel_days','station_days']


def pixel_data(b):
    t = pd.read_csv(b/'matched_private.csv.gz')
    values = ['observed']+[f'x{k}' for k in SIZES]
    z = t.groupby(K+['day','pixel'],as_index=False)
    px = z[values].mean()
    px['station_days'] = z.size()['size'].to_numpy()
    px['pixel_days'] = 1
    for k in SIZES:
        px[f'k{k}'] = block(px.pixel,k)
    return px


def child_rows(px,coarse,fine):
    # Do not weight a pixel by the number of stations in it.
    t = px.assign(group=px[f'k{coarse}'],child=px[f'k{fine}'])
    agg = {'observed':'mean','pixel_days':'sum','station_days':'sum',f'x{fine}':'first'}
    return t.groupby(DAY+['child'],as_index=False).agg(agg)


def keep(t,minimum,which=None):
    by = t.groupby(DAY)
    q = by.child.transform('size') if which is None else by[which].transform('nunique')
    h = t[q>=minimum]
    return h[h.groupby(UNIT).day.transform('nunique')>=60].copy()


def daily(t,kind,coarse,fine):
    if t.empty:
        return pd.DataFrame()
    by = t.groupby(DAY)
    y = t.observed-by['observed'].transform('mean')
    x = t[f'x{fine}']-by[f'x{fine}'].transform('mean')
    if fine==36:
        assert x.abs().max()<1.e-12
        x = x*0
    z = t[DAY+['pixel_days','station_days']].copy()
    z['yy'],z['xx'],z['xy'],z['mse'] = y*y,x*x,x*y,(x-y)**2
    out = z.groupby(DAY,as_index=False).agg({**dict.fromkeys(MOM,'mean'),'pixel_days':'sum','station_days':'sum'})
    out['children'] = by.size().to_numpy()
    np.testing.assert_allclose(out.mse,out.yy+out.xx-2*out.xy,rtol=0,atol=3.e-16)
    return out.assign(design=kind,coarse=coarse,fine=fine)


def main(b):
    px = pixel_data(b)
    tables = []
    for coarse,fine in STEPS:
        t = child_rows(px,coarse,fine)
        for name,minimum in [('nested',2),('three',3)]:
            tables.append(daily(keep(t,minimum),name,coarse,fine))
    # Reproduce the earlier non-adjacent within-9 km reference.
    tables.append(daily(keep(child_rows(px,9,1),2),'within9',9,1))
    # Sample all map resolutions at the same responding 1 km pixels.
    v = px.assign(group=0,child=px.pixel)
    for kind,minimum,field in [('common',2,'k9'),('broad',2,None),('parent3',3,None)]:
        t = keep(v,minimum,field)
        for k in SIZES:
            tables.append(daily(t,kind,36,k))
    g = pd.concat(tables,ignore_index=True)
    g['sample'] = np.where(g.cell==TEXAS,'Texas','external')
    assert not g.duplicated(DAY+['design','coarse','fine']).any()
    assert g.notna().all().all()
    g.to_csv(b/'daily_private.csv.gz',index=False)
    h = g.groupby(['sample','design','metric','coarse','fine']+['cell','network','year','group'],as_index=False)
    units = h.agg({'day':'size',**dict.fromkeys(COUNTS,'sum'),**dict.fromkeys(MOM,'mean')})
    units.to_csv(b/'units_private.csv',index=False)
    print('Matched daily comparisons',len(g),'block-summers',len(units))


if __name__=='__main__':
    main(Path(sys.argv[1]))
