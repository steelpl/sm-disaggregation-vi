"""Exploratory five-day reconstructions. No outcome is read to define the curves."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from stations import OUT
from predict import cols,H
from score import data,main_panel,weights,support,save

NAMES=['raw','flat','typical','brf_shape','rate_shape','wbm_shape','gap_shape','gap_flat']
TESTS=[('flat','raw'),('typical','raw'),('brf_shape','raw'),('rate_shape','raw'),
       ('wbm_shape','raw'),('wbm_shape','flat'),('wbm_shape','typical'),
       ('wbm_shape','brf_shape'),('gap_shape','raw'),('gap_shape','gap_flat')]


def center(raw,shape,mask):
    """Project onto fixed sum and nonnegative values for the free coordinates."""
    total=(raw*mask).sum(1,keepdims=True)
    free=mask.copy()
    for _ in range(H+1):
        offset=(total-(shape*free).sum(1,keepdims=True))/np.maximum(1,free.sum(1,keepdims=True))
        z=np.where(free,shape+offset,0.)
        if (z>=0).all():break
        free&=z>=0
    y=np.where(mask,z,raw)
    np.testing.assert_allclose(y.sum(1),raw.sum(1),atol=1.e-10,rtol=0)
    np.testing.assert_array_equal(y[~mask],raw[~mask])
    assert y.min()>=0 and y.max()<=1.
    return y


def curves(d,history):
    raw=d[cols('m')].values
    wbm=d[cols('w')].values
    free=np.ones_like(raw,dtype=bool)
    fill=d[cols('s')].values==2
    typical=np.empty_like(raw)
    # A single mean change profile from other networks, with the entire
    # target footprint and its 108 km surroundings excluded.
    from brf import distances
    for n,net in d.groupby('network'):
        donors=history[(history.network!=n)&~history.cell.isin(net.cell)]
        donors=donors.groupby(['network','cell'],as_index=False)[['lat','lon',*cols('g')]].mean()
        for _,p in net.groupby('cell'):
            i=p.iloc[0]
            x=donors[distances(i.lat,i.lon,donors)>=108]
            typical[d.index.get_indexer(p.index)]=x.groupby('network')[cols('g')].mean().mean().values
    return dict(raw=raw,flat=center(raw,0.*raw,free),typical=center(raw,typical,free),
        brf_shape=center(raw,d[cols('brf_')].values,free),
        rate_shape=center(raw,d[cols('rate_only_')].values,free),
        wbm_shape=center(raw,wbm,free),gap_shape=center(raw,wbm,fill),gap_flat=center(raw,0.*raw,fill))


def metrics(pred,g):
    e=pred-g
    return {'level':np.mean(e[:,1:]**2,axis=1),'full_level':np.mean(e**2,axis=1),
            'decline4':(e[:,0]-e[:,4])**2,'change':np.mean(np.diff(e,axis=1)**2,axis=1),
            'theta0':e[:,0]**2}


def compare(d,p,tag,draw=True):
    pred={m:x[d.index] for m,x in p.items()}
    g=d[cols('g')].values
    losses={m:metrics(x,g) for m,x in pred.items()}
    w=weights(d,draw=draw)
    rows=[]
    for metric in losses['raw']:
        a=pd.DataFrame({m:v[metric] for m,v in losses.items()},index=d.index)
        score=w@a.groupby([d.network,d.cell]).mean().values
        for name,ref in TESTS:
            x=score[:,NAMES.index(name)]
            y=score[:,NAMES.index(ref)]
            skill=1-x/y
            lo,hi=np.quantile(skill[1:],[.025,.975]) if draw else [np.nan,np.nan]
            rows.append(dict(sample=tag,**support(d),method=name,reference=ref,metric=metric,
                    rmse=np.sqrt(x[0]),ref_rmse=np.sqrt(y[0]),skill=skill[0],lo=lo,hi=hi))
    return rows


def main(base):
    z=pd.read_csv(base/'events_private.csv.gz')
    allstats=[]
    for case,clock in [('primary','previous'),('production','production')]:
        tr=z[(z.year<=2022)&(z.clock==clock)&z.warm]
        d=main_panel(data(base,case)).reset_index(drop=True)
        p=curves(d,tr)
        allstats.extend(compare(d,p,case))
        if case!='primary':continue
        assert list(p)==NAMES
        np.savez_compressed(base/'centred_private.npz',**p)
        stats=[]
        for n,net in d.groupby('network'):
            stats.extend(compare(net,p,n,False))
        save(pd.DataFrame(stats).drop(columns=['lo','hi']),'shape_networks')
        for key,h in [('2023',d[d.year==2023]),('2024',d[d.year==2024]),
              ('active',d[d.mok]),('inactive',d[~d.mok]),('native_start',d[d.flag0==1]),
              ('gap_start',d[d.flag0==2]),('no_SNOTEL',d[d.network!='SNOTEL'])]:
            allstats.extend(compare(h,p,key))
    df=pd.DataFrame(allstats)
    save(df[df['sample']=='primary'],'shapes')
    keep=df.method.isin(['brf_shape','wbm_shape','gap_shape'])&df.reference.isin(['raw','typical'])
    save(df[(df['sample']!='primary')&keep],'shape_sensitivity')
    print(df[df['sample']=='primary'].pivot(index=['method','reference'],columns='metric',values='skill').round(4).to_string())
    print(df.query("sample=='primary' and method in ['wbm_shape','gap_shape','brf_shape'] and reference=='raw'").round(5).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
