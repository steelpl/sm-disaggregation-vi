"""Exploratory tests of pairing initial conditions and drydown responses."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from events import read, windows, OUT, DATES
from parent_tx import samples
from clock_tx import wbm
from repeat import frame, repeat_stat, cor, NBOOT
from transfer_tx import interval


def anchor(base,prod):
    a,p=read(base)
    w,_=wbm(prod,a)
    records=[]
    for idx,t,end in windows(p):
        y,_=samples(a,t,end,'pixels')
        m=a['sm'][t:end+1]
        physical=w[t:end+1]
        mixed=m[0]+physical-physical[0]
        assert np.isclose(mixed[0],m[0])
        np.testing.assert_allclose(np.diff(mixed),np.diff(physical),atol=1.e-12)
        for name,h in [('merged',m),('WBM',physical),('anchored',mixed),('unchanged',m[0]+0.*physical)]:
            e=h-y
            records.append(dict(event=idx,year=DATES[t].year,month=DATES[t].month,
                   method=name,start_filled=a['flag'][t]==2,level_d1_4=np.mean(e[1:5]**2),
                   loss4=(e[0]-e[4])**2,change=np.mean(np.diff(e[:5])**2),
                   decline_d1_4=np.mean((e[0]-e[1:5])**2),level_rest=np.mean(e[1:]**2),
                   minimum=h.min(),maximum=h.max()))
    scores=pd.DataFrame(records)
    scores.to_csv(base/'anchor_private.csv',index=False)
    result=[]
    for label,g in [('both',scores),('2021',scores[scores.year==2021]),('2022',scores[scores.year==2022]),
                    ('later',scores[(scores.year==2022)&(scores.month>5)]),
                    ('native_start',scores[~scores.start_filled]),('filled_start',scores[scores.start_filled])]:
        for key in ['level_d1_4','loss4','decline_d1_4','change','level_rest']:
            v=g.pivot(index='event',columns='method',values=key)
            for name in v.columns:
                res=interval(v[name],v.merged)
                result.append(dict(sample=label,measure=key,method=name,events=len(v),**res))
    tab=pd.DataFrame(result)
    print('Raw range of anchored diagnostic',scores[scores.method=='anchored'].minimum.min(),
          scores[scores.method=='anchored'].maximum.max())
    tab.to_csv(OUT/'anchor.csv',index=False,float_format='%.10g')
    print(tab.query("sample in ['both','2022'] and method=='anchored'").round(5).to_string(index=False))


def joint(base):
    a,_=read(base)
    z=pd.read_csv(base/'events_private.csv.gz')
    g=z[z.case=='primary'].copy()
    g['typical']=a['typical'][g.sid.to_numpy()]
    g['depart']=g.theta0-g.typical
    eligible=g[g.typical.notna()]
    rows=[]
    for side,subset,target in [('same_support',eligible,'theta0'),('remove_2020_median',eligible,'depart'),
                        ('k_passing',g.dropna(subset=['k']),'theta0'),
                        ('free_asymptote',g[g.boundary==0],'k')]:
        for scope in ['parent','local']:
            x=frame(subset,target,scope)
            stats,_=repeat_stat(x,boot=True)
            rows.append(dict(check=side,scope=scope,target=target,**stats))
    rep=pd.DataFrame(rows)
    rep.to_csv(OUT/'repeat_checks.csv',index=False,float_format='%.10g')
    print(rep.round(4).to_string(index=False))
    # Assess the two BRF parameters on exactly the same station-event pairs.
    pair=g.dropna(subset=['k']).groupby(['year','event','tile','pixel'],as_index=False)[
            ['theta0','k','logk','loss4']].mean()
    rows=[]
    for year,d in pair.groupby('year'):
        for scope in ['parent','local']:
            by=['event'] if scope=='parent' else ['event','tile']
            sub=d[d.groupby(by).pixel.transform('size')>=(6 if scope=='parent' else 2)]
            x=sub[['theta0','k','logk','loss4']]-sub.groupby(by)[['theta0','k','logk','loss4']].transform('mean')
            for key in ('k','logk','loss4'):
                m=pd.DataFrame({'xx':x.theta0**2,'xy':x.theta0*x[key],'yy':x[key]**2})
                m[by]=sub[by]
                v=m.groupby(by).mean().groupby('event').mean().values
                def stat(q):
                    return q[...,1]/np.sqrt(q[...,0]*q[...,2])
                rng=np.random.default_rng(20261218)
                draws=rng.integers(len(v),size=(NBOOT,len(v)))
                lo,hi=np.quantile(stat(v[draws].mean(1)),[.025,.975])
                rows.append(dict(year=year,scope=scope,first='theta0',second=key,samples=len(x),
                     events=len(v),r=stat(v.mean(0)),lo=lo,hi=hi))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'joint.csv',index=False,float_format='%.10g')
    print(df[df.second=='k'].round(4).to_string(index=False))


if __name__=='__main__':
    anchor(Path(sys.argv[1]),Path(sys.argv[2]))
    joint(Path(sys.argv[1]))
