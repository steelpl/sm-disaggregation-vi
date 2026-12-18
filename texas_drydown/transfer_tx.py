"""Predict contrasts at new pixels. All regression fits use 2021 only."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from rain import OUT, DATES
from repeat import frame, TARGETS, NBOOT, PRED, cor

SOIL=['sand','clay','bdod']
TERRAIN=['elevation','relief']
VI=['ndvi0','ndvi']
FEATURES={'soil':SOIL,'terrain':TERRAIN,'vegetation':VI,'land':SOIL+TERRAIN+VI,
          'rain':['rain','prior'],'combined':SOIL+TERRAIN+VI+['rain','prior']}
SEED=20261218


def weights(x):
    return 1./x.groupby('event').event.transform('size').to_numpy()/x.event.nunique()


def ridge(train,test,features,penalty=.25):
    """Centre training predictors and responses separately in each storm."""
    columns=['value',*features]
    delta=train[columns]-train.groupby('event')[columns].transform('mean')
    y=delta.value.to_numpy()
    x=delta[features].to_numpy()
    w=weights(train)
    sd=np.sqrt(w@(x*x))
    sd[sd<1.e-8]=1
    x=x/sd
    coeff=np.linalg.solve((x.T*w)@x+penalty*np.eye(x.shape[1]),x.T@(w*y))
    return test[features].to_numpy()/sd@coeff


def predict(g,target,split='tile',penalty=.25,models=FEATURES):
    x=frame(g,target)
    train=x[x.year==2021].copy()
    test=x[x.year==2022].copy()
    if test.empty or train.empty:
        return None
    # Predict departures from the common event using the same feature origin
    # across folds. Only the covariates enter this transformation.
    test[PRED]=test[PRED]-test.groupby('event')[PRED].transform('mean')
    for key,group in test.groupby(split):
        left=train[train[split]!=key].copy()
        left=left[left.groupby('event').value.transform('size')>=6]
        if left.empty:
            return None
        assert left.year.max()<group.year.min()
        assert not set(left.pixel)&set(group.pixel)
        if split=='tile':
            assert not set(left.tile)&set(group.tile)
        for name,cols in models.items():
            test.loc[group.index,name]=ridge(left,group,cols,penalty)
    assert np.isfinite(test[list(models)]).all().all()
    # Benchmark only. These pixels require historical station data.
    test['site_history']=test.pixel.map(train.groupby('pixel').anomaly.mean())
    return test


def losses(p,models,scope):
    q=p.copy()
    by=['event']
    if scope=='local':
        by=by+['tile']
        q=q[q.groupby(by).pixel.transform('size')>=2].copy()
    y=q[['value',*models]]-q.groupby(by)[['value',*models]].transform('mean')
    d=(y[models].sub(y.value,axis=0))**2
    d['zero']=y.value**2
    d[by]=q[by]
    v=d.groupby(by).mean().groupby('event').mean()
    return q,y,v


def interval(est,ref):
    n=len(est)
    assert n>0
    rng=np.random.default_rng(SEED)
    idx=rng.integers(n,size=(NBOOT,n))
    a,b=np.asarray(est),np.asarray(ref)
    vals=1-a[idx].sum(1)/np.maximum(b[idx].sum(1),1.e-20)
    return dict(skill=1-a.mean()/b.mean(),lo=np.quantile(vals,.025),hi=np.quantile(vals,.975),
                events_improved=int((a<b).sum()),rmse=np.sqrt(a.mean()),ref_rmse=np.sqrt(b.mean()))


def score(p,scope,models,ref='zero'):
    s,y,v=losses(p,models,scope)
    if v.empty:
        return []
    rows=[]
    for key in models:
        if key==ref:
            continue
        rows.append(dict(scope=scope,method=key,reference=ref,events=len(v),samples=len(s),
                  pixels=s.pixel.nunique(),areas=s.tile.nunique(),r=cor(y.value,y[key]),
                  **interval(v[key],v[ref])))
    return rows


def run(base):
    z=pd.read_csv(base/'events_private.csv.gz')
    main=z[z.case=='primary']
    out=[]
    archive=[]
    for case in ['primary','early_cutoff','delayed','fixed4','hist_floor','daily',
                 'warm','strict','uniform','leave_pixel','stronger','weaker','interior']:
        g=main if case in ('leave_pixel','weaker','stronger','interior') else z[z.case==case]
        if case=='interior':
            g=g.assign(k=g.k.where(g.boundary==0),logk=g.logk.where(g.boundary==0))
        split='pixel' if case=='leave_pixel' else 'tile'
        penalty={'stronger':1.,'weaker':.05}.get(case,.25)
        for target in TARGETS:
            if target in ('theta0','loss4') and case in ('hist_floor','daily','strict','interior'):
                continue
            methods=FEATURES if case=='primary' else {k:FEATURES[k] for k in ['land','combined']}
            p=predict(g,target,split,penalty,methods)
            if p is None:continue
            if case=='primary':
                archive.append(p.assign(target=target))
            for scope in ['parent','local']:
                items=score(p,scope,list(methods))
                if case=='primary':
                    items+=score(p,scope,['combined','land'],'land')
                    # History is an availability diagnostic, never an ungauged prediction.
                    h=p.dropna(subset=['site_history'])
                    h=h[h.groupby('event').pixel.transform('size')>=6]
                    items+=score(h,scope,['site_history'])
                out.extend([dict(case=case,target=target,split=split,penalty=penalty,**u) for u in items])
    df=pd.DataFrame(out)
    df[df.case=='primary'].to_csv(OUT/'transfer.csv',index=False,float_format='%.10g')
    df[df.case!='primary'].to_csv(OUT/'transfer_sensitivity.csv',index=False,float_format='%.10g')
    pd.concat(archive).to_csv(base/'pred_private.csv.gz',index=False)
    print(df[(df.case=='primary')&(df.reference=='zero')].pivot(index=['target','scope'],
            columns='method',values='skill').round(4).to_string())
    print(df.query("case=='primary' and method=='combined' and reference=='zero'").round(4).to_string(index=False))


if __name__=='__main__':
    run(Path(sys.argv[1]))
