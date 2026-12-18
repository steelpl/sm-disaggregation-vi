"""Held-out evaluation with paired resampling of spatial blocks."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from stations import OUT
from predict import KEYS,MODELS,cols,H

BLOCKS=5000
SEED=20261218
PAIRS=[('brf','raw'),('brf','curve'),('brf','qm'),('curve','raw'),('qm','curve'),
       ('rate_only','raw'),('initial_only','raw'),('reverse','raw'),('reverse','qm'),
       ('retain_noise','raw'),('WBM','raw'),('anchor','raw'),('brf','anchor'),('pooled','raw')]


def data(base,label='primary'):
    events=pd.read_csv(base/'events_private.csv.gz')
    test=events[(events.year>=2023)&(events.clock==('production' if label=='production' else 'previous'))]
    if label!='all_months':test=test[test.warm]
    x=pd.read_csv(base/(label+'_pred_private.csv.gz'))
    ref=KEYS+cols('g')+['gk','gok','gr2','nsite']
    z=x.merge(test[ref],on=KEYS,how='inner',validate='one_to_one').copy()
    assert len(z)==len(x)==len(test)
    z['block']=np.floor((z.lat+90)/5)*1000+np.floor((z.lon+180)/5)
    return z


def main_panel(d):
    p=d[d.groupby(['network','cell']).cell.transform('size')>=3]
    return p[p.groupby('network').cell.transform('nunique')>=5].copy()


def weights(d,mode='network',draw=False):
    """All events from each location stay together. Common blocks share weights."""
    g=d.groupby(['network','cell'],sort=True)
    reps=g.size()
    net,cell=reps.index.codes
    unit=g.block.first().to_numpy()
    t=np.unique(unit,return_inverse=True)[1]
    c=np.ones((1,len(net)))
    if draw:
        rng=np.random.default_rng(SEED)
        c=np.vstack([c,rng.exponential(size=(BLOCKS,t.max()+1))[:,t]])
    if mode=='network':
        for k in np.unique(net):
            wh=net==k
            c[:,wh]/=c[:,wh].sum(1,keepdims=True)
    elif mode=='cell':
        c/=np.bincount(cell)[cell]
    elif mode=='event':
        c*=reps.values
    else:raise ValueError(mode)
    c/=c.sum(1,keepdims=True)
    return c


def losses(d):
    g=d[cols('g')].values
    values={}
    for model in MODELS:
        pred=d[cols(model+'_')].values
        e=pred-g
        values[model]=dict(level=(e[:,1:]**2).mean(1),decline4=(e[:,0]-e[:,4])**2,
              change=np.mean(np.diff(e,axis=1)**2,axis=1),theta0=e[:,0]**2,
              decline_bias=e[:,0]-e[:,4],bias=e[:,1:].mean(1))
    return {key:pd.DataFrame({m:v[key] for m,v in values.items()},index=d.index)
            for key in values['raw']}


def support(d):
    return dict(networks=d.network.nunique(),cells=d.cell.nunique(),blocks=d.block.nunique(),
                windows=len(d),adjustable=int(d.mok.sum()),paired=int((d.mok&d.gok).sum()))


def report(d,sample,mode='network',draw=True,full=False):
    info=dict(sample=sample,weight=mode,**support(d))
    weight=weights(d,mode,draw)
    vals={}
    for k,loss in losses(d).items():
        m=loss.groupby([d.network,d.cell]).mean()
        vals[k]=weight@m.values
    single=[]
    for i,name in enumerate(MODELS):
        a={k:(v[0,i] if 'bias' in k else np.sqrt(v[0,i])) for k,v in vals.items()}
        single.append(dict(**info,method=name,**a))
    pairs=[]
    for est,ref in (PAIRS if full else PAIRS[:3]):
        i,j=MODELS.index(est),MODELS.index(ref)
        for key in ['level','decline4','change','theta0']:
            v=vals[key]
            if v[0,j]<1.e-14:continue
            scores=1-v[:,i]/v[:,j]
            lo,hi=np.quantile(scores[1:],[.025,.975]) if draw else (np.nan,np.nan)
            pairs.append(dict(**info,method=est,reference=ref,metric=key,
                            skill=scores[0],lo=lo,hi=hi,rmse=np.sqrt(v[0,i]),ref_rmse=np.sqrt(v[0,j])))
    return single,pairs


def parameters(d):
    z=d.loc[d.gok&d.mok]
    w=weights(z,draw=True)
    rows=[]
    for label,a,b in [('k','mk','gk'),('theta0','m0','g0')]:
        scores={}
        for m in ['raw','qm','brf','reverse']:
            key=a if m=='raw' else m+('_k' if label=='k' else '_theta')
            v=z[key]
            e=v-z[b]
            x=pd.DataFrame(dict(sq=e**2,bias=e,est=v,ground=z[b],xy=v*z[b],xx=v**2,yy=z[b]**2))
            agg=w@x.groupby([z.network,z.cell]).mean().values
            scores[m]=agg[:,0]
            sq,bias,est,ref,xy,xx,yy=agg[0]
            r=(xy-est*ref)/np.sqrt((xx-est**2)*(yy-ref**2))
            s=1-scores[m]/scores['raw']
            lo,hi=np.quantile(s[1:],[.025,.975])
            rows.append(dict(**support(z),target=label,method=m,mean=est,observed=ref,
                       bias=bias,r=r,rmse=np.sqrt(sq),skill=s[0],lo=lo,hi=hi))
    return pd.DataFrame(rows)


def save(df,name):
    df.to_csv(OUT/(name+'.csv'),index=False,float_format='%.10g')


def main(base):
    all_test=data(base)
    primary=main_panel(all_test)
    scores=[]; paired=[]; net=[]; omit=[]
    for name,d in [('primary',primary),('eligible',primary[primary.mok]),
            ('joint_fit',primary[primary.gok&primary.mok]),('all_support',all_test),
            ('all_months',main_panel(data(base,'all_months'))),
            ('production',main_panel(data(base,'production'))),
            ('2023',primary[primary.year==2023]),('2024',primary[primary.year==2024]),
            ('native_start',primary[primary.flag0==1]),('gap_start',primary[primary.flag0==2]),
            ('native_present',primary[primary.native>0]),('multi_station',primary[primary.nsite>1]),
            ('interior',primary[primary.mok&(primary.mbound==0)]),
            ('unique_cells',primary[primary.groupby('cell').network.transform('nunique')==1]),
            ('no_SNOTEL',primary[primary.network!='SNOTEL'])]:
        if len(d)<5:continue
        s,p=report(d,name,full=name in ['primary','eligible'])
        scores.extend(s)
        paired.extend(p)
    for level in ['cell','event']:
        s,p=report(primary,'primary',level)
        scores.extend(s)
        paired.extend(p)
    for n,d in all_test.groupby('network'):
        used=primary[primary.network==n]
        s,p=report(used if len(used) else d,n,draw=False,full=True)
        net.extend([dict(**v,core=bool(len(used))) for v in p])
        if len(used):
            _,p=report(primary[primary.network!=n],n,draw=False)
            omit.extend(p)
    save(pd.DataFrame(scores),'scores')
    pairs=pd.DataFrame(paired)
    save(pairs[pairs['sample'].isin(['primary','eligible'])&(pairs.weight=='network')],'paired')
    save(pairs[~(pairs['sample'].isin(['primary','eligible'])&(pairs.weight=='network'))],'sensitivity')
    save(pd.DataFrame(net).drop(columns=['lo','hi']),'networks')
    save(pd.DataFrame(omit).drop(columns=['lo','hi']),'omit_network')
    parm=parameters(primary)
    save(parm,'parameters')
    print('primary',support(primary))
    print(parm[['target','method','mean','observed','r','rmse','skill','lo','hi']].round(5).to_string(index=False))
    print(pairs.query("sample=='primary' and weight=='network' and metric in ['level','decline4']").pivot(
        index=['method','reference'],columns='metric',values='skill').round(5).to_string())
    print(pairs.query("sample=='primary' and weight=='network' and method=='brf'").round(5).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
