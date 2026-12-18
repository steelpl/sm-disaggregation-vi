"""Support, rate dependence, event discrimination and source transitions."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from predict import cols
from stations import OUT,NETS
from score import data,main_panel,weights,support,save


def corr(x,y,d):
    xy=pd.DataFrame({'x':x,'y':y,'xx':x*x,'yy':y*y,'xy':x*y},index=d.index)
    m=xy.groupby([d.network,d.cell]).mean().values
    wx,wy,xx,yy,c=(weights(d)@m)[0]
    num=c-wx*wy
    den=np.sqrt(max(0,xx-wx*wx)*max(0,yy-wy*wy))
    return num/den if den>1.e-12 else np.nan


def audit(base,all_test,d):
    inv=pd.read_csv(base/'inventory_private.csv')
    events=pd.read_csv(base/'events_private.csv.gz')
    train=events[(events.clock=='previous')&events.warm&(events.year<=2022)]
    rows=[]
    for net in NETS:
        a=inv[inv.network==net]
        t=train[train.network==net]
        v=all_test[all_test.network==net]
        x=d[d.network==net]
        rows.append(dict(network=net,files=len(a),stations=a.station.nunique(),candidate_cells=a.cell.nunique(),
                calibration_windows=len(t),calibration_pairs=int((t.mok&t.gok&(t.ntrain>=90)).sum()),
                test_windows=len(v),test_cells=v.cell.nunique(),core_cells=x.cell.nunique(),
                core_windows=len(x),eligible=int(x.mok.sum()),paired=int((x.mok&x.gok).sum())))
    save(pd.DataFrame(rows),'support')
    ck=pd.read_csv(base/'primary_audit_private.csv')
    ck=ck.merge(d[['network','cell']].drop_duplicates(),on=['network','cell'])
    vals=[]
    for field in ck.columns[2:]:
        a=ck[field]
        vals.append(dict(variable=field,n=len(a),min=a.min(),median=a.median(),max=a.max(),mean=a.mean()))
    save(pd.DataFrame(vals),'filter_audit')
    print('Core support',support(d),'network-cell pairs',len(d[['network','cell']].drop_duplicates()))
    print('Events with lower clipping',d.filter(regex='_clipped$').sum().to_dict())
    print('Min separation',ck.distance.min(),'donor events',ck.donor_events.min(),ck.donor_events.max())
    assert ck.distance.min()>=108


def association(d):
    x=d[d.gok&d.mok]
    joint=[]
    pairs={'ground':('gk','g0'),'raw':('mk','m0'),'qm':('qm_k','qm_theta'),
           'brf':('brf_k','brf_theta'),'reverse':('reverse_k','reverse_theta')}
    for name,h in [('all',x),*x.groupby('network')]:
        for key,(k,w) in pairs.items():
            joint.append(dict(network=name,windows=len(h),method=key,rate_initial_r=corr(h[k],h[w],h)))
    save(pd.DataFrame(joint),'joint')
    print(pd.DataFrame(joint).head().to_string(index=False))


def event_skill(base,d):
    s=np.load(base/'centred_private.npz')
    g=d[cols('g')].values
    profiles={k:d[cols(k+'_')].values for k in ['raw','brf','qm','rate_only','WBM','anchor']}
    profiles.update({k:s[k] for k in ['flat','typical','wbm_shape','brf_shape','gap_shape']})
    np.testing.assert_allclose(profiles['raw'],s['raw'])
    rows=[]
    daily=[]
    for key,h in [('ground',g),*profiles.items()]:
        for lag in range(5):
            day=pd.DataFrame({'value':h[:,lag],'loss':h[:,0]-h[:,lag]},index=d.index)
            u=day.groupby([d.network,d.cell]).mean().values
            actual,decline=(weights(d)@u)[0]
            daily.append(dict(method=key,day=lag,moisture=actual,decline=decline))
        for subset,sel in [('all',np.ones(len(d),bool)),('eligible',d.mok.values)]:
            z=d.loc[sel,['network','cell','block']].copy()
            z['observed']=(g[:,0]-g[:,4])[sel]
            z['model']=(h[:,0]-h[:,4])[sel]
            z=z[z.groupby(['network','cell']).cell.transform('size')>=3]
            for scope in ['pooled','within_cell']:
                x=z[['observed','model']]
                if scope=='within_cell':
                    x=x-x.groupby([z.network,z.cell]).transform('mean')
                summary=pd.DataFrame(dict(mse=(x.model-x.observed)**2,ref=x.observed**2,
                    sim=x.model**2)).groupby([z.network,z.cell]).mean()
                w=weights(z,draw=True)
                mse,den,sim=(w@summary.values).T
                skill=1-mse/den
                lo,hi=np.quantile(skill[1:],[.025,.975])
                rows.append(dict(sample=subset,scope=scope,method=key,windows=len(z),
                    cells=z.cell.nunique(),r=corr(x.observed,x.model,z),rms_ratio=np.sqrt(sim[0]/den[0]),
                    skill_vs_zero=skill[0],lo=lo,hi=hi))
    df=pd.DataFrame(rows)
    save(df,'event_tracking')
    save(pd.DataFrame(daily),'profile')
    print(df.query("sample=='all' and scope=='within_cell'").round(4).to_string(index=False))


def switches(d):
    # Only windows containing both transition types contribute to the paired estimate.
    sw=np.diff(d[cols('s')].values,axis=1)!=0
    both=sw.any(1)&(~sw).any(1)
    z=d[both]
    g=z[cols('g')].values
    w=weights(z,draw=True)
    rows=[]
    for model in ['raw','curve','qm','brf','WBM']:
        p=z[cols(model+'_')].values
        error=np.abs(np.diff(p-g,axis=1))
        q=pd.DataFrame({k:(error*m).sum(1)/m.sum(1) for k,m in [('same',~sw[both]),('switch',sw[both])]},index=z.index)
        m=w@q.groupby([z.network,z.cell]).mean().values
        v=m[:,1]-m[:,0]
        lo,hi=np.quantile(v[1:],[.025,.975])
        rows.append(dict(method=model,**support(z),same=m[0,0],switch=m[0,1],difference=v[0],lo=lo,hi=hi))
    save(pd.DataFrame(rows),'transitions')
    print(pd.DataFrame(rows).round(5).to_string(index=False))


if __name__=='__main__':
    base=Path(sys.argv[1])
    all_test=data(base)
    primary=main_panel(all_test).reset_index(drop=True)
    audit(base,all_test,primary)
    association(primary)
    event_skill(base,primary)
    switches(primary)
