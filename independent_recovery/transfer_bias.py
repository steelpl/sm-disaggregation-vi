"""Exploratory prediction of persistent offsets with whole-network exclusion."""
import sys
from inventory import Path,np,pd
from evaluate import labels,read,moments,publish,draws
from screen import DAYS
from reconstruct import inputs,project
from catalog import select

DESIGNS={'land':[0,1,2,3,4],'vv':[5,6,7],'land_vv':list(range(8))}


def descriptors(base,cell,year):
    # Observations of the target are not used in the descriptors.
    land=np.load(base/f'forcing_{cell}.npz')['fixed']
    prior=[]
    for item in select(base,cell):
        t=pd.Timestamp(item['when'])
        if t.year!=year-1:continue
        with np.load(base/'vv'/(item['id']+'.npz')) as z:
            a=z['vv'][z['cells']==cell][0].astype(float)
        if np.isfinite(a).mean()>=.95:prior.append((t.month,np.log(a)))
    x=np.stack([v for _,v in prior])
    summer=np.array([6<=m<=9 for m,_ in prior])
    ok=(np.isfinite(x).sum(0)>=10)&(np.isfinite(x[summer]).sum(0)>=4)&(np.isfinite(x[~summer]).sum(0)>=5)
    f=np.zeros((1296,3))
    q=np.nanpercentile(x[:,ok],[25,50,75],axis=0)
    f[ok]=np.column_stack([q[1],q[2]-q[0],np.nanmedian(x[summer][:,ok],0)-np.nanmedian(x[~summer][:,ok],0)])
    f[~ok]=f[ok].mean(0)
    z=np.column_stack([land,f])
    return z-z.mean(0)


def example(base,a):
    c=a.cell
    g=inputs(base,c)
    x=descriptors(base,c,a.year)
    with np.load(base/f'obs_{c}_private.npz') as f:
        p=f['pix']
        idx=(DAYS.year==a.year-1)&(DAYS.month>=6)&(DAYS.month<=9)
        y=f['y'][idx]-g['static'][0,p]
    y=y[np.isfinite(y).sum(1)>=3]
    z=y-np.nanmean(y,axis=1,keepdims=True) if len(y) else y
    take=np.isfinite(z).sum(0)>=60
    if take.sum()<3:return x,None
    b=np.nanmean(z[:,take],0)
    train=x[p[take]]
    return x,(train-train.mean(0),b-b.mean())


def estimate(donors,cols):
    # Equal weights per network, per parent and then per pixel, after donor-only scaling.
    moments=[]
    for items in donors.values():
        stats=[]
        for x,y in items:
            z=x[:,cols]
            stats.append(np.column_stack([z.T@z,z.T@y])/len(y))
        moments.append(np.mean(stats,axis=0))
    gram=np.mean(moments,axis=0)
    a=gram[:,:-1]
    assert np.diag(a).min()>1.e-15
    return np.linalg.solve(a+.25*np.diag(np.diag(a)),gram[:,-1])


def main(base):
    t=labels(base)
    tests=t[t.role!='donor']
    data={a.cell:example(base,a) for a in t.itertuples()}
    fits=[];records={}
    for a in tests.itertuples():
        c=a.cell
        p,y,_,meta=read(base,c)
        with np.load(base/f'maps_{c}.npz') as f:
            maps=f['common']
            mean=f['m']
        phi=float(np.load(base/f'obs_{c}_private.npz')['phi'])
        idx=np.arange(len(y))>=30
        assert (DAYS[meta['ix'][idx]].month>=7).all()
        result={'common':maps}
        for setting in ['network_out','old_networks']:
            donors={}
            for row in t.itertuples():
                if row.network==a.network:continue
                if setting=='old_networks' and row.role=='external':continue
                sample=data[row.cell][1]
                if sample is not None:donors.setdefault(row.network,[]).append(sample)
            assert a.network not in donors and len(donors)>0
            for method,cols in DESIGNS.items():
                coef=estimate(donors,cols)
                correction=data[c][0][:,cols]@coef
                # Guard against unsupported extrapolation. Bound independently of the test error.
                correction=np.clip(correction,-.05,.05)
                out=np.full_like(maps,np.nan)
                for i in np.flatnonzero(meta['good']):
                    out[i]=project(maps[i]+correction,mean[i],phi)
                    assert abs(out[i].mean()-mean[i])<1.e-12
                name=setting+'_'+method
                result[name]=out
                fits.append(dict(site=a.site,training=setting,model=method,donors='+'.join(sorted(donors)),
                   parents=sum(len(v) for v in donors.values()),pixels=sum(len(z[1]) for v in donors.values() for z in v),
                   capped_fraction=np.mean(abs(correction)>=.05)))
        np.savez_compressed(base/f'offset_maps_{c}.npz',**result)
        v=np.stack([m[:,p] for m in result.values()],axis=2)
        for scope in ['spatial','within9','change']:
            err,nn,_=moments(p,y[idx],v[idx],scope)
            if nn.sum():records[c,scope]=(err,nn)
    publish(pd.DataFrame(fits),'donors')
    w=draws(idx.sum());rows=[]
    for role in ['external','repeat','SNOTEL','SOILSCAPE','XMS-CAT']:
        for scope in ['spatial','within9','change']:
            agg=[];days=n=0
            for c in tests.loc[(tests.role==role)|(tests.network==role),'cell']:
                if (c,scope) not in records:continue
                err,nn=records[c,scope]
                ok=nn>0
                denom=w[:,ok].sum(1)
                agg.append((w[:,ok]@err[ok])/np.where(denom>0,denom,np.nan)[:,None])
                days+=ok.sum();n+=nn.sum()
            if not agg:continue
            loss=np.mean(agg,0)
            for j,name in enumerate(result):
                if not j:continue
                skill=1-loss[:,j]/loss[:,0]
                lo,hi=np.nanquantile(skill[1:],[.025,.975])
                rows.append(dict(group=role,scope=scope,model=name,parents=len(agg),days=days,pixel_days=n,
                   rmse=np.sqrt(loss[0,j]),ref_rmse=np.sqrt(loss[0,0]),skill=skill[0],lo=lo,hi=hi))
    frame=pd.DataFrame(rows)
    publish(frame,'offset_transfer')
    print(frame.query("group=='external' and scope!='change'").round(5).to_string(index=False))


if __name__=='__main__':main(Path(sys.argv[1]))
