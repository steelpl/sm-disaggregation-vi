"""Why can spatial skill and skill within a small area disagree?"""
import sys
from itertools import combinations
from inventory import Path,np,pd
from evaluate import labels,read,KEYS,tile,moments,publish,draws
from reconstruct import inputs,project
from screen import DAYS


def split(p,y,v,local,recent,attr):
    # Each daily variance equals the sum of all squared pair differences divided by n^2.
    # For a given pair, remove its weighted mean error to isolate variation through time.
    tags=tile(p) if local else np.zeros(len(p),int)
    parts=[]
    dates=np.ones(len(y),bool) if not recent else attr['age']<=2
    ok=np.isfinite(y)
    for t in np.unique(tags):
        sel=tags==t
        n=ok[:,sel].sum(1)
        parts.append((np.flatnonzero(sel),n,(n>=(2 if local else 3))&dates))
    groups=np.sum([m for _,_,m in parts],0)
    total_days=(groups>0).sum()
    if not total_days:return None
    z=v-y[:,:,None]
    bias=np.zeros(len(KEYS))
    changing=bias.copy()
    pairs=0
    for indices,n,mask in parts:
        for i,j in combinations(indices,2):
            take=mask&ok[:,i]&ok[:,j]
            if not take.any():continue
            a=z[take,i]-z[take,j]
            w=1./(total_days*groups[take]*n[take]**2)
            avg=np.average(a,0,weights=w)
            bias+=w.sum()*avg**2
            changing+=np.sum(w[:,None]*(a-avg)**2,0)
            pairs+=1
    err=moments(p,y,v,'within9' if local else 'spatial')[0]
    np.testing.assert_allclose(bias+changing,err[groups>0].mean(0),rtol=1.e-9,atol=1.e-13)
    return pairs,bias,changing


def history(base,a,p,y,v,meta,period):
    # Separate diagnostic with historical ground data at the very same pixels.
    g=inputs(base,a.cell)
    with np.load(base/f'obs_{a.cell}_private.npz') as f:
        if period=='previous_summer':
            days=DAYS[meta['ix']]
            idx=DAYS.get_indexer(days-pd.DateOffset(years=1))
            assert np.all(idx>=0) and (DAYS[idx].year==2023).all()
            train=f['y'][idx]-g['static'][0,p]
            needed=60
        else:
            train=y[:30]-v[:30,:,KEYS.index('common')]
            needed=15
    n=np.isfinite(train).sum(1)
    train=train[n>=3]
    centered=train-train.mean(1,keepdims=True) if np.isfinite(train).all() else train-np.nanmean(train,axis=1,keepdims=True)
    count=np.isfinite(centered).sum(0)
    delta=np.nansum(centered,0)/np.maximum(1,count)
    delta[count<needed]=0.
    # Calibrate only listed pixels. Unobserved pixels receive only the parent projection.
    q=np.zeros(1296)
    q[p]=delta
    with np.load(base/f'maps_{a.cell}.npz') as f:
        maps=f['common']
        out=np.full_like(v[:,:,:2],np.nan)
        out[:,:,0]=v[:,:,KEYS.index('common')]
        for i in np.flatnonzero(meta['good']):
            x=project(maps[i]+q,f['m'][i],g['phi'])
            assert abs(x.mean()-f['m'][i])<1.e-12
            out[i,:,1]=x[p]
    dates=np.arange(len(y))>=30
    score={}
    for scope in ['spatial','within9','change']:
        err,nn,_=moments(p,y[dates],out[dates],scope)
        if nn.sum()>0:
            score[scope]=(err,(count>=needed).sum(),int((nn>0).sum()),nn.sum(),(np.isfinite(y[dates]).any(0)&(count>=needed)).sum())
    return score


def main(base):
    t=labels(base)
    t=t[t.role!='donor']
    splits={}
    hist={}
    for a in t.itertuples():
        p,y,v,meta=read(base,a.cell)
        for local in [False,True]:
            for recent in [False,True]:
                q=split(p,y,v,local,recent,meta)
                if q:splits[a.cell,local,recent]=q
        for period in ['previous_summer','first_month']:
            hist[a.cell,period]=history(base,a,p,y,v,meta,period)
    out=[];dates=[]
    for name in ['external','repeat','SNOTEL','SOILSCAPE','XMS-CAT']:
        cells=t.loc[(t.role==name)|(t.network==name),'cell']
        for local in [False,True]:
            for recent in [False,True]:
                a=[splits[c,local,recent] for c in cells if (c,local,recent) in splits]
                if not a:continue
                fixed=np.mean([z[1] for z in a],0)
                dyn=np.mean([z[2] for z in a],0)
                k=KEYS.index('common')
                for j,method in enumerate(KEYS):
                    out.append(dict(group=name,scope='within9' if local else 'spatial',
                        subset='recent' if recent else 'daily',parents=len(a),pairs=sum(z[0] for z in a),
                        method=method,stable_mse=fixed[j],varying_mse=dyn[j],stable_fraction=fixed[j]/(fixed[j]+dyn[j]),
                        stable_gain=(fixed[k]-fixed[j])/(fixed[k]+dyn[k]),varying_gain=(dyn[k]-dyn[j])/(fixed[k]+dyn[k]),
                        skill=1-(fixed[j]+dyn[j])/(fixed[k]+dyn[k])))
        for period in ['previous_summer','first_month']:
            for scope in ['spatial','within9','change']:
                a=[hist[c,period][scope] for c in cells if scope in hist[c,period]]
                if not a:continue
                w=draws(len(a[0][0]))
                draw=[]
                for err,*_ in a:
                    ok=np.isfinite(err[:,0])
                    den=w[:,ok].sum(1)
                    draw.append((w[:,ok]@err[ok])/np.where(den>0,den,np.nan)[:,None])
                loss=np.mean(draw,0)
                skill=1-loss[:,1]/loss[:,0]
                lo,hi=np.nanquantile(skill[1:],[.025,.975])
                dates.append(dict(group=name,period=period,scope=scope,parents=len(a),
                    calibrated_pixels=sum(u[1] for u in a),tested_calibrated=sum(u[4] for u in a),
                    days=sum(u[2] for u in a),pixel_days=sum(u[3] for u in a),rmse=np.sqrt(loss[0,1]),
                    ref_rmse=np.sqrt(loss[0,0]),skill=skill[0],lo=lo,hi=hi))
    publish(pd.DataFrame(out),'decomposition')
    h=pd.DataFrame(dates)
    publish(h,'history')
    print(h.query("group=='external'").round(5).to_string(index=False))


if __name__=='__main__':main(Path(sys.argv[1]))
