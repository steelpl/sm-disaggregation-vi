"""Paired transfer tests. Preserve parent, tile and calendar weights from independent_recovery."""
import sys
from itertools import combinations
from base import np,pd,Path,labels,source,publish,HERE
from model import NAMES,GROUPS
from evaluate import moments,draws

COMPS=[(k,'common') for k in NAMES[1:]]+[
      ('combined','land'),('combined','vi'),('combined','land_last'),('land_season','land_last'),
      ('combined','land_season'),('combined','no_extra'),('combined','no_twi'),('combined','buffer4'),
      ('feedback','combined'),('nested','combined'),('soil_vi','soil'),('separate','soil')]
PRIMARY={'soil','terrain','soil_vi','separate','soil_scaled','land','vi','combined','within','nested','land_last','land_season'}
SCOPES=['spatial','within9','change']


def data(base,c):
    with np.load(base/f'maps_{c}.npz') as f:
        with np.load(source(base)/f'obs_{c}_private.npz') as obs:
            pix=obs['pix']
            y=obs['y'][f['ix']]
        pred=np.stack([f[k][:,pix] for k in NAMES],axis=-1)
        assert np.array_equal(np.isfinite(pred).all((1,2)),f['good'])
        y[~f['good']]=np.nan
        flags=f['flag']
    with np.load(base/f'features_{c}.npz') as z:matched=(z['valid1']&z['valid3'])[pix]
    return pix,y,pred,flags,matched


def decomposition(p,y,v,local):
    groups=GROUPS[p] if local else np.zeros(len(p),int)
    keep=[]
    for k in np.unique(groups):
        ids=np.flatnonzero(groups==k)
        n=np.isfinite(y[:,ids]).sum(1)
        keep.append((ids,n,n>=(2 if local else 3)))
    active=np.sum([q for _,_,q in keep],axis=0)
    days=(active>0).sum()
    if days==0:return
    errs=v-y[:,:,None]
    fixed=np.zeros(len(NAMES))
    varying=np.zeros_like(fixed)
    pairs=0
    for ix,n,t in keep:
        for i,j in combinations(ix,2):
            ok=t&np.isfinite(y[:,i])&np.isfinite(y[:,j])
            if not ok.any():continue
            a=errs[ok,i]-errs[ok,j]
            w=1./(days*active[ok]*n[ok]**2)
            mean=np.average(a,axis=0,weights=w)
            fixed+=w.sum()*mean**2
            varying+=np.sum(w[:,None]*(a-mean)**2,axis=0)
            pairs+=1
    err=moments(p,y,v,'within9' if local else 'spatial')[0]
    np.testing.assert_allclose(fixed+varying,np.nanmean(err,axis=0),rtol=1.e-9,atol=1.e-13)
    return fixed,varying,pairs


def collect(base,table):
    losses={};parts={};time=[]
    for a in table.itertuples():
        p,y,v,flags,matched=data(base,a.cell)
        for k in range(len(p)):
            use=np.isfinite(y[:,k])
            if use.sum()<30:continue
            obs=y[use,k]
            for j,name in enumerate(NAMES):
                sim=v[use,k,j]
                time.append(dict(model=name,role=a.role,days=len(obs),rmse=np.sqrt(np.mean((sim-obs)**2)),
                  ubrmse=(sim-obs).std(),r=np.corrcoef(sim,obs)[0,1],abs_bias=abs(np.mean(sim-obs))))
        for scope in SCOPES:
            if scope!='change':
                parts[a.site,scope]=decomposition(p,y,v,scope=='within9')
            for subset in ['summer','jul_sep','matched_vi','native','filled']:
                if scope=='change' and subset not in ['summer','jul_sep']:continue
                z=y.copy()
                if subset=='matched_vi':z[:,~matched]=np.nan
                if subset=='native':z[flags!=1]=np.nan
                if subset=='filled':z[flags!=2]=np.nan
                start=30 if subset=='jul_sep' else 0
                losses[a.site,scope,subset]=moments(p,z[start:],v[start:],scope)
    time=pd.DataFrame(time).groupby(['role','model'],as_index=False).agg(
        pixels=('days','size'),pixel_days=('days','sum'),rmse=('rmse','median'),ubrmse=('ubrmse','median'),
        abs_bias=('abs_bias','median'),r=('r','median'))
    publish(time,'temporal')
    return losses,parts


def comparisons(t,losses,block=30):
    for scope in SCOPES:
        for subset in ['summer','jul_sep','matched_vi','native','filled']:
            if scope=='change' and subset not in ['summer','jul_sep']:continue
            w=draws(92 if subset=='jul_sep' else 122,block)
            score={};support={}
            for s in t.site:
                err,n,groups=losses[s,scope,subset]
                ok=n>0
                if not ok.any():continue
                denom=w[:,ok].sum(1)
                score[s]=(w[:,ok]@err[ok])/np.where(denom>0,denom,np.nan)[:,None]
                support[s]=np.array([ok.sum(),n.sum(),groups.sum()])
            ext=t[(t.role=='external')&t.site.isin(score)]
            nets={k:q.site.tolist() for k,q in ext.groupby('network')}
            groups={'external':ext.site.tolist(),'equal_networks':ext.site.tolist(),
                    'repeat':[s for s in t[t.role=='repeat'].site if s in score],**nets}
            for k,sites in nets.items():
                groups['omit_'+k]=[s for s in ext.site if s not in sites]
            groups.update({s:[s] for s in score})
            for key,sites in groups.items():
                if not sites:continue
                if subset!='summer' and key!='external':continue
                if block!=30 and (subset!='summer' or key!='external'):continue
                if key=='equal_networks':
                    agg=np.mean([np.mean([score[s] for s in u],0) for u in nets.values()],0)
                else:agg=np.mean([score[s] for s in sites],0)
                days,n,g=np.sum([support[s] for s in sites],0)
                for m,ref in COMPS:
                    if key!='external' and (m not in PRIMARY or (ref!='common' and (m,ref)!=('combined','land'))):continue
                    if block!=30 and (m,ref) not in [('combined','common'),('combined','land'),('nested','common')]:continue
                    if subset not in ['summer','jul_sep'] and (m not in PRIMARY or ref not in ['common','land','land_last']):continue
                    a,b=agg[:,NAMES.index(m)],agg[:,NAMES.index(ref)]
                    skill=1.-a/b
                    reps=skill[1:][np.isfinite(skill[1:])]
                    lo,hi=np.quantile(reps,[.025,.975]) if len(reps)>1000 else [np.nan,np.nan]
                    yield dict(group=key,scope=scope,period=subset,model=m,reference=ref,parents=len(sites),
                               parent_days=days,pixel_days=n,group_days=g,rmse=np.sqrt(a[0]),ref_rmse=np.sqrt(b[0]),
                               skill=skill[0],lo=lo,hi=hi,block=block,draws=len(reps))


def report(base):
    table=labels(base)
    t=table[table.role!='donor']
    loss,parts=collect(base,t)
    d=pd.DataFrame(comparisons(t,loss))
    out=[]
    for key in ['external','repeat','SNOTEL','SOILSCAPE','XMS-CAT']:
        for scope in ['spatial','within9']:
            v=[parts[s,scope] for s in t[(t.role==key)|(t.network==key)].site if parts[s,scope] is not None]
            if not v:continue
            f,g=np.mean([a[0] for a in v],0),np.mean([a[1] for a in v],0)
            for j,m in enumerate(NAMES):
                out.append(dict(group=key,scope=scope,model=m,parents=len(v),pairs=sum(a[2] for a in v),
                           stable_mse=f[j],varying_mse=g[j],stable_skill=1-f[j]/f[0],varying_skill=1-g[j]/g[0],
                           stable_gain=(f[0]-f[j])/(f[0]+g[0]),varying_gain=(g[0]-g[j])/(f[0]+g[0])))
    publish(pd.DataFrame(out),'components')
    publish(d[d.group=='external'],'scores')
    publish(d[~d.group.isin(t.site)&(d.group!='external')],'networks')
    publish(d[d.group.isin(t.site)&d.model.isin(['land','vi','soil','terrain','combined','nested','separate','soil_vi'])],'sites')
    other=[r for b in [14,45] for r in comparisons(t,loss,b)]
    publish(pd.DataFrame(other),'blocks')
    print(d.query("group=='external' and scope=='spatial' and period=='summer' and reference=='common'")[
          ['model','parents','pixel_days','rmse','skill','lo','hi']].round(6).to_string(index=False))


if __name__=='__main__':report(Path(sys.argv[1]))
