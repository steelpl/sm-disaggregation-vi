"""Paired daily spatial errors with calendar-block resampling, conditional on fitted maps."""
import sys
from inventory import OUT,Path,pd,np
from reconstruct import KEYS,tile

COMPS=[('soil','uniform'),('common','uniform'),('common','soil'),('transfer','uniform'),
       ('vv','common'),('vv','uniform'),('all_vv','common'),('shift','common'),('lag','common'),
       ('vv','shift'),('vv','lag'),('transfer_vv','transfer')]
SCOPES=['spatial','within9','change','within9_change']


def publish(data,name):
    data.to_csv(OUT/(name+'.csv'),index=False,float_format='%.11g')


def labels(base):
    d=pd.read_csv(base/'support_private.csv').sort_values(['network','cell'])
    d=d[d.role!='excluded'].copy()
    d['site']=d.network+' '+(d.groupby('network').cumcount()+1).astype(str)
    return d


def read(base,c):
    with np.load(base/f'maps_{c}.npz') as f:
        with np.load(base/f'obs_{c}_private.npz') as s:
            p=s['pix']
            y=s['y'][f['ix']]
            pred=np.stack([f[k][:,p] for k in KEYS],axis=2)
        attrs={k:f[k] for k in ['good','age','first','ix','flag']}
    assert np.array_equal(np.isfinite(pred).all((1,2)),attrs['good'])
    y[~attrs['good']]=np.nan
    return p,y,pred,attrs


def moments(p,y,pred,scope):
    g=tile(p)
    local=scope.startswith('within')
    if 'change' in scope:
        y=np.diff(y,axis=0,prepend=np.nan)
        pred=np.diff(pred,axis=0,prepend=np.nan)
    e=pred-y[:,:,None]
    err=np.zeros((len(y),pred.shape[2]))
    count=np.zeros(len(y),int)
    pixels=count.copy()
    for subset in ([g==u for u in np.unique(g)] if local else [np.ones(len(g),bool)]):
        ok=np.isfinite(y)&subset
        n=ok.sum(1)
        valid=n>=(2 if local else 3)
        a=np.where(ok[:,:,None],e,0.)
        mean=a.sum(1)/np.maximum(n,1)[:,None]
        b=np.where(ok[:,:,None],e-mean[:,None,:],0.)
        mse=(b*b).sum(1)/np.maximum(n,1)[:,None]
        err[valid]+=mse[valid]
        count+=valid
        pixels+=n*valid
    return err/np.where(count>0,count,np.nan)[:,None],pixels,count


def draws(n,block=30):
    rng=np.random.default_rng(20261218)
    j=rng.integers(n,size=(5000,(n+block-1)//block))
    ix=(j[:,:,None]+np.arange(block)).reshape(len(j),-1)[:,:n]%n
    return np.vstack([np.ones(n),np.array([np.bincount(k,minlength=n) for k in ix])])


def rows(table,loss,scope,subset,w):
    res={}
    support={}
    for a in table.itertuples():
        y,n,tiles,attr=loss[a.cell,scope]
        keep={'daily':np.ones(len(n),bool),'recent':attr['age']<=2,'first':attr['first'],
              'native':attr['flag']==1,'filled':attr['flag']==2}[subset]&(n>0)
        if not keep.any():continue
        den=w[:,keep].sum(1)
        res[a.site]=(w[:,keep]@y[keep])/np.where(den>0,den,np.nan)[:,None]
        support[a.site]=np.array([keep.sum(),n[keep].sum(),tiles[keep].sum()])
    ext=table[(table.role=='external')&table.site.isin(res)]
    networks={k:t.site.tolist() for k,t in ext.groupby('network')}
    groups={**{s:[s] for s in res},**networks,'external':ext.site.tolist(),
            'repeat':table[(table.role=='repeat')&table.site.isin(res)].site.tolist(),
            'equal_networks':ext.site.tolist()}
    for k in networks:
        groups['omit_'+k]=[i for i in groups['external'] if i not in networks[k]]
    for key,sites in groups.items():
        if not sites:continue
        if key=='equal_networks':
            agg=np.mean([np.mean([res[s] for s in u],0) for u in networks.values()],0)
        else:agg=np.mean([res[s] for s in sites],0)
        d,n,t=np.sum([support[s] for s in sites],0)
        for cand,ref in COMPS:
            a,b=agg[:,KEYS.index(cand)],agg[:,KEYS.index(ref)]
            skill=1-a/b
            q=skill[1:][np.isfinite(skill[1:])]
            lo,hi=np.quantile(q,[.025,.975]) if len(q)>=1000 else [np.nan,np.nan]
            yield dict(group=key,scope=scope,subset=subset,model=cand,reference=ref,
                 parents=len(sites),days=d,pixel_days=n,group_days=t,rmse=np.sqrt(a[0]),
                 ref_rmse=np.sqrt(b[0]),skill=skill[0],lo=lo,hi=hi,resamples=len(q))


def temporal(p,y,pred,site):
    records=[]
    for k in range(len(p)):
        take=np.isfinite(y[:,k])
        if take.sum()<30:continue
        for j,m in enumerate(KEYS):
            g=y[take,k]
            x=pred[take,k,j]
            records.append(dict(site=site,model=m,days=len(g),bias=np.mean(x-g),
                rmse=np.sqrt(np.mean((x-g)**2)),ubrmse=np.std(x-g),r=np.corrcoef(x,g)[0,1]))
    return records


def main(base):
    tbl=labels(base)
    qc=tbl.merge(pd.read_csv(base/'radar_private.csv')).merge(pd.read_csv(base/'quality_private.csv'))
    publish(qc.drop(columns=['network','cell']),'coverage')
    cons=pd.read_csv(base/'conservation_private.csv')
    publish(cons.groupby('method',as_index=False).agg(maps=('days','sum'),max_mean_error=('max_error','max'),
                minimum=('lower','min'),min_porosity_margin=('upper_margin','min')),'conservation')
    test=tbl[tbl.role!='donor']
    loss={};tr=[]
    for a in test.itertuples():
        p,y,v,attributes=read(base,a.cell)
        tr.extend(temporal(p,y,v,a.site))
        for scope in SCOPES:
            loss[a.cell,scope]=(*moments(p,y,v,scope),attributes)
    t=pd.DataFrame(tr).merge(test[['site','role','network']])
    report=[]
    for group in ['external','repeat',*test.network.unique()]:
        c=t[(t.role==group)|(t.network==group)]
        q=c.groupby('model',as_index=False).agg(pixels=('days','size'),pixel_days=('days','sum'),
            bias=('bias','median'),rmse=('rmse','median'),ubrmse=('ubrmse','median'),r=('r','median'))
        report.append(q.assign(group=group))
    publish(pd.concat(report),'temporal')
    w=draws(122)
    results=[]
    for scope in SCOPES:
        for subset in ['daily','recent','first','native','filled']:
            results.extend(rows(test,loss,scope,subset,w))
    a=pd.DataFrame(results)
    b=a[(a.group.isin(['external','repeat','equal_networks','SNOTEL','SOILSCAPE','XMS-CAT']))&
        ((a.subset.isin(['daily','recent']))|((a.model=='vv')&(a.reference=='common')))]
    publish(b,'comparisons')
    small=a[(a.group.isin(test.site)|a.group.str.startswith('omit_'))&(a.subset.isin(['recent','daily']))&
            (a.scope.isin(['spatial','within9']))&(((a.model=='vv')&(a.reference=='common'))|
                                ((a.model.isin(['common','transfer']))&(a.reference=='uniform')))]
    publish(small,'sites')
    a.to_csv(base/'full_private.csv',index=False)
    other=[]
    for block in [14,45]:
        for scope in ['spatial','within9']:
            for subset in ['daily','recent']:
                for r in rows(test,loss,scope,subset,draws(122,block)):
                    if r['group']=='external' and (r['model'],r['reference'])==('vv','common'):
                        other.append(dict(block=block,**r))
    publish(pd.DataFrame(other),'blocks')
    print(b[(b.group=='external')&(b.scope=='within9')&(b.subset=='recent')].round(6).to_string(index=False))


if __name__=='__main__':main(Path(sys.argv[1]))
