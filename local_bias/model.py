"""Predict a time-invariant correction without using any labels from the target network."""
import sys
from base import labels,source,years,publish,Path,np,pd,TX
from features import SOIL,TERRAIN,VI,ONE,COARSE
from reconstruct import tile,inputs,forward,project
from screen import DAYS

LAND=SOIL+TERRAIN
FULL=LAND+VI
DESIGN={
    'coarse':COARSE, 'soil':SOIL, 'terrain':TERRAIN, 'vi':VI,
    'land':LAND, 'land_last':LAND+ONE, 'land_season':LAND+VI[:3],
    'combined':FULL, 'within':FULL, 'nested':FULL, 'old_only':FULL,
    'pooled':FULL, 'buffer4':SOIL+TERRAIN[:-1]+['twi_4km']+VI,
     'no_extra':LAND+['raw_'+k for k in VI], 'no_twi':SOIL+TERRAIN[:-1]+VI, 'strong':FULL, 'feedback':FULL,
    # Exploratory controls motivated by the main geographic test.
    'soil_vi':SOIL+VI, 'soil_scaled':SOIL, 'separate':VI}
NAMES=['common',*DESIGN]
GROUPS=tile(np.arange(1296))
CAP=.05


def histories(base,c,g):
    # Same historical label as independent_recovery. No 2024 station values enter.
    with np.load(source(base)/f'obs_{c}_private.npz') as obs:
        pix=obs['pix']
        ix=(DAYS.month>=6)&(DAYS.month<=9)&np.isin(DAYS.year,years(c))
        y=obs['y'][ix]-g['static'][0,pix]
    assert DAYS[ix].max()<pd.Timestamp('2024-01-01')
    ok=np.isfinite(y).sum(1)>=3
    out={}
    for key in ['primary','pooled']:
        take=ok.copy()
        if key=='primary':take&=DAYS[ix].year==(2021 if c==TX else 2023)
        val=y[take]
        keep=np.isfinite(val).sum(0)>=60
        if keep.sum()<3:
            out[key]=None
            continue
        residual=val-np.nanmean(val,axis=1,keepdims=True)
        b=np.nanmean(residual[:,keep],axis=0)
        out[key]=(pix[keep],b-b.mean())
    return out


def arrays(base,table):
    fields={};samples={};drivers={}
    for row in table.itertuples():
        c=row.cell
        g=inputs(source(base),c)
        drivers[c]=g
        with np.load(base/f'features_{c}.npz') as z:fields[c]=dict(z)
        samples[c]=histories(base,c,g)
    return fields,samples,drivers


def matrix(features,method):
    return np.column_stack([features[k] for k in DESIGN[method]])


def donors(table,fields,samples,target,method):
    sets={}
    for row in table.itertuples():
        if row.network==target or (method=='old_only' and row.role=='external'):continue
        sample=samples[row.cell]['pooled' if method=='pooled' else 'primary']
        if sample is None:continue
        p,y=sample
        x=matrix(fields[row.cell],method)[p]
        if method=='within':
            # Fit to measured differences inside each 9 km area only.
            ids=GROUPS[p]
            mask=np.array([(ids==i).sum()>=2 for i in ids])
            if not mask.any():continue
            x=x[mask];y=y[mask];ids=ids[mask]
            for k in np.unique(ids):
                x[ids==k]-=x[ids==k].mean(0)
                y[ids==k]-=y[ids==k].mean()
        sets.setdefault(row.network,[]).append((x-x.mean(0),y-y.mean()))
    assert sets and target not in sets
    return sets


def solve(sets,ridge=.25):
    """Use only training data for centring and relative regularization."""
    parts=[]
    for group in sets.values():
        v=[np.column_stack([x.T@x,x.T@y])/len(y) for x,y in group]
        parts.append(np.mean(v,axis=0))
    gram=np.mean(parts,axis=0)
    a,b=gram[:,:-1],gram[:,-1]
    sd=np.sqrt(np.diag(a))
    keep=sd>1.e-10
    beta=np.zeros_like(b)
    moment=a[np.ix_(keep,keep)]/np.outer(sd[keep],sd[keep])
    beta[keep]=np.linalg.solve(moment+ridge*np.eye(keep.sum()),b[keep]/sd[keep])/sd[keep]
    return beta,sd


def scale(sets):
    """Use inner network exclusions to estimate the one common multiplier in [0,1]."""
    stats=[]
    for key,valid in sets.items():
        coef,_=solve({k:v for k,v in sets.items() if k!=key})
        moments=[]
        for x,y in valid:
            z=x@coef
            moments.append([np.mean(z*y),np.mean(z*z)])
        stats.append(np.mean(moments,axis=0))
    xy,xx=np.mean(stats,axis=0)
    return float(np.clip(xy/max(xx,1.e-14),0,1))


def predict(x,method,beta):
    raw=x@beta
    if method=='within':
        for k in range(16):raw[GROUPS==k]-=raw[GROUPS==k].mean()
        pred=raw.copy()
        for k in range(16):
            use=GROUPS==k
            pred[use]=project(raw[use]+CAP,CAP,2*CAP)-CAP
            assert abs(pred[use].mean())<1.e-12
    else:pred=np.clip(raw,-CAP,CAP)
    return pred,np.mean(abs(raw)>CAP)


def generate(base):
    tbl=labels(base)
    fields,samples,drivers=arrays(base,tbl)
    log=[];check=[];coeff=[]
    for net,t in tbl[tbl.role!='donor'].groupby('network'):
        weights={}
        for method,names in DESIGN.items():
            d=donors(tbl,fields,samples,net,method)
            beta,sd=solve(d,1. if method=='strong' else .25)
            alpha=scale(d) if method in ['nested','soil_scaled'] else 1.
            weights[method]=beta*alpha
            log.append(dict(held_out=net,model=method,training='+'.join(sorted(d)),
                networks=len(d),parents=sum(len(v) for v in d.values()),
                pixels=sum(len(y) for v in d.values() for x,y in v),multiplier=alpha))
            for name,z,q in zip(names,beta,sd):
                coeff.append(dict(held_out=net,model=method,feature=name,weight=z*alpha,
                                  training_sd=q,change_per_sd=z*q*alpha))
        for row in t.itertuples():
            c=row.cell
            with np.load(source(base)/f'maps_{c}.npz') as z:
                pred={'common':z['common']}
                ix=z['ix'];good=z['good'];mean=z['m'];flag=z['flag']
            g=drivers[c]
            idx=pd.Index(g['ix']).get_indexer(ix)
            assert idx.min()>=0 and (DAYS[ix].year==2024).all()
            np.testing.assert_allclose(forward(g,g['common'])[idx],pred['common'],atol=1.e-13,equal_nan=True)
            biases={}
            for method,beta in weights.items():
                delta,capped=predict(matrix(fields[c],method),method,beta)
                if method=='separate':
                    # Soil-only background plus the within-tile part of the independent VI fit.
                    for k in range(16):delta[GROUPS==k]-=delta[GROUPS==k].mean()
                    raw=biases['soil']+delta
                    capped=np.mean(abs(raw)>CAP)
                    delta=np.clip(raw,-CAP,CAP)
                biases[method]=delta
                if method=='feedback':out=forward(g,g['common']+delta)[idx]
                else:
                    out=np.full_like(pred['common'],np.nan)
                    for i in np.flatnonzero(good):
                        out[i]=project(pred['common'][i]+delta,mean[i],g['phi'])
                closure=abs(out[good].mean(1)-mean[good]).max()
                assert closure<1.e-12 and out[good].min()>=0 and out[good].max()<=g['phi']
                assert np.isnan(out[~good]).all()
                pred[method]=out
                check.append(dict(site=row.site,model=method,days=good.sum(),mean_error=closure,
                    capped_fraction=capped,offset_sd=delta.std(),lower=out[good].min(),
                    upper_margin=g['phi']-out[good].max()))
            # Two exact controls from the previous experiment.
            with np.load(source(base)/f'offset_maps_{c}.npz') as z:
                np.testing.assert_allclose(pred['coarse'],z['network_out_land'],atol=1.e-11,rtol=0,equal_nan=True)
            assert list(pred)==NAMES
            np.savez_compressed(base/f'bias_{c}.npz',**biases)
            np.savez_compressed(base/f'maps_{c}.npz',ix=ix,good=good,m=mean,flag=flag,**pred)
            print('Predictions frozen',row.site,int(good.sum()),flush=True)
    publish(pd.DataFrame(log),'folds')
    publish(pd.DataFrame(check),'conservation')
    publish(pd.DataFrame(coeff),'coefficients')


if __name__=='__main__':generate(Path(sys.argv[1]))
