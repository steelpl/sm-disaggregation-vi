"""Match fixed sets of ISMN stations to rain-defined windows on the M36 grid."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from stations import DAYS,NETS,OUT

CUT=np.searchsorted(DAYS.year,2023)


def dry_windows(p,lat):
    for t in np.flatnonzero(p>5):
        end=t+1
        while (end<len(p) and end<=t+7 and DAYS[end].year==DAYS[t].year
               and 0<=p[end]<=2):
            end+=1
        if end-t>=5:
            mo=DAYS[t].month
            warm=(4<=mo<=10) if lat>=0 else (mo>=10 or mo<=4)
            yield int(t),int(end),warm


def station_data(base,group,seconds):
    at=24*np.arange(len(DAYS))+seconds/3600
    lo=at.astype(int)
    hi=np.ceil(at).astype(int)
    assert lo.min()>=0 and hi.max()<24*len(DAYS)
    v=[]
    for _,files in group.groupby('station'):
        fields=[]
        for j in files.index:
            with np.load(base/'hours'/f'{j:05d}.npz') as z:
                h=np.full(24*len(DAYS),np.nan)
                assert str(z['path'])==files.loc[j,'path']
                h[z['ix']]=z['values']
            fields.append(h[lo]+(at-lo)*(h[hi]-h[lo]))
        m=np.stack(fields)
        n=np.isfinite(m).sum(0)
        v.append(np.nansum(m,axis=0)/np.where(n>0,n,np.nan))
    return np.stack(v)


def fit_curves(y):
    """Fit theta(t) = f + (y0-f) exp(-k t). Profile the bounded asymptote."""
    n,m=y.shape
    result=np.full((n,4),np.nan)
    use=(np.isfinite(y).all(1))&(y[:,0]>y[:,-1])&(np.ptp(y,axis=1)>1.e-6)
    if not use.any():return result
    y=y[use].astype(float)
    t=np.arange(m)
    delta=y-y[:,0,None]
    min_y=np.min(y,axis=1)
    def loss(k,detail=False):
        a=-np.expm1(-k[:,None]*t)
        f=np.clip(y[:,0]+np.sum(a*delta,1)/np.sum(a*a,1),0.,min_y)
        resid=delta-(f-y[:,0])[:,None]*a
        sse=np.sum(resid**2,axis=1)
        return (sse,f) if detail else sse
    low=np.full(len(y),.0001)
    high=np.full(len(y),4.)
    # Vectorised ternary search over the same bounded interval as the Texas test.
    for _ in range(50):
        a,b=(2*low+high)/3,(low+2*high)/3
        move=loss(a)>loss(b)
        low=np.where(move,a,low)
        high=np.where(move,high,b)
    k=(low+high)/2
    sse,f=loss(k,True)
    r2=1-sse/np.sum((y-y.mean(1,keepdims=True))**2,axis=1)
    result[use]=np.column_stack([k,f,r2,(f<1.e-6)|(abs(f-min_y)<1.e-6)])
    return result


def passed(k,r2):
    return (k>1/90)&(k<3.999)&(r2>.70)


def main(base):
    inv=pd.read_csv(base/'inventory_private.csv',dtype={'station':str})
    remote=dict(np.load(base/'sm_private.npz'))
    weather=dict(np.load(base/'rain_private.npz'))
    model=dict(np.load(base/'physics_private.npz'))
    cells=remote['cells']
    for z in [weather,model]:np.testing.assert_array_equal(z['cells'],cells)
    records=[]
    daily=[]
    for (net,cell),group in inv.groupby(['network','cell']):
        j=np.searchsorted(cells,cell)
        flag=remote['flag'][:,j]
        x=remote['sm'][:,j]
        native=flag==1
        if native[:CUT].sum()<60 or (flag[:CUT]>0).sum()<900:continue
        sec=remote['sec'][:,j]
        proxy=np.median(sec[:CUT][native[:CUT]])
        off=int(np.mean(sec[:CUT][native[:CUT]]>=43200)>.5)
        st=station_data(base,group,np.where(native,sec,proxy))
        w=model['wbm'][off:len(DAYS)+off,j]
        y=np.nansum(st,axis=0)/np.where(np.isfinite(st).sum(0)>0,np.isfinite(st).sum(0),np.nan)
        tr=(np.arange(len(x))<CUT)&np.isfinite(x)&np.isfinite(y)
        for clock in ['previous','production']:
            shift=off if clock=='production' else 0
            p=weather['precip'][shift:len(DAYS)+shift,j]
            if not np.all(np.isfinite(p)) or np.min(p)<0:continue
            stats=dict(network=net,cell=cell,lat=remote['lat'][j],lon=remote['lon'][j],offset=off,
              clock=clock,mu=np.nanmean(x[:CUT]),pmean=p[:CUT].mean(),ntrain=int(tr.sum()),
              bias=np.mean(x[tr]-y[tr]) if tr.any() else np.nan)
            for t,end,warm in dry_windows(p,remote['lat'][j]):
                s=slice(t,end)
                if not np.isfinite(x[s]).all():continue
                keep=np.isfinite(st[:,s]).all(1)
                if not keep.any():continue
                ref=st[keep,s].mean(0)
                evt=dict(**stats,t=t,year=DAYS[t].year,month=DAYS[t].month,span=end-t-1,
                    warm=warm,nsite=int(keep.sum()),native=int(native[s].sum()),flag0=flag[t])
                for k,v in [('m',x[s]),('g',ref),('w',w[s]),('s',flag[s])]:
                    evt.update({k+str(i):float(val) for i,val in enumerate(v)})
                records.append(evt)
        daily.append(dict(network=net,cell=cell,train_pairs=int(tr.sum()),
             test_pairs=int(np.sum(np.isfinite(x[CUT:])&np.isfinite(y[CUT:])))))
    df=pd.DataFrame(records)
    assert not df.duplicated(['network','cell','clock','t']).any()
    for key in ['m','g','w']:
        vals=np.full((len(df),4),np.nan)
        for span,group in df.groupby('span'):
            a=group[[key+str(i) for i in range(span+1)]].values
            vals[group.index]=fit_curves(a)
        df[[key+s for s in ['k','f','r2','bound']]]=vals
        df[key+'ok']=passed(vals[:,0],vals[:,2])
    df.to_csv(base/'events_private.csv.gz',index=False)
    pd.DataFrame(daily).to_csv(base/'coverage_private.csv',index=False)
    q=df[(df.clock=='previous')&df.warm].copy()
    q['joint']=q.mok&q.gok
    print('All records',len(df),'warm primary',len(q))
    for name,q1 in [('train',q[q.year<=2022]),('test',q[q.year>2022])]:
        print(name,q1.groupby('network').agg(cells=('cell','nunique'),events=('cell','size'),
                merged=('mok','sum'),ground=('gok','sum'),paired=('joint','sum')).to_string(),flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
