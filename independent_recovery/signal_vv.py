"""Same-track log-VV departures, using prior-year history only and strictly past passes."""
from inventory import np,pd,Path,OUT
from catalog import select,TX
from screen import DAYS
import sys


def center(x):
    return x-x.mean(axis=-1,keepdims=True)


def fine(x):
    y=x.reshape(*x.shape[:-1],4,9,4,9)
    return (y-y.mean(axis=(-1,-3),keepdims=True)).reshape(x.shape)


def move(x):
    return np.roll(x.reshape(-1,4,9,4,9),(4,4),axis=(2,4)).reshape(x.shape)


def signal(base,cell,ix,seconds):
    dates=DAYS[ix]
    year=dates.year[0]
    items=select(base,cell)
    stamp=[];power=[]
    for scene in items:
        with np.load(base/'vv'/(scene['id']+'.npz')) as z:
            row=np.where(z['cells']==cell)[0].item()
            a=z['vv'][row].astype(float)
            if np.isfinite(a).mean()<.95:continue
            stamp.append(pd.Timestamp(scene['when']).tz_convert(None))
            power.append(a)
    st=pd.DatetimeIndex(stamp)
    assert st.is_monotonic_increasing
    assert len({v['track'] for v in items})==1
    v=np.log(np.stack(power))
    ref=st.year==year-1
    assert ref.sum()>=10
    # With fewer than ten prior passes or a missing return, use zero log innovation.
    hist=np.isfinite(v[ref]).sum(0)
    ok=hist>=10
    mu=np.zeros(1296)
    mu[ok]=np.nanmedian(v[ref][:,ok],axis=0)
    valid=ok[None,:]&np.isfinite(v)
    v=center(np.where(valid,np.clip(v-mu,-1.,1.),0.))
    am=dates+pd.to_timedelta(seconds,unit='s')
    j=st.searchsorted(am,side='left')-1
    assert j.min()>=1 and np.all(st[j]<am)
    age=np.asarray((am-st[j])/pd.Timedelta(days=1))
    dt=np.asarray((st[j]-st[j-1])/pd.Timedelta(days=1))
    first=(age<=1.1)&(j!=np.r_[-1,j[:-1]])
    decay=np.where(age<=6,np.exp(-age/3),0.)[:,None]
    x=v[j]*decay
    lag=v[j-1]*decay*(dt[:,None]<=24.1)
    summer=(dates.month>=6)&(dates.month<=9)
    check=dict(track=items[0]['track'],direction=items[0]['direction'],scheduled=len(items),
               kept=len(st),prior=int(ref.sum()),summer_passes=int(first[summer].sum()),
               fresh_days=int((age[summer]<=2).sum()),min_age=float(age[summer].min()),
               median_revisit=float(np.median(dt[first&summer])),
               paired_4d=int(((dt[first&summer]>=3.5)&(dt[first&summer]<=4.5)).sum()),
               valid_frac=valid[j[summer]].mean())
    return dict(whole=x,detail=fine(x),previous=fine(lag),shifted=move(fine(x)),
                age=age,first=first,scene=j),check


if __name__=='__main__':
    base=Path(sys.argv[1])
    table=pd.read_csv(base/'support_private.csv')
    checks=[]
    for row in table[table.role!='excluded'].itertuples():
        cell=row.cell
        ix=np.load(base/f'forcing_{cell}.npz')['ix']
        seconds=np.load(base/f'obs_{cell}_private.npz')['seconds'][ix]
        sig,check=signal(base,cell,ix,seconds)
        checks.append(dict(network=row.network,cell=cell,**check))
        np.savez_compressed(base/f'signal_{cell}.npz',**sig)
    c=pd.DataFrame(checks)
    print(c.round(3).to_string(index=False))
    c.to_csv(base/'radar_private.csv',index=False)
