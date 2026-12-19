"""Strictly lagged vegetation, with the same 30-day half-life as the earlier WBM study."""
from scipy.io import loadmat
import sys
from shared import Path,TX,np,pd,calendar,sample,monthly,write
from inputs import features


def observed(b,c,year):
    if c==TX:
        v = loadmat(b.parent/'pilot_1km'/'TxSON'/'r101c218'/'vi.mat',simplify_cells=True)
        d = pd.to_datetime(v['dates'][v['acq'].astype(int)-1].astype(str))
        a = pd.DataFrame(v['sampled'].reshape(1296,-1).T,index=d)
        return a[a.index.year>=year-1].groupby(level=0).mean()
    d = monthly(b,c,year)
    p = d.loc[d.index.year==year-1]
    z = np.load(b/f'clear_{c}.npz')
    now = pd.DataFrame(z['v'],index=pd.to_datetime(z['ymd'].astype(str)))
    assert len(p)==12 and len(now)==183
    return pd.concat([p,now]).sort_index()


def compute(frame,days):
    n = len(frame)
    v = dict(sampled=frame.to_numpy().T,dates=frame.index.strftime('%Y%m%d').astype(int).to_numpy(),
             acq=np.arange(1,n+1))
    x,_ = features(v,days)
    assert np.isfinite(x).all()
    return x


def assemble(b,s,cache=True):
    c = s.cell
    days = calendar(s.year)
    a = observed(b,c,s.year)
    # No same-day values or future observations, even in the offline reconstruction.
    a = a[a.index<days[-1]]
    x = compute(a,days)
    stop = 80
    truncated = compute(a[a.index<days[stop]],days[:stop+1])
    np.testing.assert_allclose(x[:stop+1],truncated,rtol=0,atol=1e-12)
    ts = a.index.to_numpy().astype('datetime64[D]').astype(int)
    dates = days.to_numpy().astype('datetime64[D]').astype(int)
    valid = a.notna().to_numpy()
    age = np.maximum.accumulate(np.where(valid,ts[:,None],-1),axis=0)
    loc = np.searchsorted(ts,dates,side='left')-1
    assert loc.min()>=0
    last = age[loc]
    elapsed = np.where(last>=0,dates[:,None]-last,np.inf)
    assert np.min(elapsed)>=1
    if cache:
        np.savez_compressed(b/f'vegetation_{c}.npz',x=x,age=elapsed)
    fresh = elapsed[31:]
    return dict(site=s.site,year=s.year,median_age_days=np.median(fresh),
                within_15_days=np.mean(fresh<=15),within_30_days=np.mean(fresh<=30),
                no_history=np.sum(np.isinf(fresh)),prefix_verified=True)


if __name__=='__main__':
    b = Path(sys.argv[1])
    out = []
    for s in sample(b).itertuples():
        out.append(assemble(b,s))
        print(out[-1])
    write(out,'vegetation')
