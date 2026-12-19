"""Retrospective 1 km HLS interpolation for the repository's original MATLAB inversion."""
import sys
from scipy.io import savemat
from shared import Path, np, pd, DAYS, sample, source, monthly, write


def interpolate(x,days):
    # All-missing pixels use their parent's mean interpolated curve.
    df = x.reindex(days.union(x.index)).interpolate('time',limit_direction='both').loc[days]
    y = df.to_numpy(copy=True)
    missing = np.isnan(y).all(0)
    y[:,missing] = np.nanmean(y,axis=1)[:,None]
    assert np.isfinite(y).all() and y.min()>0 and y.max()<=1
    return y,int(missing.sum())


def prepare(b,s):
    year,c = s.year,s.cell
    df = monthly(b,c,year)
    fit = pd.date_range(f'{df.index[0].year}-01-01',f'{year-1}-12-31')
    test = pd.date_range(f'{year}-01-01',f'{year}-09-30')
    old = df[df.index.year<year]
    train,empty = interpolate(old,fit)
    new,_ = interpolate(df,test)
    v = np.vstack((train,new))
    z = np.load(source(b)/f'obs_{c}_private.npz')
    a = fit.append(test)
    ix = DAYS.get_indexer(a)
    assert min(ix)>=0
    m = z['parent'][ix]
    phi = float(z['phi'])
    good = np.isfinite(m)&(m>=0)&(m<=phi)
    # Keep the recursive state finite, never score infeasible dates.
    sm = np.clip(pd.Series(m).interpolate(limit_direction='both').to_numpy(),0,phi-1.e-7)
    assert np.isfinite(sm).all()
    savemat(b/f'input_{c}.mat',dict(n=len(fit),sm=sm,vi=v.reshape(-1,36,36).transpose(1,2,0),
             phi=phi,cellid=c,ymd=a.strftime('%Y%m%d').astype(int).to_numpy()))
    return dict(site=s.site,year=year,fit_start=fit[0].year,fit_days=len(fit),
                historical_empty_pixels=empty,invalid_history=(~good[:len(fit)]).sum(),
                invalid_test=(~good[-122:]).sum())


if __name__=='__main__':
    b = Path(sys.argv[1])
    rows = []
    for s in sample(b).itertuples():
        rows.append(prepare(b,s))
        print(rows[-1])
    write(rows,'baseline_inputs')
