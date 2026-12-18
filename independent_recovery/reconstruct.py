"""Transfer one radar coefficient from Texas to unseen networks without local labels."""
import sys
from scipy.signal import lfilter
from inventory import HERE,OUT,Path,pd,np
from signal_vv import center,fine
from screen import DAYS
from catalog import TX
sys.path.insert(0,str(HERE.parent/'wbm_vi'))
from dynamics import project

KEYS=['uniform','soil','common','transfer','vv','all_vv','shift','lag','transfer_vv']


def inputs(base,cell):
    z=np.load(base/f'forcing_{cell}.npz')
    ix=z['ix']
    days=DAYS[ix]
    yr=days[0].year
    yr0=2022 if cell==TX else 2023
    region='EU' if cell%1000>400 else 'NA'
    x=z['fixed']
    beta=np.load(base.parent/'spatial_transfer'/f'models_{yr0}.npz')[region+'_soil_elev']
    assert np.isfinite(x).all()
    b=(x-x.mean(0))@beta
    assert np.max(np.abs(fine(b)))<1.e-10
    gamma=np.load(base.parent/'wbm_update'/'training_-1_private.npz')['full'][10]
    q=.012*gamma*lfilter([1.],[1.,-np.exp(-1/3)],center(np.log1p(z['rain'].astype(float))),axis=0)
    src=np.load(base/f'obs_{cell}_private.npz')
    m=src['parent'][ix].astype(float)
    w=src['wbm'][ix].astype(float)
    phi=float(src['phi'])
    assert np.isfinite(w).all() and w.min()>0
    good=np.isfinite(m)&(m>=0)&(m<=phi)
    a=np.minimum(1.,w/np.r_[w[0],w[:-1]])
    static=np.broadcast_to(b,q.shape)
    with np.load(base/f'signal_{cell}.npz') as s:
        radar=dict(s)
    return dict(ix=ix,days=days,year=yr,m=m,w=w,phi=phi,good=good,a=a,static=static,
                common=static+q,flag=src['flag'][ix],region=region,prior=yr0,**radar)


def transferred(base,cell,g):
    # Regional coefficients from the previous leave-continent-out decay experiment.
    d=pd.read_csv(HERE.parent/'fine_recovery'/'results'/'decay_selection.csv',keep_default_na=False)
    t=d[(d.holdout==g['region'])&(d.last_refit_year==g['prior']-1)&d.selected]
    assert len(t)==1
    a=np.exp(-1/float(t.candidate.iloc[0]))
    z=np.load(base/f'rain_{cell}.npz')
    p=lfilter([1.],[1.,-a],z['rain'].astype(float),axis=0)
    p[30:]=p[30:]-a**30*p[:-30]
    v=center(np.log1p(np.maximum(p,0.)))
    hist=DAYS[z['ix']].year==g['year']-1
    assert hist.sum()>=365 and np.flatnonzero(hist).min()>=30
    ids=pd.Index(z['ix']).get_indexer(g['ix'])
    assert ids.min()>np.flatnonzero(hist).max()
    return g['static']+float(t.coefficient.iloc[0])*(v[ids]-v[hist].mean(0))


def forward(g,pattern):
    """Carry residuals left by bounded mean projection. Skip infeasible parent dates."""
    state=np.zeros(1296)
    out=np.full_like(pattern,np.nan)
    for i in range(len(out)):
        if not g['good'][i]:
            state.fill(0.)
            continue
        raw=g['w'][i]+pattern[i]+g['a'][i]*state
        out[i]=project(raw,g['m'][i],g['phi'])
        state=out[i]-g['m'][i]-pattern[i]
    keep=g['good']
    np.testing.assert_allclose(out[keep].mean(1),g['m'][keep],atol=1.e-12,rtol=0.)
    assert np.min(out[keep])>=0 and np.max(out[keep])<=g['phi']
    return out


def tile(p):
    return p//324*4+p%36//9


def train(base):
    """Through-origin fit to successive first-AM differences within the same 9 km tile."""
    g=inputs(base,TX)
    s=np.load(base/f'obs_{TX}_private.npz')
    p=s['pix']
    months=g['days'].month
    use=g['first']&g['good']&(months>=5)&(months<=9)
    loc=np.flatnonzero(use)
    assert g['year']==2022
    residual=s['y'][g['ix']]-forward(g,g['common'])[:,p]
    radar=g['detail'][:,p]
    rows=[]
    for i,j in zip(loc[:-1],loc[1:]):
        if j-i>16:continue
        dy=residual[j]-residual[i]
        dx=radar[j]-radar[i]
        pairs=[]
        for u in np.unique(tile(p)):
            k=(tile(p)==u)&np.isfinite(dy)
            if k.sum()<2:continue
            x,y=center(dx[k]),center(dy[k])
            pairs.append([np.mean(x*y),np.mean(x*x),k.sum()])
        if pairs:
            xy,xx,_=np.mean(pairs,axis=0)
            rows.append([xy,xx,len(pairs),sum(a[2] for a in pairs)])
    a=np.asarray(rows)
    assert len(a)>=5 and a[:,1].sum()>0
    slope=a[:,0].sum()/a[:,1].sum()
    loo=(a[:,0].sum()-a[:,0])/(a[:,1].sum()-a[:,1])
    fit=dict(donor='TxSON',year=2022,passes=len(loc),intervals=len(a),tile_intervals=int(a[:,2].sum()),
             pixel_intervals=int(a[:,3].sum()),slope=slope,omit_one_min=loo.min(),omit_one_max=loo.max())
    print(fit,flush=True)
    pd.DataFrame([fit]).to_csv(OUT/'calibration.csv',index=False,float_format='%.12g')
    return slope


def job(base):
    slope=train(base)
    tbl=pd.read_csv(base/'support_private.csv')
    checks=[]
    for row in tbl[tbl.role.isin(['external','repeat'])].itertuples():
        c=row.cell
        g=inputs(base,c)
        transfer=transferred(base,c,g)
        keep=(g['days'].month>=6)&(g['days'].month<=9)
        good=g['good'][keep]
        assert g['year']==2024
        methods=dict(uniform=np.zeros_like(transfer),soil=g['static'],common=g['common'],transfer=transfer,
                  vv=g['common']+slope*g['detail'],all_vv=g['common']+slope*g['whole'],
                  shift=g['common']+slope*g['shifted'],lag=g['common']+slope*g['previous'],
                  transfer_vv=transfer+slope*g['detail'])
        assert list(methods)==KEYS
        out={k:forward(g,a)[keep] for k,a in methods.items()}
        for k,v in out.items():
            checks.append(dict(cell=c,method=k,days=int(good.sum()),max_error=np.max(abs(v[good].mean(1)-g['m'][keep][good])),
                               lower=float(v[good].min()),upper_margin=g['phi']-float(v[good].max())))
        np.savez_compressed(base/f'maps_{c}.npz',**out,**{k:g[k][keep] for k in ['ix','good','flag','age','first','m']})
        print(c,good.sum(),'days',flush=True)
    pd.DataFrame(checks).to_csv(base/'conservation_private.csv',index=False)


if __name__=='__main__':job(Path(sys.argv[1]))
