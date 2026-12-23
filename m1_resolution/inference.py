"""Weighted paired tests for additional spatial information and lower error."""
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from maps import save,STEPS
from scores import MOM

N = 5000
KEYS = ['sample','design','metric','coarse','fine']


def parents(t,cols=MOM):
    return t.groupby(['cell','year'])[cols].mean().groupby(level=0).mean()


@lru_cache(None)
def draws(n):
    return np.random.default_rng(20261223).multinomial(n,np.full(n,1/n),size=N)/n


@lru_cache(None)
def blocks(year,length):
    start = np.random.default_rng(18730+year).integers(122,size=(N,(121+length)//length))
    ix = ((start[:,:,None]+np.arange(length))%122).reshape(N,-1)[:,:122]
    w = np.zeros((N,122))
    np.add.at(w,(np.arange(N)[:,None],ix),1.)
    return w


def exact(v):
    """One-sided exact sign flip of the equally weighted parent contributions."""
    ran = np.array([0.])
    for a in v:
        ran = np.concatenate((ran-a,ran+a))
    tol = 1.e-12*abs(v).sum()
    return np.mean(ran>=v.sum()-tol)


def holm(p):
    p = np.asarray(p)
    ix = np.argsort(p)
    adj = np.empty(len(p))
    adj[ix] = np.minimum(1,np.maximum.accumulate(p[ix]*np.arange(len(p),0,-1)))
    return adj


def statistics(m):
    y,x,c,e = m.T
    den = np.sqrt(y*x)
    r = np.divide(c,den,out=np.full_like(den,np.nan,dtype=float),where=den>1.e-20)
    return r,1-e/y


def interval(z,n):
    v = z[np.isfinite(z)]
    if n<6 or len(v)<.8*N:
        return np.nan,np.nan
    return tuple(np.quantile(v,[.025,.975]))


def summary(t):
    m = parents(t).to_numpy()
    n = len(m)
    u = m.mean(0)
    r,s = statistics(u)
    a,b = statistics(draws(n)@m)
    left,right = interval(a,n)
    lo,hi = interval(b,n)
    return dict(parents=n,networks=t.network.nunique(),block_summers=len(t),
                block_days=t.day.sum(),child_days=t.children.sum(),pixel_days=t.pixel_days.sum(),
                station_days=t.station_days.sum(),observed_rms=np.sqrt(u[0]),model_rms=np.sqrt(u[1]),
                rmse=np.sqrt(u[3]),r=float(r),r_lo=left,r_hi=right,skill=s,lo=lo,hi=hi,
                positive=int((m[:,2]>0).sum()),improved=int((m[:,3]<m[:,0]).sum()))


def time_check(t,length):
    locs = []
    for _,c in t.groupby('cell'):
        years = []
        for y,g in c.groupby('year'):
            items = []
            for _,h in g.groupby('group'):
                w = blocks(y,length)[:,h.day.to_numpy()]
                den = w.sum(1,keepdims=True)
                items.append((w@h[MOM].to_numpy())/np.where(den>0,den,np.nan))
            years.append(np.mean(items,axis=0))
        locs.append(np.mean(years,axis=0))
    n = len(locs)
    w = draws(n) if n>1 else np.ones((N,1))
    d = np.stack(locs)
    z = np.einsum('bt,tbk->bk',w,np.nan_to_num(d))
    z[np.einsum('bt,tb->b',w,np.isnan(d[:,:,0]).astype(float))>0] = np.nan
    r,s = statistics(z)
    # Texas is a temporal sensitivity conditional on its one location.
    min_cells = 6 if t['sample'].iloc[0]=='Texas' else n
    a,b = interval(r,min_cells)
    lo,hi = interval(s,min_cells)
    return dict(block_length=length,parents=n,r_lo=a,r_hi=b,lo=lo,hi=hi,valid=np.isfinite(s).sum())


def compare_maps(units):
    rec = []
    d = units[units.design.isin(['common','broad','parent3'])]
    for k,g in d.groupby(['sample','design','metric']):
        by = g.pivot(index=['cell','year','group'],columns='fine',values='mse')
        assert by.notna().all().all() and set(by.columns)=={1,3,9,36}
        m = by.groupby(level=0).mean()
        z = m.mean()
        x = g[g.fine==1]
        n = len(m)
        w = draws(n)
        for p,q in [*STEPS,(36,3),(36,1),(9,1)]:
            skill = 1-z[q]/z[p]
            lo,hi = interval(1-(w@m[q].to_numpy())/(w@m[p].to_numpy()),n)
            rec.append(dict(sample=k[0],design=k[1],metric=k[2],coarse=p,fine=q,
                            parents=n,parent_days=x.day.sum(),pixel_days=x.pixel_days.sum(),
                            station_days=x.station_days.sum(),rmse=np.sqrt(z[q]),
                            reference_rmse=np.sqrt(z[p]),skill=skill,lo=lo,hi=hi,
                            improved=(m[q]<m[p]).sum()))
    return rec


def main(b):
    units = pd.read_csv(b/'units_private.csv',converters={k:float for k in MOM})
    daily = pd.read_csv(b/'daily_private.csv.gz',converters={k:float for k in MOM})
    meta = units[units.design.isin(['nested','three','within9'])]
    tests,rows,subs,omit,individual,blocks_out = [],[],[],[],[],[]
    for key,t in meta.groupby(KEYS):
        tag = dict(zip(KEYS,key))
        row = dict(**tag,**summary(t))
        rows.append(row)
        if tag['design']!='nested':
            continue
        if tag['sample']=='external' and tag['metric']=='level':
            m = parents(t)
            assert len(m)>=6
            tests.append(dict(**row,p_info=exact(m.xy.to_numpy()),p_mse=exact((m.yy-m.mse).to_numpy())))
            for cell,v in m.iterrows():
                r,s = statistics(v.to_numpy())
                individual.append(dict(**tag,cell=cell,network=t[t.cell==cell].network.iloc[0],
                                       r=float(r),skill=s,obs_rms=np.sqrt(v.yy),rmse=np.sqrt(v.mse)))
                o = m.drop(cell).mean().to_numpy()
                rr,ss = statistics(o)
                omit.append(dict(**tag,removed=cell,r=float(rr),skill=ss))
        if tag['sample']=='external':
            for field in ['year','network']:
                for name,v in t.groupby(field):
                    subs.append(dict(**tag,subset=field,value=name,**summary(v)))
        h = daily[(daily.design=='nested')&(daily['sample']==tag['sample'])&
                  (daily.metric==tag['metric'])&(daily.fine==tag['fine'])]
        for length in ([7,30,60] if tag['metric']=='level' else [30]):
            blocks_out.append(dict(**tag,**time_check(h,length)))
    main = pd.DataFrame(tests).sort_values('fine',ascending=False)
    assert len(main)==3
    for label in ['info','mse']:
        main['holm_'+label] = holm(main['p_'+label])
        main['pass_'+label] = main['holm_'+label]<=.05
    save('primary',main)
    save('contrasts',rows)
    save('subsets',subs)
    save('omissions',omit)
    save('parents',individual)
    save('blocks',blocks_out)
    save('matched',compare_maps(units))
    print(main[['coarse','fine','parents','r','skill','holm_info','holm_mse']].to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
