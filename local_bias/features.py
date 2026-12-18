"""Prior-year growing-season summaries on the frozen 36 x 36 grid."""
import sys
from base import Path,np,pd,labels,publish,source,years

SOIL=['clay','sand','bdod']
TERRAIN=['elevation','relief','slope','twi']
VI=['ndvi_mean','amplitude','late_early','year_sd']
ONE=['last_'+s for s in VI[:3]]
COARSE=['old_clay','old_sand','old_poros','old_wp','old_height']


def smooth(x):
    """Fit six month effects plus penalized annual departures to valid monthly observations."""
    yr,mo,n=x.shape
    assert mo==6 and yr in (1,3)
    z=x.reshape(yr*mo,n).T
    obs=np.isfinite(z)
    slots=np.isfinite(x).any(0).sum(0)
    years_ok=(np.isfinite(x).sum(1)>=2).sum(0)
    support=(slots>=4)&(obs.sum(1)>=(8 if yr==3 else 4))&(years_ok>=min(2,yr))
    design=np.tile(np.eye(mo),(yr,1))
    if yr>1:design=np.column_stack([design,np.repeat(np.eye(yr),mo,axis=0)])
    diff=np.diff(np.eye(mo),n=2,axis=0)
    reg=np.zeros((design.shape[1],design.shape[1]))
    reg[:mo,:mo]=diff.T@diff
    if yr>1:reg[mo:,mo:]=np.eye(yr)
    gram=(design.T[None]*obs[:,None,:])@design
    rhs=np.nan_to_num(z)@design
    beta=np.zeros((n,design.shape[1]))
    beta[support]=np.linalg.solve(gram[support]+reg,rhs[support,:,None])[:,:,0]
    months=np.clip(beta[:,:mo],0.,1.)
    out=[months.mean(1),np.ptp(months,1),months[:,4:].mean(1)-months[:,:2].mean(1)]
    if yr>1:out.append(beta[:,mo:].std(1))
    feats=np.column_stack(out)
    for j in range(feats.shape[1]):
        keep=support if j!=3 else support&(years_ok==3)
        if keep.any():
            feats[~keep,j]=feats[keep,j].mean()
        else:feats[:,j]=0.
    return feats,support,years_ok


def features(base,c):
    with np.load(base/f'land_{c}.npz') as z:land=dict(z)
    with np.load(base/f'ndvi_{c}.npz') as z:
        assert list(z['months'])==[f'{y}-{m:02d}' for y in years(c) for m in range(1,13)]
        obs=z['v'].reshape(3,12,-1)
        counts=z['counts']
    prior,support0,_=smooth(obs[:,4:10,:])
    with np.load(base/f'enhanced_{c}.npz') as z:
        merged=z['v'].reshape(3,12,1296)
        added=z['filled'].reshape(3,12,1296)
        np.testing.assert_allclose(merged[~added],obs[~added],rtol=0,atol=0,equal_nan=True)
        assert np.isnan(obs[added]).all() and np.isfinite(merged[added]).all()
    season=merged[:,4:10,:]
    vi,ok,good=smooth(season)
    one,ok1,_=smooth(season[-1:])
    src=source(base)
    with np.load(src/f'forcing_{c}.npz') as z:fixed=z['fixed']
    p=np.load(src/f'obs_{c}_private.npz')['pix']
    f={k:land[k] for k in SOIL+TERRAIN+['twi_4km']}
    f.update(dict(zip(VI,vi.T)))
    f.update(dict(zip(ONE,one.T)))
    f.update(dict(zip(['raw_'+k for k in VI],prior.T)))
    f.update(dict(zip(COARSE,fixed.T)))
    for k,v in f.items():
        assert np.isfinite(v).all() and v.shape==(1296,)
        f[k]=v-v.mean()
    valid=np.isfinite(season).sum((0,1))
    area=np.minimum.reduce([land[k+'_coverage'] for k in SOIL])
    audit=dict(first_year=years(c)[0],last_year=years(c)[-1],grid_pixels=1296,min_centres=counts.min(),
               max_centres=counts.max(),extra_month_pixels=int(added.sum()),grid_before=int(support0.sum()),sample_before=int(support0[p].sum()),grid_3yr=int(ok.sum()),grid_1yr=int(ok1.sum()),
               indexed_pixels=len(p),sample_3yr=int(ok[p].sum()),sample_1yr=int(ok1[p].sum()),
               sample_all_years=int((ok[p]&(good[p]==3)).sum()),min_months=int(valid[p].min()),
               median_months=float(np.median(valid[p])),min_soil_coverage=area[p].min())
    return f,ok,ok1,audit


def main(base):
    rows=[]
    for a in labels(base).itertuples():
        f,ok,ok1,q=features(base,a.cell)
        np.savez_compressed(base/f'features_{a.cell}.npz',**f,valid3=ok,valid1=ok1)
        rows.append(dict(site=a.site,role=a.role,**q))
    qc=pd.DataFrame(rows)
    print(qc.to_string(index=False))
    publish(qc,'feature_support')


if __name__=='__main__':main(Path(sys.argv[1]))
