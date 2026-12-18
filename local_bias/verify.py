"""Cross-check against the preceding analysis and test exclusions and conservation explicitly."""
import sys
from base import np,pd,Path,OUT,HERE,labels,source,publish,years
from model import arrays,donors,solve,NAMES,GROUPS,DESIGN,scale
from score import data
from features import smooth
from screen import DAYS


def main(base):
    src=source(base)
    t=labels(base)
    ext=t[t.role=='external']
    assert (len(ext),ext.active.sum(),ext.stations.sum())==(9,44,52)
    raw=pd.read_csv(OUT/'hls_manifest.csv')
    add=pd.read_csv(OUT/'supplement.csv')
    assert raw.scene.is_unique and add.scene.is_unique and set(raw.scene).isdisjoint(add.scene)
    assert (add.footprint>=90).all() and (add.cloud<=30).all()
    assert (pd.to_datetime(pd.concat([raw.date,add.date])).dt.year<2024).all()
    assert len(raw)==540
    # The expected seasonal direction and null annual variability on a repeated linear signal.
    x=np.tile(np.linspace(.2,.7,6)[None,:,None],(3,1,4))
    x[0,1,0]=np.nan
    f,ok,_=smooth(x)
    np.testing.assert_allclose(f,np.tile([.45,.5,.4,0.],(4,1)),atol=1.e-10)
    assert ok.all()
    fields,samples,g=arrays(base,t)
    audit=pd.read_csv(OUT/'folds.csv')
    for row in audit.itertuples():
        assert row.held_out not in row.training.split('+')
        assert 0<=row.multiplier<=1
    # Refit after replacing the entire target network's historical labels.
    for target in t[t.role!='donor'].network.unique():
        changed=dict(samples)
        for c in t[t.network==target].cell:
            changed[c]={'primary':(np.arange(7),np.arange(7)*.02),'pooled':None}
        for method in ['combined','within','pooled','old_only','nested']:
            h=donors(t,fields,samples,target,method)
            h2=donors(t,fields,changed,target,method)
            np.testing.assert_array_equal(solve(h)[0],solve(h2)[0])
            if method=='nested':assert scale(h)==scale(h2)
    rows=[]
    for a in t[t.role!='donor'].itertuples():
        c=a.cell
        p,y,v,flag,m=data(base,c)
        with np.load(base/f'maps_{c}.npz') as z:
            good=z['good']
            assert DAYS[z['ix']].min()>pd.Timestamp(f'{years(c)[-1]}-12-31')
            maxerr=0.
            for method in NAMES:
                field=z[method]
                assert np.isnan(field[~good]).all()
                assert field[good].max()<=g[c]['phi'] and field[good].min()>=0
                maxerr=max(maxerr,abs(field[good].mean(1)-z['m'][good]).max())
            assert maxerr<1.e-12
            # Reconstruct one prediction by sorting out clipping with a separate bisection.
            delta=np.load(base/f'bias_{c}.npz')['combined']
            for j in np.flatnonzero(good)[::20]:
                lo,hi=-1.,1.
                raw_field=z['common'][j]+delta
                for _ in range(60):
                    mid=.5*(lo+hi)
                    trial=np.clip(raw_field+mid,0,g[c]['phi'])
                    if trial.mean()<z['m'][j]:lo=mid
                    else:hi=mid
                np.testing.assert_allclose(trial,z['combined'][j],rtol=0,atol=1.e-12)
        with np.load(base/f'bias_{c}.npz') as z:
            local=max(abs(z['within'][GROUPS==i].mean()) for i in range(16))
            assert local<1.e-12
            assert max(np.max(abs(z[k])) for k in DESIGN)<=.05000001
        with np.load(src/f'maps_{c}.npz') as z:
            np.testing.assert_allclose(v[:,:,0],z['common'][:,p],equal_nan=True)
        eligible=np.isfinite(y).sum(1)>=3
        rows.append(dict(site=a.site,days=eligible.sum(),pixel_days=np.isfinite(y[eligible]).sum(),
           max_mean_error=maxerr,within_raw_tile_error=local,vi3_covered=fields[c]['valid3'][p].sum()))
    scores=pd.read_csv(OUT/'scores.csv')
    q=scores.query("model=='combined' and reference=='common' and period=='summer' and scope=='spatial'").iloc[0]
    assert (q.parents,q.parent_days,q.pixel_days)==(9,1078,5145)
    previous=pd.read_csv(HERE.parent/'independent_recovery'/'results'/'offset_transfer.csv')
    for scope in ['spatial','within9','change']:
        q=scores.query("model=='coarse' and reference=='common' and period=='jul_sep' and scope==@scope").iloc[0]
        prev=previous.query("model=='network_out_land' and group=='external' and scope==@scope").iloc[0]
        assert q.pixel_days==prev.pixel_days
        np.testing.assert_allclose([q.skill,q.rmse,q.ref_rmse],[prev.skill,prev.rmse,prev.ref_rmse],atol=1.e-10)
    comps=pd.read_csv(OUT/'components.csv')
    for row in comps.query("group=='external' and model!='common'").itertuples():
        row0=scores[(scores.model==row.model)&(scores.scope==row.scope)&
                  (scores.period=='summer')&(scores.reference=='common')]
        assert abs(row0.skill.item()-row.stable_gain-row.varying_gain)<1.e-9
    publish(pd.DataFrame(rows),'checks')
    print('Verified 2024 exclusions, coarse benchmark, map projection, bounds and spatial MSE identities.')


if __name__=='__main__':main(Path(sys.argv[1]))
