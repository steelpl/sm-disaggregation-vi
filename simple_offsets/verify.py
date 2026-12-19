"""Read exported fields, compare previous benchmarks and rebuild spatial MSE via pairs."""
import sys
import rasterio as rio
from panel import OUT, HERE, Path, pd, np, panel, observations, save, DAYS, GROUP
from predict import transform, METHODS
from validate import REF

SCOPES = ['spatial','within9','spatial2']


def identity(x,y,tiles,scope):
    # Mean squared centered error equals the sum over unordered pairs divided by n^2.
    # Terms are observed energy, predicted energy, cross product and squared error.
    groups = [tiles==k for k in np.unique(tiles)] if scope=='within9' else [np.ones(len(tiles),bool)]
    terms = np.zeros((len(y),4))
    count = np.zeros(len(y))
    for use in groups:
        n = np.isfinite(y[:,use]).sum(1)
        keep = n >= (3 if scope=='spatial' else 2)
        if not keep.any():
            continue
        i,j = np.triu_indices(use.sum(),1)
        ref, pred = y[:,use], x[:,use]
        a, d = ref[:,i]-ref[:,j], pred[:,i]-pred[:,j]
        d[~np.isfinite(a)] = np.nan
        q = np.column_stack([np.nansum(v,axis=1) for v in (a*a,d*d,d*a,(d-a)**2)])
        terms[keep] += q[keep]/n[keep,None]**2
        count[keep] += 1
    k = count>0
    return (terms[k]/count[k,None]).mean(0)


def check_archive(scores):
    old = pd.read_csv(HERE.parent/'l4_downscale/results/scores.csv')
    keys = ['group','scope','subset','method']
    take = scores[(~scores.group.isin(['extension','combined2024'])) & scores.method.isin(['uniform']+REF)
                  & (scores.subset=='all')]
    match = take.merge(old,on=keys,validate='1:1',suffixes=('_new','_old'))
    assert len(match)==len(take)
    for name in ['parents','days','units','pixel_days','mse','skill','rmse']:
        np.testing.assert_allclose(match[name+'_new'],match[name+'_old'],atol=2e-10,rtol=0)
    return len(match)


def verify(b):
    scores = pd.read_csv(OUT/'scores.csv')
    old = check_archive(scores)
    losses = pd.read_csv(b/'losses_private.csv')
    loss = losses[losses.subset=='all'].set_index(['site','scope','method']).mse
    pair_check, exports, errors = [], [], []
    for s in panel(b):
        ix,p,y,m,_,phi,keep = observations(b,s)
        with np.load(b/f'grids_{s.cell}.npz') as z:
            for k in METHODS:
                a = z[k]
                assert np.isnan(a[~keep]).all()
                assert np.min(a[keep])>=0 and np.max(a[keep])<=phi
                err = abs(a[keep].mean(1)-m[keep]).max()
                assert err < 1e-12
                with rio.open(b/f'{s.cell}_{s.year}_{k}.tif') as ds:
                    assert ds.crs.to_epsg()==6933 and ds.transform.almost_equals(transform(s.cell))
                    assert ds.descriptions==tuple(DAYS[ix].strftime('%Y-%m-%d'))
                    data = ds.read(masked=True).filled(np.nan).reshape(len(ix),-1)
                    np.testing.assert_array_equal(data,a.astype('float32'))
                    ferr = abs(data[keep].mean(1,dtype='float64')-m[keep]).max()
                    assert ferr < 5e-8
                exports.append([keep.sum(),err,ferr])
                for scope in SCOPES:
                    key = (s.site,scope,k)
                    if key not in loss.index:
                        continue
                    obs,pred,cross,e = identity(a[:,p],y[ix],GROUP[p],scope)
                    errors.extend([abs(e-loss[key]),abs(obs-loss[s.site,scope,'uniform']),
                                   abs(obs+pred-2*cross-e)])
                    pair_check.append(dict(group=s.role,scope=scope,method=k,
                                           obs=obs,pred=pred,cross=cross,mse=e))
    assert max(errors)<1.e-13
    keys = ['group','scope','method']
    d = pd.DataFrame(pair_check).groupby(keys).mean().reset_index()
    d['spread_ratio'] = np.sqrt(d.pred/d.obs)
    d['alignment'] = d.cross/np.sqrt(d.obs*d.pred)
    d['skill'] = 2*d.cross/d.obs-d.pred/d.obs
    cur = d.merge(scores[scores.subset=='all'],on=keys)
    np.testing.assert_allclose(cur.skill_x,cur.skill_y,atol=2e-10,rtol=0)
    save(d,'contrast')
    n,u,v = np.array(exports).T
    report = dict(archive_rows=old,geotiffs=len(exports),valid_grids=int(n.sum()),
                  max_mean_error=u.max(),max_float32_mean_error=v.max(),
                  pair_identity_checks=len(pair_check),max_pair_error=max(errors))
    print(report)
    save([report],'checks')


if __name__=='__main__':
    verify(Path(sys.argv[1]))
