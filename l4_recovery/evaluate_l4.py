"""Paired, parent-weighted evaluation. All inputs are private arrays on the remote host."""
import sys
from study import np, pd, Path, output, sites, source, TEST, DAYS, tile
from models import STREAMS

META = {'m','ix','lag','flag','valid'}
PAIRS = [
    ('gain_static','uniform'),('gain_both','uniform'),('gain_static','common'),
    ('gain_both','gain_static'),('gain_both','common'),('original','uniform'),('common','uniform'),('joint','uniform'),('split','uniform'),
    ('split','original'),('split','joint'),('split','common'),('joint','common'),
    ('split','soil_vi'),('split18','split'),('replay','split'),('common','static'),
    ('no_shared','uniform'),('rain','uniform'),('static','uniform'),('history','uniform'),
    ('cross_joint','uniform'),('cross_split18','uniform'),('cross_split18','cross_joint'),
    ('cross_soil','uniform'),('cross_land','uniform'),('cross_joint','cross_land'),
    ('history_rain','history'),('history_rain','uniform'),('cross_split18','split'),('L4','uniform'),('split','L4')]
PRIMARY = ['uniform','original','common','joint','split','split18','history','L4']


def mean(x,axis):
    count = np.sum(np.isfinite(x),axis=axis)
    return np.nansum(x,axis=axis)/np.where(count,count,np.nan)


def read(b,table,stream):
    arrays,obs,flags,lag,mask = [],[],[],[],[]
    for s in table.itertuples():
        c = s.cell
        y = np.load(b/f'children_2024_{c}.npy')[31:]
        path = 'PGMN' if stream in ['ISMN','matchedL4'] else stream
        with np.load(b/f'pred_{path}_{c}.npz') as p:
            np.testing.assert_array_equal(DAYS[p['ix']],TEST)
            keys = [k for k in p.files if k not in META]
            if arrays:
                assert keys==names
            names = keys
            stack = np.stack([p[k] for k in keys],axis=-1)
            ok = p['valid']
            flags.append(p['flag'])
            lag.append(p['lag'])
            if stream=='L4mean':
                np.testing.assert_allclose(p['m'][ok],y[ok].mean(1),rtol=0,atol=1e-12)
            if stream in ['ISMN','matchedL4']:
                reference = y.copy()
                if stream=='ISMN':
                    stack = np.concatenate((stack,y[:,:,None]),axis=-1)
                with np.load(source(b)/f'obs_{c}_private.npz') as z:
                    t = tile(z['pix'])
                    a = z['y'][p['ix']]
                    y = np.full_like(y,np.nan)
                    for k in np.unique(t):
                        y[:,k] = mean(a[:,t==k],1)
                ok = ok & (np.isfinite(y).sum(1)>=2)
                if stream=='matchedL4':
                    y = np.where(np.isfinite(y),reference,np.nan)
        arrays.append(stack)
        obs.append(y)
        mask.append(ok)
    if stream=='ISMN':
        names = names+['L4']
    return names,np.array(arrays),np.array(obs),np.array(mask),np.array(flags),np.array(lag)


def metrics(pred,truth,keep):
    # Shapes are parent, day, tile, method. Centre on observed tiles on that day only.
    ok = keep[:,:,None]&np.isfinite(truth)
    p = np.where(ok[:,:,:,None],pred,np.nan)
    y = np.where(ok,truth,np.nan)[:,:,:,None]
    e = p-y
    d = mean(e,2)
    pe = e-d[:,:,None,:]
    yc = y-mean(y,2)[:,:,None,:]
    pc = p-mean(p,2)[:,:,None,:]
    daily = mean(pe**2,2)
    raw = mean(e**2,2)
    np.testing.assert_allclose(raw,daily+d**2,rtol=0,atol=1e-14,equal_nan=True)
    actual = mean(yc**2,2)
    est = mean(pc**2,2)
    xy = mean(pc*yc,2)
    tstd = np.sqrt(mean((y-mean(y,1)[:,None])**2,1))
    pstd = np.sqrt(mean((p-mean(p,1)[:,None])**2,1))
    tcov = mean((p-mean(p,1)[:,None])*(y-mean(y,1)[:,None]),1)
    denom = pstd*tstd
    tcorr = tcov/np.where(denom>1e-15,denom,np.nan)
    temp_ok = np.isfinite(y).sum(1)>=30
    ub = np.sqrt(mean((e-mean(e,1)[:,None])**2,1))
    # Use only common observed tiles in a consecutive-day change.
    de = np.diff(e,axis=1)
    de[np.isfinite(de[:,:,:,0]).sum(2)<2] = np.nan
    change = mean((de-mean(de,2)[:,:,None,:])**2,2)
    # Orthogonal variance split on the full L4 grid. Sparse ISMN support changes daily.
    fixed = mean(mean(pe,1)**2,1)
    moving = mean(mean((pe-mean(pe,1)[:,None])**2,2),1)
    return dict(spatial=mean(daily,1),absolute=mean(raw,1),bias=mean(d,1),
                mean_error=mean(d**2,1),actual=mean(actual,1),est=mean(est,1),xy=mean(xy,1),
                change=mean(change,1),fixed=fixed,moving=moving,
                temporal_r=mean(np.where(temp_ok,tcorr,np.nan),1),
                ubrmse=mean(np.where(temp_ok,ub,np.nan),1)),daily,ok


def groups(tab):
    ext = (tab.role=='external').to_numpy()
    yield 'external',ext
    yield 'repeat',~ext
    for network in tab.network.unique():
        if network=='REMEDHUS':
            continue
        use = (tab.network==network).to_numpy()
        yield network,use
        yield 'omit_'+network,ext&~use
    for j,name in enumerate(tab.site):
        yield name,np.arange(len(tab))==j


def summarize(table,names,stream,stats,mask,ok,group,idx,equal=False):
    ii = np.flatnonzero(idx & mask.any(1))
    assert len(ii)>0
    networks = table.network.to_numpy()[ii]
    if equal:
        # One vote for each network, then one for each of its parents.
        a = {k:mean(np.stack([mean(z[ii][networks==n],0) for n in np.unique(networks)]),0)
             for k,z in stats.items()}
    else:
        a = {k:mean(z[ii],0) for k,z in stats.items()}
    s = a['spatial']
    ref = s[names.index('uniform')]
    assert np.isclose(ref,a['actual'][0],rtol=1e-12)
    if stream not in ['ISMN','matchedL4']:
        np.testing.assert_allclose(a['fixed']+a['moving'],s,rtol=0,atol=1e-14)
    for j,name in enumerate(names):
        den = np.sqrt(a['est'][j]*ref)
        yield dict(sample=group,stream=stream,method=name,parents=len(ii),days=mask[ii].sum(),
             tile_days=ok[ii].sum(),tiles=ok[ii].any(1).sum(),spatial_rmse=np.sqrt(s[j]),
             skill=1-s[j]/ref,better=int((stats['spatial'][ii,j]<stats['spatial'][ii,0]).sum()),
             absolute_rmse=np.sqrt(a['absolute'][j]),mean_bias=a['bias'][j],
             coarse_rmse=np.sqrt(a['mean_error'][j]),ubrmse=a['ubrmse'][j],
             temporal_r=a['temporal_r'][j],alignment=a['xy'][j]/den if den>1e-15 else np.nan,
             amplitude=np.sqrt(a['est'][j]/ref),change_rmse=np.sqrt(a['change'][j]),
             change_skill=1-a['change'][j]/a['change'][0],
             persistent_mse=a['fixed'][j] if stream not in ['ISMN','matchedL4'] else np.nan,
             transient_mse=a['moving'][j] if stream not in ['ISMN','matchedL4'] else np.nan)


def draws(n,length,reps=5000):
    rng = np.random.default_rng(20261219+length)
    starts = rng.integers(0,n,(reps,(n+length-1)//length))
    take = (starts[:,:,None]+np.arange(length))%n
    ids = take.reshape(reps,-1)[:,:n]
    return np.stack([np.bincount(x,minlength=n) for x in ids]).astype(float)


def paired(names,stream,group,daily,length,kind):
    losses = mean(daily,1)
    point = losses.mean(0)
    if kind=='calendar':
        counts = draws(daily.shape[1],length)
        obs = np.isfinite(daily[:,:,0]).astype(float)
        weights = counts@obs.T
        sims = mean(np.stack([(counts@np.nan_to_num(a))/np.where(w[:,None]>0,w[:,None],np.nan)
                              for a,w in zip(daily,weights.T)]),0)
    else:
        ix = np.random.default_rng(20261219).integers(0,len(losses),(5000,len(losses)))
        sims = losses[ix].mean(1)
    for model,ref in PAIRS:
        if model not in names or ref not in names:
            continue
        i,j = names.index(model),names.index(ref)
        gain = 1-sims[:,i]/sims[:,j]
        lo,hi = np.nanpercentile(gain,[2.5,97.5])
        yield dict(stream=stream,sample=group,method=model,reference=ref,unit=kind,length=length,
             skill=1-point[i]/point[j],lo=lo,hi=hi,better=(losses[:,i]<losses[:,j]).sum(),
             parents=len(losses),resamples=np.isfinite(gain).sum())


def main(b):
    table = sites(b)
    ext = (table.role=='external').to_numpy()
    scores,intervals,filters = [],[],[]
    for stream in STREAMS+['ISMN','matchedL4']:
        names,p,y,mask,flag,lag = read(b,table,stream)
        stats,daily,ok = metrics(p,y,mask)
        assert mask.any(1).all()
        assert np.isin(flag[mask],[1,2]).all()
        for g,idx in groups(table):
            scores.extend(summarize(table,names,stream,stats,mask,ok,g,idx))
        scores.extend(summarize(table,names,stream,stats,mask,ok,'equal_network',ext,True))
        for length in [14,30,45]:
            intervals.extend(paired(names,stream,'external',daily[ext],length,'calendar'))
        intervals.extend(paired(names,stream,'external',daily[ext],0,'parent'))
        intervals.extend(paired(names,stream,'repeat',daily[~ext],30,'calendar'))
        for label,use in [('native',flag==1),('filled',flag==2),('coincident',(flag==1)&(lag==0)),
                          ('at_least_3',np.isfinite(y).sum(2)>=3)]:
            if label=='at_least_3' and stream not in ['ISMN','matchedL4']:
                continue
            selected = mask & use
            z,_,okay = metrics(p,y,selected)
            filters.extend(summarize(table,names,stream,z,selected,okay,label,ext))
        np.savez_compressed(b/f'scores_{stream}.npz',daily=daily,names=names,valid=mask)
        print(stream,int(mask[ext].sum()),int(ok[ext].sum()))
    scores = pd.DataFrame(scores)
    output(scores[scores['sample'].isin(['external','repeat','equal_network'])],'scores')
    output(scores[~scores['sample'].isin(['external','repeat','equal_network'])],'geography')
    output(intervals,'comparisons')
    output(filters,'subsets')
    print(scores[(scores['sample']=='external')&scores.method.isin(PRIMARY)][
          ['stream','method','parents','spatial_rmse','skill','absolute_rmse','change_skill']].round(6).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
