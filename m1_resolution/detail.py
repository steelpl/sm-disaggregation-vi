"""Two exploratory checks of the same M1 contrasts. No refitting."""
import numpy as np
import pandas as pd
from maps import HERE, OUT, TEXAS, DAYS, fields, block, save
from scores import DAY, UNIT, child_rows, keep
from inference import draws, interval, parents


def previous_summer(b,t):
    """No current-summer observations or current-summer maps in this reference."""
    prior = pd.Series(index=t.index,dtype=float)
    for c,g in t.groupby('cell'):
        with np.load(b.parent/'m2_transfer'/f'states_{c}_private.npz') as f:
            m1,valid = f['m1'],f['keep']
        for yr,h in g.groupby('year'):
            ok = valid & (DAYS.year==yr-1) & DAYS.month.isin([6,7,8,9])
            assert ok.sum()>=60
            level = fields(m1[ok].mean(0,keepdims=True))[3][0]
            prior.loc[h.index] = level[h.child]
    return prior


def timing(b,sites,px):
    t = keep(child_rows(px,9,3),2)
    ids = sites.assign(group=block(sites.pixel,9)).groupby(DAY).station.agg(lambda s: tuple(sorted(s)))
    t = t.join(ids.rename('set_id'),on=DAY,validate='m:1')
    assert t.set_id.notna().all()
    t['prior'] = previous_summer(b,t)
    assert t.prior.notna().all()
    values = ['x3','observed','prior']
    t[values] -= t.groupby(DAY)[values].transform('mean')
    fixed = t.groupby(UNIT+['set_id','child'])
    t['repeats'] = fixed.day.transform('size')
    x,y,lag = t[values].to_numpy().T
    t['prior_mse'] = (lag-y)**2
    t['daily_mse'] = (x-y)**2
    # Correct side of the reporting mean. Ties receive half credit.
    t['prior_hit'] = (1+np.sign(lag*y))/2
    t['daily_hit'] = (1+np.sign(x*y))/2
    t['multi'] = t.groupby(DAY).pixel_days.transform('min')>=2
    mx,my = fixed[values[:2]].transform('mean').to_numpy().T
    t['yy'], t['xx'], t['xy'] = y*y,x*x,x*y
    t['fixed_xy'], t['fixed_xx'] = mx*my,mx*mx
    t['time_xy'], t['time_xx'] = (x-mx)*(y-my),(x-mx)**2
    cols = ['yy','xx','xy','fixed_xy','fixed_xx','time_xy','time_xx']
    cols += ['prior_mse','daily_mse','prior_hit','daily_hit']
    d = t.groupby(DAY,as_index=False)[cols+['repeats','multi']].mean()
    dense = d[d.multi==1]
    dense = dense[dense.groupby(UNIT).day.transform('size')>=60]
    rows = []
    for name,g in [('all',d),('stable',d[d.repeats>=60]),('multi_pixel',dense)]:
        if g.empty:
            continue
        m = parents(g.groupby(UNIT,as_index=False)[cols].mean(),cols)
        np.testing.assert_allclose(m.xy,m.fixed_xy+m.time_xy,rtol=0,atol=1e-15)
        np.testing.assert_allclose(m.xx,m.fixed_xx+m.time_xx,rtol=0,atol=1e-15)
        z = m.mean()
        gain = 2*m.time_xy-m.time_xx
        w = draws(len(m))
        lo,hi = interval((w@gain.to_numpy())/(w@m.yy.to_numpy()),len(m))
        lag_lo,lag_hi = interval(1-(w@m.daily_mse.to_numpy())/(w@m.prior_mse.to_numpy()),len(m))
        sign_lo,sign_hi = interval(w@(m.daily_hit-m.prior_hit).to_numpy(),len(m))
        row = dict(subset=name,parents=len(m),block_days=len(g),singletons=(g.repeats==1).sum(),
                   r=z.xy/np.sqrt(z.xx*z.yy),fixed_share=z.fixed_xy/z.xy,
                   daily_skill=(2*z.xy-z.xx)/z.yy,fixed_skill=(2*z.fixed_xy-z.fixed_xx)/z.yy,
                   shuffled_skill=(2*z.fixed_xy-z.xx)/z.yy,timing_gain=gain.mean()/z.yy,
                   lo=lo,hi=hi,positive=(gain>0).sum(),prior_skill=1-z.prior_mse/z.yy,
                   daily_vs_prior=1-z.daily_mse/z.prior_mse,prior_lo=lag_lo,prior_hi=lag_hi,
                   daily_better=(m.daily_mse<m.prior_mse).sum(),
                   prior_sign=z.prior_hit,daily_sign=z.daily_hit,sign_lo=sign_lo,sign_hi=sign_hi)
        if name=='all':
            ref = pd.read_csv(OUT/'primary.csv').query('fine==3').iloc[0]
            np.testing.assert_allclose([len(m),len(g),row['r'],row['daily_skill']],
                                       [ref.parents,ref.block_days,ref.r,ref.skill],atol=1e-11,rtol=0)
        rows.append(row)
    save('timing',rows)


def backgrounds(folder,cells):
    """SPL4SMGP.008 US rectangles. Zero-based crop starts at row 240 and column 640."""
    granules = {}
    for path in (folder/'l4').glob('*T133000_*.h5.npy'):
        stamp = path.name.split('_')[4][:8]
        assert stamp not in granules
        granules[stamp] = path
    dates = pd.DatetimeIndex([pd.Timestamp(y,6,1)+pd.Timedelta(days=d) for y in (2023,2024) for d in range(122)])
    r = 4*(cells//1000-1)-240
    c = 4*(cells%1000-1)-640
    assert (r>=0).all() and (r<=196).all() and (c>=0).all() and (c<=1356).all()
    a = np.empty((len(cells),len(dates),16))
    for j,key in enumerate(dates.strftime('%Y%m%d')):
        z = np.load(granules[key])
        assert z.shape==(200,1360)
        a[:,j] = z[r[:,None]+np.arange(16)//4,c[:,None]+np.arange(16)%4]
    checks = 0
    for i,cell in enumerate(cells):
        for y in (2023,2024):
            past = folder/f'children_{y}_{cell}.npy'
            if past.exists():
                np.testing.assert_array_equal(a[i,dates.year==y],np.load(past)[31:])
                checks += 1
    print(len(dates),'daily L4 files,',checks,'overlapping parent-summers checked')
    return dates,a


def compare(b,folder,px):
    phi = pd.read_csv(HERE.parent/'m2_transfer/results/physics.csv').set_index('cell').phi
    cells = np.sort(px.cell.unique())
    dates,a = backgrounds(folder,cells)
    tile = np.arange(12**2)//12//3*4+np.arange(12**2)%12//3
    checks,rows = [],[]
    for c,l4 in zip(cells,a):
        with np.load(b/f'maps_{c}_private.npz') as f:
            np.testing.assert_array_equal(f['date'],dates.strftime('%Y%m%d').astype(int))
            valid = f['valid']
            good = valid & ((l4>=0)&(l4<=1)).all(1)
            p = f['km36']
            detail = f['km3']-f['km9'][:,tile]
            base = p+l4-l4.mean(1,keepdims=True)
            maps = {'uniform':np.broadcast_to(p,detail.shape), 'detail':p+detail, 'm1_9':f['km9'][:,tile],
                    'm1_3':f['km3'], 'l4':base[:,tile], 'combined':base[:,tile]+detail}
        physical = good.copy()
        for name,field in maps.items():
            x = field[good]
            if name in ('l4','combined'):
                physical[good] &= ((x>=.02-1e-10)&(x<=phi[c]+1e-10)).all(1)
            bg = x.reshape(-1,4,3,4,3).mean((2,4))
            delta = x-bg.reshape(-1,16)[:,tile]
            expected = detail[good] if name in ('detail','m1_3','combined') else 0.
            change = abs(delta-expected).max()
            error = abs(x.mean(1)-p[good,0]).max()
            assert max(change,error)<1e-12
            checks.append(dict(method=name,days=good.sum(),lost=(valid&~good).sum(),n=x.size,
                               below=(x<.02-1e-10).sum(),above=(x>phi[c]+1e-10).sum(),
                               outside_01=((x<0)|(x>1)).sum(),mean_error=error,contrast_error=change))
        t = px[px.cell==c].copy()
        i = ((t.year-2023)*122+t.day).to_numpy()
        j = t.k3.to_numpy()
        t['physical'] = physical[i]
        for name,field in maps.items():
            t[name] = field[i,j]
        rows.append(t[good[i]])
    audit = pd.DataFrame(checks).groupby('method',as_index=False)
    save('bounds',audit.agg({**dict.fromkeys(['days','lost','n','below','above','outside_01'],'sum'),
                             'mean_error':'max','contrast_error':'max'}))
    z = pd.concat(rows,ignore_index=True)
    q = keep(z.assign(group=0,child=z.pixel),2,'k9')
    errors = q[list(maps)].sub(q.observed,axis=0)
    spatial = errors-errors.groupby([q.cell,q.year,q.day]).transform('mean')
    # Split each centred loss by the 9 km tile of the reporting pixel.
    between = spatial.groupby([q.cell,q.year,q.day,q.k9]).transform('mean')
    parts = [spatial**2,(errors**2).add_prefix('abs_'),((spatial-between)**2).add_prefix('within_')]
    d = pd.concat([q[DAY+['physical']],*parts],axis=1).groupby(DAY,as_index=False).mean()
    assert d.physical.isin([0,1]).all()
    safe = d[d.physical==1]
    safe = safe[safe.groupby(['cell','year']).day.transform('size')>=60]
    assert (d[list(maps)]>=0).all().all()
    np.testing.assert_allclose(d.within_l4,d.within_uniform,atol=1e-14,rtol=0)
    np.testing.assert_allclose(d.within_combined,d.within_m1_3,atol=1e-14,rtol=0)
    if not any(row['lost'] for row in checks):
        ref = pd.read_csv(OUT/'matched.csv').query(
            "sample=='external' and design=='common' and metric=='level' and coarse==36 and fine==3").iloc[0]
        assert (len(d),len(q),q.station_days.sum())==(ref.parent_days,ref.pixel_days,ref.station_days)
        check = parents(d,['uniform','m1_3']).mean()**.5
        np.testing.assert_allclose(check,[ref.reference_rmse,ref.rmse],atol=1e-11,rtol=0)
    report(d,safe)


def report(d,safe):
    rows = []
    samples = [('all',d),('2023',d[d.year==2023]),('2024',d[d.year==2024]),('in_bounds',safe)]
    samples.extend(('outside_'+n,d[d.network!=n]) for n in sorted(d.network.unique()))
    for name,g in samples:
        if g.empty:
            continue
        for base,model in [('uniform','detail'),('uniform','m1_9'),('uniform','m1_3'),
                           ('uniform','l4'),('uniform','combined'),('l4','combined'),('m1_3','combined')]:
            m = parents(g,[base,model,'abs_'+base,'abs_'+model,'within_'+base,'within_'+model])
            n = len(m)
            ref,x,ar,ax,wr,wx = m.to_numpy().T
            within = (wr-wx).mean()/ref.mean()
            skill = 1-x.mean()/ref.mean()
            w = draws(n)
            lo,hi = interval(1-(w@x)/(w@ref),n)
            omit = 1-(x.sum()-x)/(ref.sum()-ref) if n>1 else np.array([np.nan])
            rows.append(dict(subset=name,reference=base,method=model,parents=n,days=len(g),
                        ref_rmse=np.sqrt(ref.mean()),rmse=np.sqrt(x.mean()),skill=skill,
                        within=within,between=skill-within,
                        lo=lo,hi=hi,improved=(x<ref).sum(),omit_min=omit.min(),omit_max=omit.max(),
                        ref_abs=np.sqrt(ar.mean()),abs_rmse=np.sqrt(ax.mean())))
    save('backgrounds',rows)


def evaluate(b,folder,sites,px):
    def external(t):
        return t[(t.metric=='level')&(t.cell!=TEXAS)]
    timing(b,external(sites),external(px))
    compare(b,folder,external(px))
