"""Collocate M1 at TxSON and score with equal weights per date, tile and pixel."""
from balance import Path, sys, np, pd, HERE, OUT, EVAL, DATES, SCALES, save
sys.path.insert(0, str(HERE.parent/'texas_chelsa'))
from metrics_tx import weights

MODELS = ['m36', 'm9', 'm3', 'm1']


def series(base, hour):
    with np.load(base.parent/'texas_drydown'/'series_private.npz') as s, \
            np.load(base/f'fields{hour:02}_private.npz') as run:
        np.testing.assert_array_equal(s['stamp'], DATES.strftime('%Y%m%d').astype(int))
        np.testing.assert_array_equal(s['flag'], run['flag'])
        np.testing.assert_allclose(s['sm'], run['parent'], rtol=0, atol=1.e-12)
        assert (s['sec'] >= hour*3600).all()
        t, loc = np.nonzero(np.isfinite(s['y']))
        px = s['pixel'][loc]
        g = pd.DataFrame(dict(date=DATES[t], station=s['site'][loc], px=px, tile=s['tile'][loc],
                              observed=s['y'][t, loc], flag=s['flag'][t]))
        np.testing.assert_array_equal(px//36//9*4+px%36//9, g.tile)
        for name in MODELS:
            g[name] = run[name][t, px]
        model_means = {k:run[k][:311].mean(0) for k in MODELS}
        parent_mean = run['parent'][:311].mean()
        conditions = pd.DataFrame(dict(flag=run['flag'][365:], rain=run['rain'][365:].mean(1),
                                       rebuilt=run['rebuilt'][365:]), index=EVAL)
    target = g[g.date.dt.year == 2022].copy()
    assert len(target) == 9599 and target.station.nunique() == 36 and target.px.nunique() == 32
    assert target.date.nunique() == 311 and not target.duplicated(['station', 'date']).any()
    # Compare with the earlier 00 UTC experiment only at the same rainfall cutoff.
    old = pd.read_csv(base.parent/'texas_chelsa'/'matches_private.csv.gz',
                      dtype={'station': str}, parse_dates=['date'])
    old['px'] = 36*old.i + old.j
    ref = target.merge(old[['station','date','px','observed','coarse','P2','MRMS9']],
                       on=['station','date','px'], suffixes=('', '_old'), validate='one_to_one')
    assert len(ref) == len(target)
    np.testing.assert_allclose(ref.observed, ref.observed_old, rtol=0, atol=1.e-12)
    np.testing.assert_allclose(ref.m36, ref.coarse, rtol=0, atol=1.e-12)
    models = MODELS.copy()
    if hour == 0:
        models.extend(['P2', 'MRMS9'])
    values = ['observed']+models
    raw = ref[['date','station','px','tile']+values].sort_values(['station','date'])
    change = raw.copy()
    by = raw.groupby('station')
    change[values] = by[values].diff()
    change = change.loc[by.date.diff() == pd.Timedelta(days=1)].copy()
    # Remove each series' 2021 departure from M36 on paired days. Use one
    # common parent mean to avoid false M36 contrasts caused by missing days.
    history = g[g.date <= '2021-11-07'].copy()
    history['departure'] = history.observed-history.m36
    by = history.groupby('station').departure
    offsets = by.mean()[by.size() >= 60]+parent_mean
    anomaly = raw.loc[raw.station.isin(offsets.index),
                      ['date','station','px','tile','observed']+MODELS].copy()
    anomaly['observed'] -= anomaly.station.map(offsets)
    # All simulated pixels have the complete, identical reference calendar.
    for name in MODELS:
        anomaly[name] -= model_means[name][anomaly.px.to_numpy()]
    return {'level': raw, 'change': change, 'anomaly': anomaly}, conditions


def spatial(frame, models, scale):
    cols = ['observed']+models
    px = frame.groupby(['date','tile','px'], as_index=False)[cols].mean()
    keys = ['date'] if scale == 'parent36' else ['date','tile']
    minimum = 3 if scale == 'parent36' else 2
    px = px.loc[px.groupby(keys).px.transform('size') >= minimum].copy()
    z = px[cols]-px.groupby(keys)[cols].transform('mean')
    r = px[keys].copy()
    r['signal'] = z.observed**2
    for name in models:
        r[name] = (z[name]-z.observed)**2
        r[name+'_cov'] = z[name]*z.observed
        r[name+'_power'] = z[name]**2
    cell = r.groupby(keys).mean().reset_index()
    day = cell.groupby('date').mean(numeric_only=True).drop(columns='tile', errors='ignore')
    day['areas'] = cell.groupby('date').size()
    return day, cell


def selections(weather):
    return dict(all=weather.flag > 0, after_fit=weather.index >= '2022-06-01',
                native=weather.flag == 1, gapfilled=weather.flag == 2,
                wet=weather.rain > 5, dry=weather.rain <= .5,
                no_rebuilt=~weather.rebuilt)


def skill(day, model, reference, block=30, after_fit=False):
    # Resample actual eligible calendar spans. Keep storm dates in their blocks.
    calendar = EVAL[EVAL >= '2022-06-01'] if after_fit else EVAL
    ix = calendar.get_indexer(day.index)
    assert min(ix) >= 0
    n = len(calendar)
    v = np.zeros((n, 2))
    v[ix] = day[[model, reference]].values
    means = weights(n, block) @ v
    use = means[:, 1] > 1.e-16
    gain = 1-means[use, 0]/means[use, 1]
    assert use[0] and len(gain) >= 2
    low, high = np.quantile(gain[1:], [.025, .975])
    return dict(skill=gain[0], lo=low, hi=high, draws=len(gain)-1)


def point_stats(frame, models, weather, hour, metric, results, base):
    rows = []
    for part, mask in selections(weather).items():
        if part not in ('all','after_fit','native','gapfilled'):
            continue
        data = frame[frame.date.isin(weather.index[mask])]
        for station, g in data.groupby('station'):
            if len(g) < 10:
                continue
            y = g.observed.to_numpy()
            for name in models:
                z = g[name].to_numpy()
                e = z-y
                corr = np.corrcoef(z, y)[0,1] if min(np.ptp(y), np.ptp(z)) > 1.e-12 else np.nan
                rows.append(dict(subset=part, station=station, method=name, n=len(e), bias=e.mean(),
                                 rmse=np.sqrt((e*e).mean()), ubrmse=e.std(), r=corr))
    table = pd.DataFrame(rows)
    table.to_csv(base/f'station_{hour:02}_{metric}_private.csv', index=False)
    for (part, name), s in table.groupby(['subset','method']):
        a = s.set_index('station')
        ref = table[(table.subset == part)&(table.method == 'm36')].set_index('station')
        assert a.n.equals(ref.n)
        results.append(dict(utc=hour, metric=metric, subset=part, method=name, stations=len(a),
                            station_days=a.n.sum(), median_rmse=a.rmse.median(),
                            median_ubrmse=a.ubrmse.median(), median_r=a.r.median(),
                            defined_r=a.r.count(), median_bias=a.bias.median(),
                            better_ubrmse=(a.ubrmse-ref.ubrmse < -1.e-8).sum(),
                            better_r=(a.r-ref.r > 1.e-8).sum()))
