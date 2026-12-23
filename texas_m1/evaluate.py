"""Paired assessment on shared station-days. The 36 km allocation is the null."""
from scoring import (Path, sys, np, pd, HERE, EVAL, MODELS, save, series,
                     spatial, selections, skill, point_stats)


def main(base):
    scores, direct, stations, checks, omitted = [], [], [], [], []
    for hour in [11, 0]:
        cases, weather = series(base, hour)
        for metric, frame in cases.items():
            models = MODELS + (['P2','MRMS9'] if 'P2' in frame else [])
            frame.to_csv(base/f'match_{hour:02}_{metric}_private.csv.gz', index=False)
            point_stats(frame, models, weather, hour, metric, stations, base)
            for scale in ['parent36', 'within9']:
                daily, tile = spatial(frame, models, scale)
                daily.join(weather).to_csv(base/f'loss_{hour:02}_{metric}_{scale}_private.csv')
                assert np.max(abs(daily.signal-daily.m36)) < 1.e-12
                if scale == 'within9':
                    assert np.max(abs(daily.m9-daily.m36)) < 1.e-12
                    if metric == 'level':
                        assert len(tile) == 1232 and tile.tile.nunique() == 4
                    for j, remove in enumerate(sorted(tile.tile.unique()), 1):
                        reduced = tile[tile.tile != remove].groupby('date').mean()
                        omitted.append(dict(utc=hour, metric=metric, omit=j, days=len(reduced),
                                            **skill(reduced, 'm1', 'm9')))
                for subset, mask in selections(weather).items():
                    d = daily.loc[daily.index.isin(weather.index[mask])]
                    obs = frame[frame.date.isin(d.index)]
                    tag = dict(utc=hour, metric=metric, scale=scale, subset=subset,
                               days=len(d), area_days=int(d.areas.sum()))
                    for name in models:
                        power, cov = d[name+'_power'].mean(), d[name+'_cov'].mean()
                        signal = d.signal.mean()
                        assert abs(d[name].mean()-(signal+power-2*cov)) < 1.e-12
                        r = cov/np.sqrt(power*signal) if power > 1.e-20 else np.nan
                        scores.append(dict(**tag, method=name, rmse=np.sqrt(d[name].mean()),
                                           observed_rms=np.sqrt(signal), simulated_rms=np.sqrt(power),
                                           contrast_r=r, **skill(d, name, 'm36', after_fit=subset=='after_fit')))
                    pairs = [('m1','m9'), ('m1','m3'), ('m3','m9'), ('m9','m36')]
                    if 'P2' in models:
                        pairs += [('m1','P2'), ('m9','MRMS9')]
                    for name, ref in pairs:
                        for length in ([30, 7, 60] if subset == 'all' and name == 'm1' and ref == 'm9' else [30]):
                            direct.append(dict(**tag, method=name, reference=ref, block=length,
                                               **skill(d, name, ref, length, after_fit=subset=='after_fit')))
                    if scale == 'parent36':
                        checks.append(dict(**tag, stations=obs.station.nunique(),
                                           pixels=obs.px.nunique(), station_days=len(obs),
                                           median_mm=weather.loc[d.index,'rain'].median()))
    tab = pd.DataFrame(scores)
    old = pd.read_csv(HERE.parent/'texas_chelsa'/'results'/'soil_spatial.csv')
    for g in old[(old.subset=='all') & old.method.isin(['coarse','P2','MRMS9'])].itertuples():
        metric = 'change' if g.scale == 'change9' else 'level'
        scale = 'within9' if g.scale == 'change9' else g.scale
        name = 'm36' if g.method == 'coarse' else g.method
        v = tab[(tab.utc==0)&(tab.subset=='all')&(tab.metric==metric)&
                (tab.scale==scale)&(tab.method==name)]
        assert len(v)==1 and v.area_days.item()==g.area_days
        np.testing.assert_allclose(v.rmse.item(), g.rmse, atol=1.e-10, rtol=0)
    save('spatial', scores)
    save('paired', direct)
    save('temporal', stations)
    save('support', checks)
    save('omit_tile', omitted)
    print('Paired scores and checks completed', flush=True)


if __name__ == '__main__':
    main(Path(sys.argv[1]))