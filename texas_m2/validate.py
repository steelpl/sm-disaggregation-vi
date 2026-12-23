"""Match each M2 trajectory to the existing M1 TxSON sample."""
from simulate import Path, sys, np, pd, HERE, HOURS, KM, MAIN, EXTRA, m1, save
import scoring as old

PAIRS = [('z9','m9'), ('z1','m1'), ('z1','z9'), ('z1','m9'), ('m1','m9')]


def collocate(frame, fields, metric):
    t = m1.DATES.get_indexer(frame.date)
    px = frame.px.to_numpy()
    assert min(t) >= 365
    for name, x in fields.items():
        v = x[t, px]
        if metric == 'change':
            v -= x[t-1, px]
        elif metric == 'anomaly':
            v -= x[:311].mean(0)[px]
        frame[name] = v
    for k in KM:
        frame[f'd{k}'] = frame[f'z{k}']-frame[f'm{k}']
    return frame


def point_scores(frame, weather, h, metric, base):
    rows = []
    old.point_stats(frame, MAIN, weather, h, metric, rows, base)
    scores = pd.read_csv(base/f'station_{h:02}_{metric}_private.csv', dtype={'station':str})
    for row in rows:
        part = scores[scores.subset == row['subset']]
        name = row['method']
        ref = 'm'+name[1:] if name.startswith('z') else 'm36'
        a = part[part.method == name].set_index('station')
        b = part[part.method == ref].set_index('station')
        assert a.n.equals(b.n)
        row.update(reference=ref, lower_ubrmse=((a.ubrmse-b.ubrmse)<-1.e-8).sum(),
                   higher_r=((a.r-b.r)>1.e-8).sum(), median_delta_ubrmse=(a.ubrmse-b.ubrmse).median(),
                   paired_r=(a.r-b.r).count(), median_delta_r=(a.r-b.r).median())
        del row['better_ubrmse'], row['better_r']
    return rows


def decomposition(d, k):
    # M2 residual = e - delta where e = observed - M1.
    a, z, inc = 'm'+str(k), 'z'+str(k), 'd'+str(k)
    base = d[a].mean()
    cost = d[inc+'_power'].mean()
    covariance = (base+cost-d[z].mean())/2
    return dict(method=z, reference=a, delta_rms=np.sqrt(cost),
                residual_delta_r=covariance/np.sqrt(base*cost) if cost>1.e-20 else np.nan,
                alignment=2*covariance/base, penalty=cost/base, skill=(2*covariance-cost)/base)


def compare(day, tag, spatial, paired, effects, sensitivity):
    post = tag['subset']=='after_fit'
    for name in MAIN:
        power, cov = day[name+'_power'].mean(), day[name+'_cov'].mean()
        signal = day.signal.mean()
        assert abs(day[name].mean()-(signal+power-2*cov)) < 1.e-12
        r = cov/np.sqrt(power*signal) if power > 1.e-20 else np.nan
        spatial.append(dict(**tag, method=name, rmse=np.sqrt(day[name].mean()),
                            observed_rms=np.sqrt(signal), simulated_rms=np.sqrt(power),
                            contrast_r=r, **old.skill(day, name, 'm36', after_fit=post)))
    for name, ref in PAIRS:
        blocks = (30,7,60) if tag['subset']=='all' and ref != 'm36' else (30,)
        for length in blocks:
            paired.append(dict(**tag, method=name, reference=ref, block=length,
                               **old.skill(day, name, ref, length, after_fit=post)))
    for k in KM:
        effects.append(dict(**tag, **decomposition(day, k)))
    if tag['subset'] in ('all','after_fit'):
        for name in EXTRA:
            ref = 'm'+name[-1]
            sensitivity.append(dict(**tag, method=name, reference=ref,
                                    rmse=np.sqrt(day[name].mean()),
                                    **old.skill(day, name, ref, after_fit=post)))


def main(base):
    spatial, paired, effects, sensitivity, omitted, station, support = ([] for _ in range(7))
    for h in HOURS:
        cases, weather = old.series(base.parent/'texas_m1', h)
        with np.load(base/f'fields{h:02}_private.npz') as f:
            fields = {name:f[name] for name in ['z9','z1']+EXTRA}
            np.testing.assert_array_equal(f['date'], m1.DATES.to_numpy())
        for metric, sample in cases.items():
            frame = collocate(sample, fields, metric)
            frame.to_csv(base/f'match_{h:02}_{metric}_private.csv.gz', index=False)
            station.extend(point_scores(frame, weather, h, metric, base))
            for scale in ['parent36', 'within9']:
                daily, tiles = old.spatial(frame, MAIN+EXTRA+['d9','d1'], scale)
                daily.join(weather).to_csv(base/f'loss_{h:02}_{metric}_{scale}_private.csv')
                np.testing.assert_allclose(daily.signal, daily.m36, rtol=0, atol=1.e-12)
                if scale == 'within9':
                    for col in ('m9','tile9'):
                        np.testing.assert_allclose(daily.m36, daily[col], rtol=0, atol=1.e-12)
                    if metric == 'level':
                        assert len(tiles)==1232 and tiles.tile.nunique()==4
                    for j, tid in enumerate(sorted(tiles.tile.unique()), 1):
                        reduced = tiles[tiles.tile != tid].groupby('date').mean()
                        for name, ref in PAIRS[:2]:
                            omitted.append(dict(utc=h, metric=metric, omit=j, days=len(reduced),
                                                method=name, reference=ref,
                                                **old.skill(reduced, name, ref)))
                for part, mask in old.selections(weather).items():
                    d = daily[daily.index.isin(weather.index[mask])]
                    tag = dict(utc=h, metric=metric, scale=scale, subset=part,
                               days=len(d), area_days=int(d.areas.sum()))
                    compare(d, tag, spatial, paired, effects, sensitivity)
                    if scale == 'parent36':
                        obs = frame[frame.date.isin(d.index)]
                        support.append(dict(**tag, stations=obs.station.nunique(), pixels=obs.px.nunique(),
                                            station_days=len(obs), median_mm=weather.loc[d.index,'rain'].median()))
            print('Validated', h, metric, flush=True)
    src = HERE.parent/'texas_m1'/'results'
    for key, data in [('spatial',spatial), ('temporal',station), ('support',support)]:
        oldtab = pd.read_csv(src/f'{key}.csv')
        ids = [c for c in ('utc','metric','scale','subset','method') if c in oldtab]
        if 'method' in ids:
            oldtab = oldtab[oldtab.method.isin(['m36','m9','m1'])]
        table = pd.DataFrame(data).set_index(ids)
        oldtab = oldtab.set_index(ids)
        cols = table.columns.intersection(oldtab.columns)
        np.testing.assert_allclose(table.loc[oldtab.index,cols], oldtab[cols], atol=1.e-9, rtol=0,
                                   equal_nan=True)
        save(key, data)
    for key, data in [('paired',paired), ('increment',effects), ('sensitivity',sensitivity),
                      ('omit_tile',omitted)]:
        save(key, data)
    print('Existing M1 spatial, temporal and support tables reproduced.')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
