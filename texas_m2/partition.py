"""Exploratory attribution of parent-wide skill after the main comparison."""
from simulate import Path, sys, np, pd, HOURS, MAIN, KM, save
from scoring import skill


def by_support(sample, scheme):
    px = sample.groupby(['date','tile','px'])[['observed']+MAIN].mean().reset_index()
    keys = ['date','tile']
    n = px.groupby(keys).px.transform('size')
    if scheme == 'equal_multi':
        px = px.loc[n>=2].copy()
        w = 1/n.loc[px.index]
    else:
        w = pd.Series(1., index=px.index)
    w = w/w.groupby(px.date).transform('sum')
    residual = px[MAIN].sub(px.observed, axis=0)
    group = residual.groupby([px.date,px.tile]).transform('mean')
    overall = residual.mul(w,axis=0).groupby(px.date).transform('sum')
    parts = {}
    for key, delta in [('between',group-overall), ('within',residual-group),
                       ('total',residual-overall)]:
        parts[key] = delta.pow(2).mul(w,axis=0).groupby(px.date).sum()
    np.testing.assert_allclose(parts['total'], parts['within']+parts['between'], atol=1.e-14, rtol=0)
    return parts


def local_breakdown(g, h, metric):
    px = g.groupby(['date','tile','px'])[['observed']+MAIN].mean().reset_index()
    e = px[MAIN].sub(px.observed, axis=0)
    groups = [px.date, px.tile]
    loss = e.groupby(groups).var(ddof=0)
    loss['n'] = e.groupby(groups).size()
    loss = loss[loss.n >= 2].reset_index()
    ids = sorted(loss.tile.unique())
    assert len(ids)==4
    sizes = px.groupby('tile').px.nunique()
    sets = {f'tile{j}':[t] for j,t in enumerate(ids,1)}
    sets['dense'] = [t for t in ids if sizes[t] >= 10]
    sets['sparse'] = [t for t in ids if sizes[t] == 2]
    assert len(sets['dense'])==len(sets['sparse'])==2
    for group, tiles in sets.items():
        obs = loss[loss.tile.isin(tiles)]
        for part in ['all','after_fit']:
            post = part=='after_fit'
            sub = obs[obs.date >= '2022-06-01'] if post else obs
            d = sub.groupby('date')[MAIN].mean()
            for k in KM:
                m,z = f'm{k}',f'z{k}'
                yield dict(utc=h, metric=metric, subset=part, group=group, tiles=len(tiles),
                           pixels=int(sizes.loc[tiles].sum()), pixel_days=int(sub.n.sum()),
                           days=len(d), area_days=len(sub), method=z, reference=m,
                           rmse=np.sqrt(d[z].mean()), reference_rmse=np.sqrt(d[m].mean()),
                           vs_uniform=1-d[z].mean()/d.m36.mean(), **skill(d,z,m,after_fit=post))


def main(base):
    rows, local = [], []
    for h in HOURS:
        for metric in ['level','anomaly','change']:
            g = pd.read_csv(base/f'match_{h:02}_{metric}_private.csv.gz', parse_dates=['date'])
            local.extend(local_breakdown(g,h,metric))
            for scheme in ['parent_pixels','equal_multi']:
                parts = by_support(g, scheme)
                key, scale = ('total','parent36') if scheme=='parent_pixels' else ('within','within9')
                old = pd.read_csv(base/f'loss_{h:02}_{metric}_{scale}_private.csv',
                                  index_col='date', parse_dates=True)
                np.testing.assert_allclose(parts[key], old[MAIN], atol=1.e-13, rtol=0)
                for subset in ['all','after_fit']:
                    post = subset == 'after_fit'
                    for k in KM:
                        m, z = f'm{k}', f'z{k}'
                        total = parts['total']
                        days = total.index[total.index >= '2022-06-01'] if post else total.index
                        norm = total.loc[days,m].mean()
                        for component, values in parts.items():
                            v = values.loc[days]
                            rows.append(dict(utc=h, metric=metric, subset=subset, scheme=scheme,
                                             method=z, reference=m, component=component, days=len(v),
                                             rmse=np.sqrt(v[z].mean()), reference_rmse=np.sqrt(v[m].mean()),
                                             contribution=(v[m]-v[z]).mean()/norm,
                                             **skill(v, z, m, after_fit=post)))
    save('partition', rows)
    save('by_tile', local)
    print('Exact partition verified for both weighting rules.')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
