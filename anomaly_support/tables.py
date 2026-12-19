"""Paired summaries, clustered resampling and independent checks of the old scores."""
from panel import Path, sys, np, pd, OUT, HERE
from summarize import draws


def save(name, rows):
    table = pd.DataFrame(rows)
    table.to_csv(OUT/(name+'.csv'), index=False, float_format='%.10f')
    return table


def counts(g):
    return dict(pairs=len(g), parents=g.cell.nunique(), networks=g.network.nunique(),
                txson=(g.network == 'TxSON').sum(), pair_days=g.days.sum(),
                partitions=g.partitions.sum(), available_prior_min=g.nref.min(),
                available_prior_max=g.nref.max(), flat_pairs=g.flat_test.sum())


def compare(g, left, right):
    v = g[['cell', left, right]].copy()
    x, y = v[[left, right]].mean()
    px, py = v.groupby('cell')[[left, right]].mean().mean()
    sim = draws(v, [left, right])
    out = dict(raw=x, anomaly=y, difference=y-x, parent_raw=px, parent_anomaly=py,
               parent_difference=py-px)
    for label, s in [('raw', sim[:, 0]), ('anomaly', sim[:, 1]), ('difference', sim[:, 1]-sim[:, 0])]:
        low, high = np.nan, np.nan
        if len(s) and np.ptp(s) > 1.e-12:
            low, high = np.quantile(s, [.025, .975])
        out[label+'_lo'], out[label+'_hi'] = low, high
    return out


def direct(g, prefix='anom'):
    return compare(g, 'raw_space_daily', prefix+'_space_daily')


def detail(g):
    a = g.mean(numeric_only=True)
    return dict(cell_agreement=a.anom_cell_daily, cell_r=a.anom_cell_r,
                valid_cell_r_share=a.anom_cell_r_fraction, contrast_r=a.anom_space_r,
                valid_contrast_r_share=a.anom_space_r_fraction,
                independent_days=a.anom_space_independent, timing_gain=a.anom_space_timing,
                raw_cell_rmsd=np.sqrt(a.raw_cell_mse), anomaly_cell_rmsd=np.sqrt(a.anom_cell_mse),
                raw_contrast_rmsd=np.sqrt(a.raw_space_mse),
                anomaly_contrast_rmsd=np.sqrt(a.anom_space_mse),
                anomaly_contrast_rms=np.sqrt(a.anom_space_energy),
                raw_tie_share=a.raw_space_ties, anomaly_tie_share=a.anom_space_ties,
                improved=(g.anom_space_daily > g.raw_space_daily+1.e-12).sum(),
                worse=(g.anom_space_daily < g.raw_space_daily-1.e-12).sum(),
                previous_only=a.last_space_daily)


def main(base):
    OUT.mkdir(exist_ok=True)
    data = pd.read_csv(base/'daily_private.csv')
    matched = pd.read_csv(base/'nested_private.csv')
    previous = pd.read_csv(HERE.parent/'scale_support'/'results'/'scores.csv')
    block, diagnostics, seasonal, network, nested = [], [], [], [], []
    for k, g in data.groupby('km'):
        for t in previous[(previous.design == 'primary') & (previous.km == k)].itertuples():
            assert abs(g['old_'+t.metric].mean()-t.mean) < 1.e-9
        p = g[g.nref >= 3]
        clean = p[~p.flat_test]
        for label, s in [('primary', p), ('no_flat', clean), ('all', g),
                         ('short', g[g.nref < 3]), ('five_plus', p[p.nref >= 5]),
                         ('same_tile9', p[p.local9]), ('no_txson', p[p.network != 'TxSON']),
                         ('at_least_60_dates', p[p.days >= 60]),
                         ('aligned_subset', p[p.aligned_ref >= 3]),
                         ('no_flat_all', g[~g.flat_test])]:
            if not len(s):
                continue
            key = dict(design=label, km=k, **counts(s))
            block.append(dict(**key, **direct(s)))
            diagnostics.append(dict(**key, **detail(s)))
        for label, s, prefix in [('previous_only', p, 'last'),
                                 ('aligned', p[p.aligned_ref >= 3], 'aligned')]:
            block.append(dict(design=label, km=k, **counts(s), **direct(s, prefix)))
        for name, s in p.groupby('network'):
            rest = p[p.network != name]
            network.append(dict(km=k, network=name, **counts(s),
                                raw=s.raw_space_daily.mean(), anomaly=s.anom_space_daily.mean(),
                                without_pairs=len(rest), without_raw=rest.raw_space_daily.mean(),
                                without_anomaly=rest.anom_space_daily.mean()))
        for label, s in [('primary', p), ('no_flat', clean), ('all', g)]:
            seasonal.append(dict(design=label, km=k, metric='later_summer',
                                 **counts(s), **compare(s, 'raw_space_summer', 'anom_space_summer')))
        for col in ['within_year', 'repeat', 'replace']:
            q = g[g.nref >= 4]
            seasonal.append(dict(design='before_both', km=k, metric=col, **counts(q),
                                 **compare(q, 'old_'+col, 'pre_'+col)))
            seasonal.append(dict(design='original', km=k, metric=col, **counts(g),
                                 raw=g['old_'+col].mean()))
        m = matched[matched.km == k]
        for label, s in [('primary', m[m.nref >= 3]), ('all', m)]:
            nested.append(dict(design=label, km=k, anchors=len(s), parents=s.cell.nunique(),
                               networks=s.network.nunique(), pair_days=s.days.sum(),
                               combinations=len(s.drop_duplicates(['cell', 'i', 'j', 'year'])),
                               partitions=s.partitions.sum(), **direct(s)))
    scores = save('daily', block)
    save('diagnostics', diagnostics)
    save('seasonal', seasonal)
    save('networks', network)
    save('matched', nested)
    print(scores[scores.design == 'primary'][['km', 'pairs', 'raw', 'anomaly', 'difference']])


if __name__ == '__main__':
    main(Path(sys.argv[1]))
