"""Exploratory comparison with a slowly varying multiyear seasonal cycle."""
from panel import Path, sys, np, pd, panel, get_data, history, offsets, record
from daily import daily
from tables import save, compare


def calendar_baseline(x, mask, days):
    # The same dates contribute to every point. Require at least 22 of the
    # nominal 43 mornings in every contributing year, including near the edges.
    means = []
    for d in days:
        band = mask & (np.abs(np.arange(mask.shape[1])-d) <= 21)
        band[band.sum(1) < 22] = False
        if band.any(1).sum() >= 5:
            means.append(offsets(x, band).mean(1))
        else:
            means.append(np.full(len(x), np.nan))
    return np.stack(means, axis=1)


def main(base):
    rows = []
    for t in panel(base).itertuples():
        x, days, y, _ = get_data(base, t)
        mask = history(x, y)
        if mask.any(1).sum() < 5:
            continue
        clim = calendar_baseline(x, mask, days)
        keep = np.isfinite(clim).all(0)
        if keep.sum() < 30:
            continue
        raw = x[:, y, days[keep]]
        fixed = offsets(x, mask).mean(1, keepdims=True)
        row = record(t)
        row.update(kept=int(keep.sum()), flat=bool((np.ptp(raw, axis=1) <= 1.e-12).any()))
        for method, v in [('raw', raw), ('fixed', raw-fixed), ('cycle', raw-clim[:, keep])]:
            s = daily(v, t.n1, t.partitions)
            for key in ['space_daily', 'cell_daily', 'space_r', 'cell_r']:
                row[method+'_'+key] = s[key]
        rows.append(row)
    d = pd.DataFrame(rows)
    d.to_csv(base/'climatology_private.csv', index=False)
    out = []
    for km, g in d.groupby('km'):
        for label, v in [('five_plus', g), ('no_flat', g[~g.flat])]:
            if len(v) == 0:
                continue
            alt = compare(v, 'fixed_space_daily', 'cycle_space_daily')
            out.append(dict(design=label, km=km, pairs=len(v), parents=v.cell.nunique(),
                            networks=v.network.nunique(), txson=(v.network == 'TxSON').sum(),
                            pair_days=v.kept.sum(), flat_pairs=v.flat.sum(),
                            raw=v.raw_space_daily.mean(), fixed=alt['raw'], cycle=alt['anomaly'],
                            cycle_minus_fixed=alt['difference'], difference_lo=alt['difference_lo'],
                            difference_hi=alt['difference_hi'], fixed_cell=v.fixed_cell_daily.mean(),
                            cycle_cell=v.cycle_cell_daily.mean(), fixed_contrast_r=v.fixed_space_r.mean(),
                            cycle_contrast_r=v.cycle_space_r.mean()))
    print(save('climatology', out).round(4).to_string(index=False))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
