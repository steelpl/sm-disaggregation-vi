"""Exact daily and seasonal agreement for frozen disjoint groups."""
from panel import (Path, sys, np, pd, panel, get_data, history, offsets, record, seasonal,
                   cell_groups, archive_series, signed, KEYS)


def scores(a, b):
    """Within a partition, a and b are the two group series on the same dates."""
    p, q = signed(a), signed(b)
    u, v = a-a.mean(1, keepdims=True), b-b.mean(1, keepdims=True)
    denom = np.sqrt((u*u).sum(1)*(v*v).sum(1))
    good = (np.ptp(a, axis=1) > 1.e-12) & (np.ptp(b, axis=1) > 1.e-12)
    corr = np.divide((u*v).sum(1), denom, out=np.zeros_like(denom), where=good)
    return np.array([
        (.5+.5*(p*q).mean(1)).sum(),
        (.5+.5*p.mean(1)*q.mean(1)).sum(),
        ((a-b)**2).mean(1).sum(),
        (.5*(a*a+b*b)).mean(1).sum(),
        corr.sum(), good.sum(), ((p*q)==0).mean(1).sum(),
        (.5+.5*signed(a.mean(1))*signed(b.mean(1))).sum()
    ])


def unpack(totals, n, prefix):
    agree, independent, mse, energy, corr, good, ties, summer = totals
    return {prefix+k: v for k, v in dict(
        daily=agree/n, independent=independent/n, timing=(agree-independent)/n,
        mse=mse/n, energy=energy/n, r=corr/good if good else np.nan,
        r_fraction=good/n, ties=ties/n, summer=summer/n).items()}


def daily(values, n, count):
    a, b, c, d = cell_groups(values, n)
    assert len(a)*len(c) == count
    # Cell scores do not depend on assignments in the other cell.
    cell = .5*(scores(a, b)/len(a) + scores(c, d)/len(c))
    total = np.zeros_like(cell)
    for start in range(0, count, 4096):
        i, j = np.divmod(np.arange(start, min(start+4096, count)), len(c))
        total += scores(a[i]-c[j], b[i]-d[j])
    return {**unpack(cell, 1, 'cell_'), **unpack(total, count, 'space_')}


def main(base):
    (base/'series').mkdir(parents=True, exist_ok=True)
    data = panel(base)
    results = []
    for t in data.itertuples():
        x, days, y, points = get_data(base, t)
        mask = history(x, y)
        ref = offsets(x, mask)
        raw = x[:, y, days]
        assert np.isfinite(raw).all() and np.isfinite(ref).all()
        archive_series(base, t, x, days, y, points, mask, ref)
        row = record(t)
        row.update(nref=ref.shape[1], ref_days=int(mask.sum()),
                   flat_test=bool((np.ptp(raw, axis=1) <= 1.e-12).any()),
                   flat_ref=any((np.ptp(x[:, j, mask[j]], axis=1) <= 1.e-12).any()
                                for j in np.flatnonzero(mask.any(1))))
        for name, values in [('raw', raw), ('anom', raw-ref.mean(1, keepdims=True)),
                             ('last', raw-ref[:, -1:])]:
            r = daily(values, t.n1, t.partitions)
            row.update({name+'_'+k: v for k, v in r.items()})
        for metric in ['space_r', 'cell_r', 'space_r_fraction', 'cell_r_fraction']:
            assert np.isclose(row['raw_'+metric], row['anom_'+metric],
                              atol=1.e-10, rtol=0, equal_nan=True)
        # Sensitivity to different portions of the summer being available in history.
        aligned = np.zeros_like(mask)
        aligned[:, days] = mask[:, days]
        aligned[aligned.sum(1) < 30] = False
        row['aligned_ref'] = int(aligned.any(1).sum())
        if row['aligned_ref'] >= 3:
            ref2 = offsets(x, aligned)
            alt = daily(raw-ref2.mean(1, keepdims=True), t.n1, t.partitions)
            row['aligned_space_daily'] = alt['space_daily']
        summer = x[:, y-1:y+1][:, :, days].mean(2)
        old = seasonal(summer, t.n1)
        assert old['partitions'] == t.partitions
        for k in KEYS:
            assert abs(old[k]-getattr(t, k)) < 1.e-12
            row['old_'+k] = old[k]
        assert abs(row['raw_space_summer']-old['same_late']) < 1.e-12
        if ref.shape[1] >= 4:
            # Test both summers on one baseline learned before the earlier summer.
            pre = seasonal(summer-ref[:, :-1].mean(1, keepdims=True), t.n1)
            row.update({'pre_'+k: pre[k] for k in KEYS})
        results.append(row)
        if len(results) % 20 == 0:
            print('Completed', len(results), flush=True)
    frame = pd.DataFrame(results)
    assert len(frame) == 104 and frame.partitions.sum() == 611660
    frame.to_csv(base/'daily_private.csv', index=False)
    print('Paired raw and anomaly scores verified against original calendars and seasonal scores.')
    print('Pairs', len(frame), 'partitions', frame.partitions.sum())


if __name__ == '__main__':
    main(Path(sys.argv[1]))
